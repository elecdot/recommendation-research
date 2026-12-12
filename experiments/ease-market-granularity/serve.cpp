// CPU scorer for the measured, packed single-profile representations.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

namespace {
constexpr uint16_t cold = 65535;

struct Sparse {
    const int32_t* offset;
    const uint16_t* item;
    const float* value;
    const int8_t* code;
    const float* scale;
    const uint16_t* group;
};

struct Model {
    int items, classes, rank, pivots, strategy;
    float second;
    Sparse base, octave, proxy;
    const uint16_t* degree;
    const float* reference;
    const float* u;
    const float* v;
    const float* support;
    const float* extra;
    const float* bias;
    const float* pivot_prior;
};

// Missing optional features use null pointers. Plain CSR stores one real
// number per link. Quantized rows have one shared float32 multiplier.
inline void add(const Sparse& m, uint16_t i, float* scores, float weight = 1) {
    if (!m.offset) return;
    const int row = m.group ? m.group[i] : i;
    if (row == cold) return;
    const int lo = m.offset[row];
    const int hi = m.offset[row + 1];
    if (m.code) {
        const float w = weight * m.scale[row];
        for (int a = lo; a < hi; ++a)
            scores[m.item[a]] += w * m.code[a];
    } else {
        for (int a = lo; a < hi; ++a)
            scores[m.item[a]] += weight * m.value[a];
    }
}

template<class T>
void accumulate(const float* row, float multiplier, int size, T* dst) {
    for (int j = 0; j < size; ++j) dst[j] += multiplier * row[j];
}

// Group rows are requested once per distinct code in a history.
void add_groups(const Sparse& m, const uint16_t* ids, int len, float* scores,
                std::vector<uint16_t>& buffer) {
    if (!m.offset) return;
    buffer.assign(ids, ids+len);
    std::sort(buffer.begin(),buffer.end(),[&](uint16_t i,uint16_t j) {
        return m.group[i]<m.group[j];
    });
    for (int begin=0; begin<len; ) {
        int end=begin+1;
        while (end<len && m.group[buffer[end]]==m.group[buffer[begin]]) ++end;
        add(m,buffer[begin],scores,float(end-begin));
        begin=end;
    }
}
}

// All output arrays are caller-owned. Input histories are canonical CSR.
extern "C" uint64_t serve(const Model* input, int users, const int* ptr, const uint16_t* columns,
                          int k, uint16_t* ranks, double* timings, float* raw) {
    const Model& model = *input;
    const int n = model.items;
    std::vector<float> scores(n), groups(model.classes), latent(model.rank);
    std::vector<float> temp(model.pivots >= 0 ? n : 0);
    std::vector<uint16_t> ids(n);
    std::vector<uint16_t> group_history;
    if (model.octave.group || model.proxy.group) {
        int max_length=0;
        for (int i=0;i<users;++i) max_length=std::max(max_length, ptr[i+1]-ptr[i]);
        group_history.reserve(max_length);
    }
    using Clock = std::chrono::steady_clock;
    for (int user = 0; user < users; ++user) {
        const auto begin = Clock::now();
        const int start = ptr[user], end = ptr[user+1];
        std::fill(scores.begin(), scores.end(), 0.f);
        std::fill(groups.begin(), groups.end(), 0.f);
        std::fill(latent.begin(), latent.end(), 0.f);
        for (int h = start; h < end; ++h) add(model.base, columns[h], scores.data());
        auto earlier = [&](uint16_t i, uint16_t j) {
            return scores[i] == scores[j] ? i < j : scores[i] > scores[j];
        };
        if (model.pivots >= 0) {
            std::fill(temp.begin(), temp.end(), 0.f);
            // Static row truncation uses the very same row table, stored by descending value.
            const bool by_row=model.strategy==3;
            if (by_row) {
                for (int h=start;h<end;++h) {
                    const int i=columns[h];
                    const int left=model.base.offset[i];
                    const int right=std::min(left+model.pivots,model.base.offset[i+1]);
                    for (int t=left;t<right;++t) temp[model.base.item[t]]+=model.base.value[t];
                }
            }
            int count = 0;
            for (int i = 0; i < n; ++i) if ((by_row?temp[i]:scores[i]) > 0) ids[count++] = i;
            float threshold=0;
            if (!by_row && model.pivots > 0 && count > model.pivots) {
                std::nth_element(ids.begin(), ids.begin()+model.pivots, ids.begin()+count, earlier);
                if (model.strategy==2) threshold=scores[ids[model.pivots]];
                count = model.pivots;
                // Accumulate the selected pivots in increasing item order.
                std::sort(ids.begin(), ids.begin()+count);
            }
            double mass=0;
            for (int i = 0; i < count; ++i) {
                const auto pivot=ids[i];
                const float strength=by_row?temp[pivot]:scores[pivot]-threshold;
                mass+=strength;
                if (model.strategy==4 || strength==0) continue;
                if (by_row) add(model.base,pivot,scores.data(),model.second*strength);
                else add(model.base,pivot,temp.data(),strength);
            }
            if (!by_row && model.strategy!=4)
                accumulate(temp.data(), model.second, n, scores.data());
            if (model.pivot_prior)
                accumulate(model.pivot_prior,float(mass),n,scores.data());
        }
        if (model.octave.group) add_groups(model.octave,columns+start,end-start,scores.data(),group_history);
        if (model.proxy.group) add_groups(model.proxy,columns+start,end-start,scores.data(),group_history);
        for (int h = start; h < end; ++h) {
            const uint16_t i = columns[h];
            if (model.support) {
                const auto& proxy = model.proxy;
                for (int a = proxy.offset[i]; a < proxy.offset[i+1]; ++a) {
                    const int j = proxy.item[a];
                    scores[j] += model.support[j];
                }
            } else if (!model.proxy.group) {
                add(model.proxy, i, scores.data());
            }
            if (model.extra) {
                // A correction on exactly the same column layout as the first pass.
                for (int a = model.base.offset[i]; a < model.base.offset[i+1]; ++a)
                    scores[model.base.item[a]] += model.extra[a];
            }
            if (model.degree && model.degree[i]!=cold)
                accumulate(model.reference+int64_t(model.degree[i])*model.classes,
                           1.f, model.classes, groups.data());
            if (model.u) accumulate(model.u+int64_t(i)*model.rank, 1.f, model.rank, latent.data());
        }
        if (model.degree) {
            for (int j = 0; j < n; ++j)
                if (model.degree[j]!=cold) scores[j] += groups[model.degree[j]];
        }
        for (int t=0; t<model.rank; ++t)
            accumulate(model.v+int64_t(t)*n, latent[t], n, scores.data());
        if (model.bias) accumulate(model.bias,1.f,n,scores.data());
        for (int h=start;h<end; ++h) scores[columns[h]]=-std::numeric_limits<float>::infinity();
        std::iota(ids.begin(),ids.end(),0);
        std::nth_element(ids.begin(),ids.begin()+k,ids.end(),earlier);
        std::sort(ids.begin(),ids.begin()+k,earlier);
        std::copy(ids.begin(),ids.begin()+k,ranks+int64_t(user)*k);
        const auto finish=Clock::now();
        if (timings) timings[user]=std::chrono::duration<double,std::micro>(finish-begin).count();
        if (raw) std::copy(scores.begin(),scores.end(),raw+int64_t(user)*n);
    }
    return sizeof(Model)+sizeof(float)*(scores.capacity()+groups.capacity()+latent.capacity()+temp.capacity())
           +sizeof(uint16_t)*(ids.capacity()+group_history.capacity());
}
