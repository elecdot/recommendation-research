// Independent, fused scoring pass for the fitted distance mixture and one optional addition.
// The original deployed distance implementation and its data layout stay unchanged.
#include "area.cpp"

struct Extra {
    int mode;
    float slope;
    const int* start;
    const uint16_t* column;
    const float* value;
    const float* mean;
};

extern "C" uint64_t extra_score(
    const Prior* model, const Extra* add, int users, const int* ptr, const uint16_t* history,
    int k, uint16_t* ids, double* times, float* raw) {
    using Clock = std::chrono::steady_clock;
    const auto& a = *model;
    const auto& b = *add;
    const int n = a.n;
    std::vector<uint16_t> order(n);
    std::vector<float> scores(n), extra(b.mode ? n : 0), bridge(b.mode == 3 ? n : 0);
    auto better = [&](int i, int j) {
        return scores[i] == scores[j] ? i < j : scores[i] > scores[j];
    };
    for (int u = 0; u < users; ++u) {
        const auto start = Clock::now();
        std::fill(scores.begin(), scores.end(), 0.f);
        std::fill(extra.begin(), extra.end(), 0.f);
        std::fill(bridge.begin(), bridge.end(), 0.f);
        const int from = ptr[u], end = ptr[u + 1];
        double total = 0.;
        for (int r = from; r < end; ++r) {
            const int i = history[r];
            for (int z = a.wptr[i]; z < a.wptr[i+1]; ++z)
                scores[a.wid[z]] += a.wval[z];
            if (a.global != 0.) total += a.source[i];
            if (b.mode) {
                auto& target = b.mode == 3 ? bridge : extra;
                for (int z = b.start[i]; z < b.start[i+1]; ++z)
                    target[b.column[z]] += b.mode == 2 ? 1.f : b.value[z];
            }
        }
        float mass = 0.f;
        if (b.mode == 3) {
            // Iterate the nonzero intermediate scores in column order, like sorted CSR.
            for (int j = 0; j < n; ++j) {
                const float v = bridge[j];
                if (v == 0.f) continue;
                mass += v;
                for (int z = a.wptr[j]; z < a.wptr[j+1]; ++z)
                    extra[a.wid[z]] += v * a.wval[z];
            }
        }
        for (int j = 0; j < n; ++j) {
            double sum = 0.;
            for (int r = from; r < end; ++r) {
                const double* s = a.xyz + 3 * int(history[r]);
                const double* t = a.xyz + 3 * j;
                const double dx = s[0]-t[0], dy = s[1]-t[1], dz = s[2]-t[2];
                const double chord = std::sqrt(dx*dx + dy*dy + dz*dz);
                const double km = 2. * 6371.0088 * std::asin(std::min(1., .5 * chord));
                double p = 1. / (1. + km / a.radius);
                if (a.power == 2) p *= p;
                sum = a.nearest ? std::max(sum, p) : sum + p;
            }
            const float ref = a.global == 0. ? 0.f : float(total * a.global * a.dest[j]) / a.norm;
            scores[j] += a.lambda * (a.x_factor * float(sum * a.weight[j]));
            scores[j] -= a.penalty * (a.z_factor * ref);
            if (b.mode == 3) extra[j] -= mass * b.mean[j];
            if (b.mode) scores[j] += b.slope * extra[j];
        }
        for (int r = from; r < end; ++r)
            scores[history[r]] = -std::numeric_limits<float>::infinity();
        std::iota(order.begin(), order.end(), 0);
        std::nth_element(order.begin(), order.begin()+k, order.end(), better);
        std::sort(order.begin(), order.begin()+k, better);
        std::copy_n(order.begin(), k, ids + int64_t(u) * k);
        times[u] = std::chrono::duration<double,std::micro>(Clock::now()-start).count();
        if (raw) std::copy(scores.begin(), scores.end(), raw + int64_t(u) * n);
    }
    return sizeof(Prior) + sizeof(Extra) + sizeof(uint16_t) * order.capacity()
         + sizeof(float) * (scores.capacity() + extra.capacity() + bridge.capacity());
}
