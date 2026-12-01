// Portable recommendation packet. Only the encoder has access to the global model.
#pragma once
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using Id = uint32_t;
using Bytes = std::vector<uint8_t>;
constexpr Id missing = UINT32_MAX;
constexpr size_t header_bytes = 8;
enum Format { ids, local, branch, embedding, dictionary, conditional_embedding, flat_expanded, age_lists };

inline bool uses_factors(Format kind) { return kind==embedding || kind==conditional_embedding; }

struct Config {
    std::string name;
    Format format = ids;
    unsigned budget = 0, base_percent = 0, depth = 0, promote = 0;
    bool repeat = false, shuffle = false, shared = false, cloud = false, history_open = false, exclude = false;
    unsigned pruning = 0;
    unsigned control = 0;
};

inline void append(Bytes &b, uint32_t x, int bytes) {
    for (int i = 0; i < bytes; ++i) b.push_back((x >> (8*i)) & 255);
}

struct Reader {
    const Bytes &bytes;
    size_t at = 0;
    unsigned read(int n) {
        if (at + n > bytes.size()) throw std::runtime_error("truncated packet");
        uint32_t x = 0;
        for (int i = 0; i < n; ++i) x |= uint32_t(bytes[at++]) << (8*i);
        return x;
    }
};

struct Packet {
    Format kind;
    unsigned depth, base_size, promote;
    bool repeat, shuffle, history_open, exclude;
    std::vector<Id> inventory;
    std::unordered_map<Id, int> index;
    std::vector<std::vector<Id>> rows;
    std::vector<unsigned> placebo;
    std::vector<int8_t> left, right;
    unsigned featured = 0;

    explicit Packet(const Bytes &bytes) {
        Reader r{bytes};
        unsigned flags = r.read(1);
        kind = Format(flags & 7);
        repeat = flags & 8;
        shuffle = flags & 16;
        history_open = flags & 32;
        exclude = flags & 128;
        int index_bytes = flags & 64 ? 1 : 2;
        depth = r.read(1);
        unsigned policy = r.read(2);
        base_size = policy & 4095;
        promote = policy >> 12;
        unsigned nrows = r.read(2);
        unsigned total_ids = r.read(2);
        for (unsigned i = 0; i < total_ids; ++i) add(r.read(4));
        if (kind==age_lists) {
            for (unsigned t=0;t<5;++t) {
                std::vector<Id> slate;
                for (unsigned i=0;i<nrows;++i) {
                    Id id=r.read(4);
                    slate.push_back(id);
                    add(id);
                }
                rows.push_back(std::move(slate));
            }
        } else if (uses_factors(kind)) {
            featured = nrows;
            for (auto *table : {&left, &right})
                for (unsigned i = 0; i < nrows * depth; ++i)
                    table->push_back(static_cast<int8_t>(r.read(1)));
        } else {
            for (unsigned i = 0; i < nrows; ++i) {
                unsigned count = r.read(1);
                std::vector<Id> row;
                for (unsigned j = 0; j < count; ++j) {
                    Id item = kind == branch ? r.read(4) : inventory.at(r.read(index_bytes));
                    row.push_back(item);
                    if (kind == branch) add(item);
                }
                rows.push_back(std::move(row));
            }
        }
        if (r.at != bytes.size() || (kind!=age_lists && nrows > base_size) || base_size > total_ids)
            throw std::runtime_error("inconsistent packet layout");
        if (shuffle && !rows.empty()) {
            std::unordered_map<size_t,std::vector<unsigned>> strata;
            for (unsigned i=0;i<rows.size();++i) strata[rows[i].size()].push_back(i);
            placebo.resize(rows.size());
            for (const auto &[length, indices] : strata)
                for (size_t j=0;j<indices.size();++j)
                    placebo[indices[j]]=indices[(j+std::max<size_t>(1,indices.size()/2))%indices.size()];
        }
    }

    void add(Id id) {
        if (index.emplace(id, inventory.size()).second) inventory.push_back(id);
    }

    int position(Id id) const {
        auto it = index.find(id);
        return it == index.end() ? -1 : it->second;
    }

    std::vector<Id> nearest(int source, unsigned limit) const {
        std::vector<std::pair<int, int>> scored;
        for (unsigned i = 0; i < featured; ++i) {
            int dot = 0;
            for (unsigned j = 0; j < depth; ++j)
                dot += left[source*depth+j] * right[i*depth+j];
            scored.emplace_back(-dot, i);
        }
        limit = std::min(limit, featured);
        std::partial_sort(scored.begin(), scored.begin()+limit, scored.end());
        std::vector<Id> out;
        for (unsigned i = 0; i < limit; ++i) out.push_back(inventory[scored[i].second]);
        return out;
    }

    // Emit a displayable top 10 using only raw observed IDs and the decoded packet.
    std::vector<Id> rank(const Id *history, int size, bool &active,
                         std::vector<Id> *relation=nullptr, int refresh_prefix=1,
                         bool use_relation=true) const {
        std::vector<Id> top;
        auto offer = [&](Id id) {
            if (exclude && std::find(history,history+size,id)!=history+size) return;
            if (top.size() < 10 && std::find(top.begin(), top.end(), id) == top.end())
                top.push_back(id);
        };
        active = false;
        if (size > refresh_prefix) {
            if (repeat)
                for (int j = size - 1; j >= 0; --j)
                    if (history_open || position(history[j]) >= 0) offer(history[j]);
            int idx = position(history[size-1]);
            if (kind!=age_lists && promote && idx >= 0 && use_relation) {
                std::vector<Id> local_ids;
                if (uses_factors(kind) && unsigned(idx) < featured) {
                    active = true;
                    unsigned row = shuffle ? (idx + std::max(1u, featured/2)) % featured : idx;
                    local_ids = nearest(row, promote);
                } else if (unsigned(idx) < rows.size()) {
                    size_t row = shuffle ? placebo[idx] : idx;
                    local_ids = rows[row];
                    active = !local_ids.empty();
                }
                for (unsigned i = 0; i < std::min<size_t>(promote, local_ids.size()); ++i) {
                    if (relation) relation->push_back(local_ids[i]);
                    offer(local_ids[i]);
                }
            }
        }
        if (kind==age_lists) for (Id id:rows.at(size-refresh_prefix)) {offer(id); if (top.size()==10) break;}
        for (Id id : inventory) {
            if (top.size() == 10) break;
            offer(id);
        }
        return top;
    }
};
