// Small, self-contained phone programs. All integer fields are little endian.
#pragma once
#include "../on-device-candidate-budget/packet.hpp"
#include <array>
#include <limits>
#include <numeric>
#include <span>
#include <string>

namespace rv {
using Slate = std::vector<Id>;
struct Row {
    Id source;
    Slate targets;
    bool incumbent;
};
struct Program {
    Slate fallback;
    std::vector<Row> rows;
    bool repeat = false, exclude = false;
};

inline Slate rank(const Slate &fallback, const Slate &row, const Id *history, unsigned length,
                  bool repeat, bool exclude, bool fresh = true) {
    Slate result;
    auto offer = [&](Id id) {
        if (exclude && std::find(history, history + length, id) != history + length)
            return;
        if (result.size() < 10 && std::find(result.begin(), result.end(), id) == result.end())
            result.push_back(id);
    };
    if (fresh && repeat)
        for (int j = int(length) - 1; j >= 0; --j)
            offer(history[j]);
    if (fresh)
        for (Id id : row)
            offer(id);
    for (Id id : fallback) {
        offer(id);
        if (result.size() == 10)
            break;
    }
    return result;
}

inline Slate canonical(const Slate &row, const Slate &fallback) {
    auto suffix = [&](const Slate &r) {
        Slate all = r;
        for (Id id : fallback)
            if (std::find(all.begin(), all.end(), id) == all.end())
                all.push_back(id);
        all.resize(std::min(all.size(), fallback.size()));
        return all;
    };
    auto best = row, desired = suffix(row);
    for (size_t i = best.size(); i > 0; --i) {
        auto shortened = best;
        shortened.erase(shortened.begin() + i - 1);
        if (suffix(shortened) == desired)
            best = std::move(shortened);
    }
    return best;
}

inline void varint(Bytes &out, uint32_t x) {
    while (x >= 128) {
        out.push_back(uint8_t(x) | 128);
        x >>= 7;
    }
    out.push_back(uint8_t(x));
}
inline uint32_t read_varint(Reader &r) {
    uint32_t x = 0;
    for (unsigned i = 0; i < 5; ++i) {
        auto b = r.read(1);
        x |= (b & 127) << (7 * i);
        if (!(b & 128))
            return x;
    }
    throw std::runtime_error("invalid unsigned varint");
}

// Mode 0 = literal rows; 1 = dictionary in lookup order, explicit sources;
// 2 = dictionary in lookup order, implicit prefix sources; 3 = sorted delta dictionary.
inline Bytes encode_program(const Program &p) {
    Slate dict;
    std::unordered_map<Id, unsigned> index;
    auto add = [&](Id id) {
        if (index.emplace(id, dict.size()).second)
            dict.push_back(id);
    };
    for (Id id : p.fallback)
        add(id);
    for (const auto &r : p.rows)
        add(r.source);
    for (const auto &r : p.rows)
        for (Id id : r.targets)
            add(id);
    unsigned w = dict.size() <= 256 ? 1 : 2;
    size_t edges = 0, maxkey = 0;
    for (const auto &r : p.rows) {
        edges += r.targets.size();
        maxkey = std::max(maxkey, size_t(index.at(r.source)) + 1);
    }
    auto head = [&](int mode, unsigned records) {
        Bytes b;
        append(b, mode | (p.repeat ? 8 : 0) | (p.exclude ? 16 : 0), 1);
        append(b, p.fallback.size(), 1);
        append(b, dict.size(), 2);
        append(b, records, 2);
        append(b, 1, 2);
        return b;
    };
    std::array<size_t, 4> sizes = {8 + 4 * p.fallback.size() + 5 * p.rows.size() + 4 * edges,
                                   8 + 4 * dict.size() + (1 + w) * p.rows.size() + w * edges,
                                   8 + 4 * dict.size() + maxkey + w * edges, 0};
    auto sorted = dict;
    std::sort(sorted.begin(), sorted.end());
    Bytes gaps;
    Id last = 0;
    for (Id id : sorted) {
        varint(gaps, id - last);
        last = id;
    }
    sizes[3] = 8 + gaps.size() + p.fallback.size() * w + (1 + w) * p.rows.size() + w * edges;
    int mode = int(std::min_element(sizes.begin(), sizes.end()) - sizes.begin());
    auto bytes = head(mode, mode == 2 ? maxkey : p.rows.size());
    if (mode == 0) {
        for (Id id : p.fallback)
            append(bytes, id, 4);
        for (const auto &r : p.rows) {
            append(bytes, r.source, 4);
            append(bytes, r.targets.size(), 1);
            for (Id id : r.targets)
                append(bytes, id, 4);
        }
    } else {
        if (mode == 3) {
            bytes.insert(bytes.end(), gaps.begin(), gaps.end());
            for (unsigned i = 0; i < sorted.size(); ++i)
                index[sorted[i]] = i;
            for (Id id : p.fallback)
                append(bytes, index.at(id), w);
        } else
            for (Id id : dict)
                append(bytes, id, 4);
        auto payload = [&](const Row &r) {
            append(bytes, r.targets.size(), 1);
            for (Id id : r.targets)
                append(bytes, index.at(id), w);
        };
        if (mode == 2) {
            std::vector<const Row *> keys(maxkey, nullptr);
            for (const auto &r : p.rows)
                keys[index.at(r.source)] = &r;
            for (auto r : keys) {
                if (r)
                    payload(*r);
                else
                    append(bytes, 0, 1);
            }
        } else
            for (const auto &r : p.rows) {
                append(bytes, index.at(r.source), w);
                payload(r);
            }
    }
    if (bytes.size() != sizes[mode])
        throw std::runtime_error("wire accounting mismatch");
    return bytes;
}

inline Program decode_program(const Bytes &bytes) {
    Reader r{bytes};
    unsigned flags = r.read(1), f = r.read(1), n = r.read(2), k = r.read(2);
    if (r.read(2) != 1)
        throw std::runtime_error("unknown version");
    unsigned mode = flags & 7, w = n <= 256 ? 1 : 2;
    if (mode > 3)
        throw std::runtime_error("unknown layout");
    Program p{{}, {}, bool(flags & 8), bool(flags & 16)};
    Slate dict;
    Id last = 0;
    if (mode) {
        for (unsigned i = 0; i < n; ++i) {
            Id id = mode == 3 ? (last += read_varint(r)) : r.read(4);
            dict.push_back(id);
        }
        for (unsigned i = 0; i < f; ++i)
            p.fallback.push_back(mode == 3 ? dict.at(r.read(w)) : dict.at(i));
    } else
        for (unsigned i = 0; i < f; ++i)
            p.fallback.push_back(r.read(4));
    for (unsigned i = 0; i < k; ++i) {
        Id src = !mode ? r.read(4) : (mode == 2 ? dict.at(i) : dict.at(r.read(w)));
        unsigned size = r.read(1);
        Slate v;
        for (unsigned j = 0; j < size; ++j)
            v.push_back(!mode ? r.read(4) : dict.at(r.read(w)));
        if (size)
            p.rows.push_back({src, std::move(v), false});
    }
    if (r.at != bytes.size())
        throw std::runtime_error("trailing bytes");
    return p;
}
} // namespace rv
