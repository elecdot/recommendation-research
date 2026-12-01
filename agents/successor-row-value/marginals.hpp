#pragma once

// Select consecutive prefixes. Among a short priority queue shortlist, price the actual
// change to the shared dictionary including the source key and any newly introduced ID.
inline Prefix layer_order(const Design &g, const float *scores, unsigned stride, const float *features,
                          const float *levels, const Option &o, bool whole_steps) {
    struct Step {
        double priority, gain;
        unsigned i, end;
    };
    auto comp = [](const Step &a, const Step &b) {
        return a.priority == b.priority ? a.i > b.i : a.priority < b.priority;
    };
    std::priority_queue<Step, std::vector<Step>, decltype(comp)> queue(comp);
    std::vector<unsigned> lengths(g.p.rows.size());
    Cost cost(g.p.fallback);
    Prefix p;
    p.wire = {cost.bytes()};
    p.total = {0};
    auto value = [&](unsigned i, unsigned l) {
        if (!l)
            return 0.;
        auto f = features + size_t(i) * NF;
        auto v = levels + (size_t(i) * 8 + l - 1) * 4;
        double reach = f[0];
        if (o.col == 2)
            return reach * std::log2(1. + l);
        if (o.col == 1)
            return reach * v[2];
        if (o.col == 4)
            return reach * v[3];
        double conditional = std::max(0.f, v[0]) + 2.5 * std::max(0.f, v[1]);
        if (o.col == 11) {
            auto full = levels + (size_t(i) * 8 + g.p.rows[i].targets.size() - 1) * 4;
            double fullplug = std::max(0.f, full[0]) + 2.5 * std::max(0.f, full[1]);
            double adjustment = scores[size_t(i) * stride + 11] - reach * fullplug;
            return std::max(0.,
                            reach * conditional + adjustment * double(l) / g.p.rows[i].targets.size());
        }
        return reach * conditional;
    };
    auto best = [&](unsigned i, bool exact) {
        const auto &r = g.p.rows[i];
        unsigned before = lengths[i];
        Step result{0, 0, i, before};
        for (unsigned end = before + 1; end <= r.targets.size(); ++end) {
            if (whole_steps && end != r.targets.size())
                continue;
            if (end != 1 && end != 2 && end != 4 && end != r.targets.size())
                continue;
            double gain = value(i, end) - value(i, before);
            double charge =
                exact ? cost.marginal(r, before, end) : ((before ? 0. : 5.) + 2.5 * (end - before));
            if (gain / charge > result.priority)
                result = {gain / charge, gain, i, end};
        }
        return result;
    };
    for (unsigned i = 0; i < g.p.rows.size(); ++i)
        if (o.scope || g.p.rows[i].incumbent) {
            auto s = best(i, false);
            if (s.gain > 1e-14)
                queue.push(s);
        }
    while (!queue.empty()) {
        std::array<Step, 6> options;
        unsigned n = 0, pick = 0;
        Step chosen{};
        while (n < options.size() && !queue.empty()) {
            options[n] = queue.top();
            queue.pop();
            auto exact = best(options[n].i, true);
            if (exact.priority > chosen.priority) {
                chosen = exact;
                pick = n;
            }
            ++n;
        }
        for (unsigned j = 0; j < n; ++j)
            if (j != pick)
                queue.push(options[j]);
        if (chosen.gain <= 1e-14)
            continue;
        unsigned i = chosen.i;
        cost.extend(g.p.rows[i], lengths[i], chosen.end);
        lengths[i] = chosen.end;
        p.order.push_back(i);
        p.length.push_back(chosen.end);
        p.wire.push_back(cost.bytes());
        p.total.push_back(p.total.back() + chosen.gain);
        auto next = best(i, false);
        if (next.gain > 1e-14)
            queue.push(next);
        // Larger prefixes cannot meet any budget in this study. Finish computing the
        // predictable tail utility upper bound cheaply, to use absolute-risk stopping.
        if (cost.bytes() > 1004)
            break;
    }
    // Risk stopping uses an upper bound on remaining gain. The variable-depth arm
    // checks even intermediate lengths; for monotone probability mass the full row attains the bound.
    double remainder = 0;
    for (unsigned i = 0; i < g.p.rows.size(); ++i)
        if (o.scope || g.p.rows[i].incumbent) {
            double maxv = value(i, lengths[i]);
            for (unsigned k = lengths[i] + 1; k <= g.p.rows[i].targets.size(); ++k)
                if (!whole_steps || k == g.p.rows[i].targets.size())
                    maxv = std::max(maxv, value(i, k));
            remainder += maxv - value(i, lengths[i]);
        }
    if (remainder > 1e-12) {
        p.total.push_back(p.total.back() + remainder);
        p.wire.push_back(UINT32_MAX);
    }
    return p;
}
