// Evaluate several scoring rules on the same histories and catalog tie order.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <vector>

extern "C" void evaluate_rules(
    int users, int items, int rules, int cutoffs, const int* ks,
    const float* pos, const float* mag, const float* background,
    const int8_t* labels, const float* coef, double* output) {
    const int kmax = ks[cutoffs - 1];
    std::vector<double> discounts(kmax), ideal(kmax + 1, 0.0);
    for (int k = 0; k < kmax; ++k) {
        discounts[k] = 1.0 / std::log2(k + 2.0);
        ideal[k + 1] = ideal[k] + discounts[k];
    }
    #pragma omp parallel
    {
        std::vector<float> scores(items), work(items);
        std::vector<int> top;
        top.reserve(kmax);
        #pragma omp for schedule(static)
        for (int u = 0; u < users; ++u) {
            const auto offset = static_cast<int64_t>(u) * items;
            const auto* y = labels + offset;
            const int relevant = std::count(y, y + items, int8_t{1});
            const int disliked = std::count(y, y + items, int8_t{-1});
            for (int r = 0; r < rules; ++r) {
                const auto* c = coef + 2*r;
                for (int j = 0; j < items; ++j) {
                    auto t = offset + j;
                    scores[j] = y[j] == -2 ? -std::numeric_limits<float>::infinity() :
                        pos[t] + c[0]*mag[t] + c[1]*background[t];
                }
                std::copy(scores.begin(), scores.end(), work.begin());
                std::nth_element(work.begin(), work.begin()+kmax-1, work.end(), std::greater<float>());
                float boundary = work[kmax - 1];
                top.clear();
                for (int j = 0; j < items; ++j)
                    if (scores[j] > boundary) top.push_back(j);
                for (int j = 0; j < items && static_cast<int>(top.size()) < kmax; ++j)
                    if (scores[j] == boundary) top.push_back(j);
                std::sort(top.begin(), top.end(), [&](int i, int j) {
                    return scores[i] == scores[j] ? i < j : scores[i] > scores[j];
                });
                int hits = 0, bad = 0, at = 0;
                double dcg = 0;
                for (int k = 1; k <= kmax; ++k) {
                    int lab = y[top[k - 1]];
                    if (lab == 1) { ++hits; dcg += discounts[k - 1]; }
                    if (lab == -1) ++bad;
                    if (k == ks[at]) {
                        auto dest = (((static_cast<int64_t>(u)*rules + r)*cutoffs + at)*4);
                        output[dest] = relevant ? dcg / ideal[std::min(k, relevant)] : 0.0;
                        output[dest+1] = relevant ? static_cast<double>(hits) / relevant : 0.0;
                        output[dest+2] = relevant ? static_cast<double>(hits) / std::min(k, relevant) : 0.0;
                        output[dest+3] = disliked ? static_cast<double>(bad) / disliked : 0.0;
                        ++at;
                    }
                }
            }
        }
    }
}
