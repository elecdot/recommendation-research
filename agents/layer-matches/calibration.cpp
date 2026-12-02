#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

// Candidate columns arrive in ascending ID order, so insertion after equals
// implements the same ties as a stable descending sort.
extern "C" void assess(int n, int m, int nw, const float *features, const float *weights,
                       const uint8_t *relevant, const int32_t *groups, const double *inv_ideal,
                       double *out) {
    std::array<double, 10> discounts{};
    for (int k = 0; k < 10; ++k) discounts[k] = 1.0 / std::log2(k + 2.0);
    const int stride = n * m;
    for (int w = 0; w < nw; ++w) {
        const float *coeff = weights + 4 * w;
        for (int u = 0; u < n; ++u) {
            std::array<float, 10> best;
            std::array<int, 10> columns{};
            best.fill(-std::numeric_limits<float>::infinity());
            const float *p = features + u * m;
            for (int j = 0; j < m; ++j) {
                const float s = coeff[0] * p[j] + coeff[1] * p[stride + j]
                              + coeff[2] * p[2 * stride + j] + coeff[3] * p[3 * stride + j];
                if (s <= best[9]) continue;
                int pos = 9;
                while (pos > 0 && s > best[pos - 1]) {
                    best[pos] = best[pos - 1];
                    columns[pos] = columns[pos - 1];
                    --pos;
                }
                best[pos] = s;
                columns[pos] = j;
            }
            double dcg = 0;
            for (int k = 0; k < 10; ++k) dcg += discounts[k] * relevant[u * m + columns[k]];
            out[w * 4] += dcg * inv_ideal[u];
            out[w * 4 + 1 + groups[u]] += dcg * inv_ideal[u];
        }
    }
}
