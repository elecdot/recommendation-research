// Exact-coordinate updates for a nonnegative, zero-diagonal ridge recommender.
#include <algorithm>
#include <cmath>
#include <vector>

extern "C" void nonnegative_ridge(int users, int items, const int* item_ptr,
    const int* user_id, const int* gram_ptr, const int* neighbor, const float* counts,
    double ridge, double tolerance, int max_sweeps, float* result, double* violation,
    int* sweeps) {
    #pragma omp parallel
    {
        std::vector<double> prediction(users);
        #pragma omp for schedule(dynamic, 8)
        for (int target=0; target<items; ++target) {
            std::fill(prediction.begin(), prediction.end(), 0.0);
            int start=gram_ptr[target], end=gram_ptr[target+1];
            std::vector<double> w(end-start, 0.0);
            std::vector<int> order;
            double scale=1;
            for (int e=start; e<end; ++e) {
                if (neighbor[e] != target) {
                    order.push_back(e);
                    scale=std::max(scale, double(counts[e]));
                }
            }
            std::sort(order.begin(), order.end(), [&](int i, int j){
                return counts[i] == counts[j] ? neighbor[i] < neighbor[j] : counts[i] > counts[j];
            });
            for (int it=1; it<=max_sweeps; ++it) {
                for (int e: order) {
                    const int src=neighbor[e], first=item_ptr[src], last=item_ptr[src+1];
                    double dot=0, old=w[e-start];
                    for (int k=first; k<last; ++k) {
                        dot += prediction[user_id[k]];
                        if (old==0 && dot>counts[e]+1e-9) break;
                    }
                    double next=std::max(0.0, old+(counts[e]-dot-ridge*old)/(last-first+ridge));
                    if (next != old) {
                        double delta=next-old;
                        for (int k=first; k<last; ++k) prediction[user_id[k]] += delta;
                        w[e-start]=next;
                    }
                }
                if (it==1 || it%5==0 || it==max_sweeps) {
                    double worst=0;
                    for (int e: order) {
                        const int src=neighbor[e];
                        double g=counts[e]-ridge*w[e-start];
                        for (int k=item_ptr[src]; k<item_ptr[src+1]; ++k)
                            g-=prediction[user_id[k]];
                        worst=std::max(worst, w[e-start]>0 ? std::abs(g) : g);
                    }
                    violation[target]=worst/scale;
                    sweeps[target]=it;
                    if (worst<=tolerance*scale) break;
                }
            }
            std::copy(w.begin(), w.end(), result+start);
        }
    }
}
