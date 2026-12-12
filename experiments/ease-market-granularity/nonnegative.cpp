// Conditional negative-magnitude regression. Every column has an independent response.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

extern "C" void recover(int users, int items, int targets, const int* columns,
                        const int* pointer, const int* incident,
                        const int* qptr, const int* qid, const double* qval,
                        double ridge, double tol, int limit,
                        double* first, double* solution, double* diagnostics) {
    #pragma omp parallel
    {
        std::vector<double> residual(users);
        std::vector<unsigned char> blocked(items);
        std::vector<int> active;
        auto dot=[&](int i){
            double v=0;
            for(int a=pointer[i];a<pointer[i+1];++a) v+=residual[incident[a]];
            return v;
        };
        auto add=[&](int i,double v){
            for(int a=pointer[i];a<pointer[i+1];++a) residual[incident[a]]+=v;
        };
        auto degree=[&](int i){return pointer[i+1]-pointer[i];};
        #pragma omp for schedule(dynamic,1)
        for(int t=0;t<targets;++t) {
            double* z=solution+int64_t(t)*items;
            double* init=first+int64_t(t)*items;
            double* measures=diagnostics+int64_t(t)*4;
            const int j=columns[t];
            std::fill(blocked.begin(),blocked.end(),0);
            std::fill(residual.begin(),residual.end(),0.);
            std::fill(z,z+items,0.);
            std::fill(init,init+items,0.);
            active.clear();
            blocked[j]=1;
            add(j,-1.);
            for(int b=qptr[t];b<qptr[t+1];++b){
                blocked[qid[b]]=1;
                add(qid[b],qval[b]);
            }
            // With nonnegative X, every other coordinate subtracts from this correlation.
            for(int i=0;i<items;++i) if(!blocked[i]){
                const double corr=dot(i);
                if(corr>0){
                    active.push_back(i);
                    init[i]=corr/(ridge+degree(i));
                }
            }
            int steps=0;
            double delta;
            do {
                delta=0;
                for(const int i: active){
                    const double next=std::max(0.,(dot(i)+degree(i)*z[i])/(ridge+degree(i)));
                    const double gap=z[i]-next;
                    if(gap!=0.) add(i,gap);
                    delta=std::max(std::abs(gap),delta);
                    z[i]=next;
                }
                ++steps;
            } while (steps<limit && delta>tol);
            // Rebuild the residual and test free-coordinate KKT conditions including screened zeros.
            std::fill(residual.begin(),residual.end(),0.);
            add(j,-1.);
            for(int b=qptr[t];b<qptr[t+1];++b) add(qid[b],qval[b]);
            for(int i:active) if(z[i]>0) add(i,-z[i]);
            double stationarity=0;
            for(int i=0;i<items;++i) if(!blocked[i]){
                double g=ridge*z[i]-dot(i);
                if(z[i]==0) g=std::min(g,0.);
                stationarity+=g*g;
            }
            measures[0]=active.size();
            measures[1]=steps;
            measures[2]=delta;
            measures[3]=std::sqrt(stationarity)/ridge;
        }
    }
}
