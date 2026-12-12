// Calculate eight controls from the same sparse row and column margins in one pass.
#include <algorithm>
#include <cstdint>
#include <vector>

extern "C" void two_sides(int users,int items,int groups,const int* hptr,const int* history,
   const int* codes,const int* size,const int* zptr,const int* zid,
   const int* rptr,const int* rid,const float* r,const float* l,const float* l_bal,
   const float* l_large,const int* cptr,const int* cid,const float* c,const float* c_bal,
   const int* aptr,const int* aid,const float* a,float* out) {
    const int64_t pitch=int64_t(users)*items;
    #pragma omp parallel
    {
        std::vector<int> marked(items),valid(groups),row(groups);
        std::vector<float> tr(groups),block(groups);
        #pragma omp for schedule(static)
        for(int u=0;u<users;++u){
            float* dst=out+int64_t(u)*items;
            std::fill(tr.begin(),tr.end(),0.f);
            std::fill(block.begin(),block.end(),0.f);
            for(int k=hptr[u];k<hptr[u+1];++k){
                const int i=history[k],g=codes[i];
                if(g<0) continue;
                for(int q=zptr[i];q<zptr[i+1];++q) marked[zid[q]]=k+1;
                for(int q=rptr[i];q<rptr[i+1];++q){
                    const int b=rid[q];
                    row[b]=q;
                    valid[b]=k+1;
                    tr[b]+=r[q]/size[b];
                }
                for(int q=aptr[g];q<aptr[g+1];++q) block[aid[q]]+=a[q];
                for(int q=cptr[g];q<cptr[g+1];++q){
                    const int j=cid[q],b=codes[j];
                    dst[2*pitch+j]+=c[q]/size[g];
                    if(valid[b]!=k+1) continue;
                    const int slot=row[b];
                    const float v=l[slot]*c[q];
                    dst[4*pitch+j]+=v;
                    if(marked[j]!=k+1 && i!=j) {
                        dst[5*pitch+j]+=v;
                        dst[6*pitch+j]+=l_bal[slot]*c_bal[q];
                        dst[7*pitch+j]+=l_large[slot]*c_bal[q];
                    }
                }
            }
            for(int j=0;j<items;++j) if(codes[j]>=0){
                const int g=codes[j];
                dst[j]=block[g];
                dst[pitch+j]=tr[g];
                dst[3*pitch+j]=tr[g]+dst[2*pitch+j]-block[g];
            }
        }
    }
}
