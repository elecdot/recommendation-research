// Cloud-side range iteration on the conditional score matrix restricted to this packet.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

struct Entry { unsigned source, dest; float weight; };

inline void orthogonalize(std::vector<float> &q, unsigned n, unsigned d) {
    for (unsigned k=0;k<d;++k) {
        for (unsigned j=0;j<k;++j) {
            double product=0;
            for (unsigned i=0;i<n;++i) product+=q[i*d+k]*q[i*d+j];
            for (unsigned i=0;i<n;++i) q[i*d+k]-=product*q[i*d+j];
        }
        double norm=0;
        for (unsigned i=0;i<n;++i) norm+=q[i*d+k]*q[i*d+k];
        float scale=norm>1e-16 ? 1./std::sqrt(norm) : 0.;
        for (unsigned i=0;i<n;++i) q[i*d+k]*=scale;
    }
}

struct FloatFactors { std::vector<float> source, destination; };

inline FloatFactors project_factors(const std::vector<Entry> &entries, unsigned n, unsigned d) {
    std::vector<float> q(n*d), left(n*d);
    std::mt19937 rng(7321);
    for (auto &x:q) x=(int(rng()%65536)-32768)/32768.f;
    orthogonalize(q,n,d);
    for (unsigned iter=0;iter<4;++iter) {
        std::fill(left.begin(),left.end(),0);
        for (auto e:entries)
            for (unsigned k=0;k<d;++k) left[e.source*d+k]+=e.weight*q[e.dest*d+k];
        if (iter==3) break;
        std::fill(q.begin(),q.end(),0);
        for (auto e:entries)
            for (unsigned k=0;k<d;++k) q[e.dest*d+k]+=e.weight*left[e.source*d+k];
        orthogonalize(q,n,d);
    }
    return {std::move(left),std::move(q)};
}

inline std::vector<uint8_t> factorize(const std::vector<Entry> &entries, unsigned n, unsigned d) {
    auto factors=project_factors(entries,n,d);
    std::vector<uint8_t> bytes;
    for (auto *table:{&factors.source,&factors.destination}) {
        float largest=1e-12f;
        for (auto x:*table) largest=std::max(largest,std::abs(x));
        for (auto x:*table) bytes.push_back(int8_t(std::round(x*(127.f/largest))));
    }
    return bytes;
}
