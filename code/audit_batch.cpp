#include "widths.hpp"
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <atomic>
#include <omp.h>
#include <gmpxx.h>
#ifndef LEVEL
#define LEVEL 10
#endif
using Z=mpz_class;
using std::vector;

// Left-to-right exponentiation, using only residues below m.
long pw(long base, int exponent, int m) {
    if (exponent == 0) return 1 % m;
    long result = 1;
    base %= m;
    for (int bit = 1 << (31-__builtin_clz(exponent)); bit; bit >>= 1) {
        result = result * result % m;
        if (exponent & bit) result = result * base % m;
    }
    return result;
}

// Concatenate blocks of base-p digits from the low bits of the length.
int sum_mod(int p, int length, int m) {
    long result=0, multiplier=1, block=1, step=p%m;
    while (length) {
        if (length & 1) {
            result=(result+multiplier*block)%m;
            multiplier=multiplier*step%m;
        }
        block=block*(1+step)%m;
        step=step*step%m;
        length/=2;
    }
    return result;
}
struct Field {
    int p;
    vector<unsigned char> image;
    explicit Field(int t):p(t),image(t*(t-1)) {
        for (int x=2;x<t;++x) {
            int inverse=pw(x-1,t-2,t), power=1;
            for (int j=0;j<t-1;++j) {
                int value=(power+t-1)*inverse%t;
                image[j*t+value]=1;
                power=power*x%t;
            }
        }
    }
    bool rejects(int d,int b,int a) const {
        int target=pw(a,b,p);
        bool hit=image[(d%(p-1))*p+target] || target==d%p;
        if (b==1 && target==1) hit=true;
        return !hit;
    }
};
void run(int p, const vector<int>& spf, const vector<Field>& tests, std::atomic<long>& unresolved){
    constexpr int K=1<<(2*LEVEL);
    int L=0;while((1<<(L+1))<p)L++;
    const int cut=1+K/(5*L),lim=std::max(1+K/19,(L+1)*cut+1);
    assert(lim < static_cast<int>(spf.size()));
    assert(spf[p]==p);
    vector<vector<int>> degrees(cut+1);
    long lengths=0,composite=0,unmarked=0,marked=0,fallback=0,open=0;

    // Generate proper prime divisors by factoring v-1 for each test prime v.
    vector<unsigned char> discard(cut+1);
    for (int l=3;l<=cut;l+=2)
        if (spf[l]==l && p%l==1) discard[l]=1;
    for (int v=3;v<=lim;v+=2) {
        if (spf[v]!=v || p%v<=1) continue;
        for (int rest=v-1;rest>1;) {
            int l=spf[rest];
            while (rest%l==0) rest/=l;
            if (l==2 || l>cut || discard[l] || pw(p,l,v)!=1) continue;
            long sum=0;
            for (int i=0;i<l && sum<=v;++i) sum=1+p*sum;
            if (sum>v) discard[l]=1;
        }
    }
    for (int l=3;l<=cut;l+=2) if (spf[l]==l) {
        ++lengths;
        if (discard[l]) ++composite;
        else degrees[l].push_back(p);
    }
    // Recover the order by multiplying its independent prime-power parts.
    for (int d=3;d<=lim;d+=2) {
        if (d==p || spf[d]!=d) continue;
        int order=1;
        if (p%d==1) order=d;
        else for (int rest=d-1;rest>1;) {
            int t=spf[rest], part=1;
            while (rest%t==0) { rest/=t; part*=t; }
            int component=pw(p,(d-1)/part,d);
            while (component!=1) {
                order*=t;
                component=pw(component,t,d);
            }
        }
        for(int l=1+order;l<=cut;l+=order)
            if(!degrees[l].empty()) degrees[l].push_back(d);
    }
    for(int l=3;l<=cut;l+=2)if(!degrees[l].empty()){
        vector<int> res;for(auto& f:tests)res.push_back(sum_mod(p,l,f.p));
        auto reject=[&](int d,int b){
            for(unsigned i=0;i<res.size();i++)if(tests[i].rejects(d,b,res[i]))return true;
            fallback++;Z r,R,u,top;mpz_ui_pow_ui(r.get_mpz_t(),p,l);r=(r-1)/(p-1);
            mpz_pow_ui(R.get_mpz_t(),r.get_mpz_t(),b);mpz_root(u.get_mpz_t(),R.get_mpz_t(),d-1);
            mpz_pow_ui(top.get_mpz_t(),u.get_mpz_t(),d);
            if(u!=p&&u>=3&&top==1+R*(u-1)){std::fprintf(stderr,"open %d %d %d %d\n",p,l,d,b);return false;}
            return true;
        };
        assert(std::count(degrees[l].begin(),degrees[l].end(),l)==1);
        for(int d:degrees[l])if(d!=l&&d-1<(L+1)*l){unmarked++;if(!reject(d,1))open++;}
        // Keep every odd prime degree; the size condition alone bounds this list.
        vector<int> ds;for(int d:degrees[l])if(19LL*(d-1)<K)ds.push_back(d);
        if(ds.empty())continue;
        for(int b=3;b<=K/(L*(l-1));b+=2){
            int z=pw(sum_mod(p,l,b),b,b);
            for(int d:ds)if(d%b==z&&1LL*(L+1)*l*b>19LL*(d-1)){marked++;if(!reject(d,b))open++;}
        }
    }
    std::printf("%d %d %ld %ld %ld %ld %ld %ld\n",p,cut,lengths,composite,unmarked,marked,fallback,open);
    unresolved+=open;
}
int main(int argc,char** argv) {
    assert(argc==3 && sizeof(long)>=8);
    int first=std::atoi(argv[1]),last=std::atoi(argv[2]);
    assert(first>=3 && last<=393216 && first<=last);
    const int bound=std::max(524288,2*(1+((1<<(2*LEVEL))/5))+2);
    vector<int> spf(bound+1);
    for(int i=2;i<=bound;++i) if(!spf[i])
        for(int j=i;j<=bound;j+=i) if(!spf[j]) spf[j]=i;
    vector<Field> tests;
    for(int t=3;t<=251;t+=2) if(spf[t]==t) tests.emplace_back(t);
    vector<int> bases;
    for(int p=first;p<=last;++p) if(spf[p]==p) bases.push_back(p);
    std::atomic<long> unresolved{0};
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<static_cast<int>(bases.size());++i)
        run(bases[i],spf,tests,unresolved);
    return unresolved.load()!=0;
}
