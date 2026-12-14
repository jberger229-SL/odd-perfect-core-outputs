#include "widths.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <utility>
#include <vector>
#include <gmpxx.h>
using Z=mpz_class;
using std::vector;
using Elem=std::pair<long,int>;
constexpr int cap=393216,K=1<<20;
long inverse(long n,long modulus){
    long oldr=modulus,r=n,oldv=0,v=1;
    while(r) {
        long d=oldr/r, nr=oldr-d*r, nv=oldv-d*v;
        oldr=r;r=nr;oldv=v;v=nv;
    }
    assert(oldr==1);
    return (oldv%modulus+modulus)%modulus;
}
Z power(int p,int n){Z z;mpz_ui_pow_ui(z.get_mpz_t(),p,n);return z;}
int main(){
    static_assert(sizeof(long)>=8);
    vector<bool> prime(cap+1,true),target(cap+1,false);
    prime[0]=prime[1]=false;
    for(int j=2;j*j<=cap;++j) if(prime[j])
        for(int i=j*j;i<=cap;i+=j) prime[i]=false;
    vector<int> small, T;
    for(int p=3;p<=cap;p+=2) if(prime[p]){
        small.push_back(p);
        if(1L*p*p>=cap) continue;
        long s=1;
        for(int d=2;s<=cap;++d){
            s=1+s*p;
            if(d>=3 && prime[d] && s<=cap && prime[s]){
                assert(!target[s]);target[s]=true;T.push_back(s);
            }
        }
    }
    assert(T.size()==19);
    long long pairs=0,longs=0,exact=0,open=0,raw=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:pairs,longs,exact,open,raw)
    for(int i=0;i<(int)small.size();++i){
        int q=small[i];
        int L=0;while((2<<L)<=q) ++L;
        int limit=1+K/(4*L);
        int width=1;while(width*width<=limit) ++width;
        int nh=0;for(int h=3;h<=limit;h+=2) nh+=prime[h];
        for(int A:target[q]?small:T){
            if(q==A || std::min(A,q)>=1792) continue;
            ++pairs;raw+=nh;
            auto check=[&](int h){
                ++exact;
                if(q%4==1 && h%4!=1) return;
                Z P=(power(q,h)-1)/(q-1);
                if(P<=cap) return;
                Z number=P+1,cof,pA=A,pq=q;
                int v=mpz_remove(cof.get_mpz_t(),number.get_mpz_t(),pA.get_mpz_t());
                for(int a=v;a<=v+int(target[A]);++a) if(a>=2 && a%2==0){
                    Z sum=(power(A,a+1)-1)/(A-1);
                    int copies=mpz_remove(cof.get_mpz_t(),sum.get_mpz_t(),pq.get_mpz_t());
                    if(copies<h-1-int(target[q])) continue;
                    ++open;std::printf("open %d %d %d %d %d\n",A,q,h,a,copies);
                }
            };
            for(int h=3;h<23;h+=2) if(prime[h]) check(h);
            long M=A;while(M<10000) M*=A;
            assert(M<100000000L);
            vector<Elem> baby;long val=1;
            for(int j=0;j<width;++j){baby.emplace_back(val,j);val=(val*q)%M;}
            std::sort(baby.begin(),baby.end());
            long step=inverse(val,M), desired=((2L-q)%M+M)%M;
            for(int offset=0;offset<=limit;offset+=width){
                auto it=std::lower_bound(baby.begin(),baby.end(),Elem(desired,0));
                for(;it!=baby.end()&&it->first==desired;++it){
                    int h=offset+it->second;
                    if(h>=23 && h<=limit && prime[h]){++longs;check(h);}
                }
                desired=desired*step%M;
            }
        }
    }
    std::printf("summary %lld %lld %lld %lld %lld\n",pairs,raw,longs,exact,open);
    return open!=0;
}
