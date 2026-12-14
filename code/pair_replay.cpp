#include "widths.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <gmpxx.h>
#include <vector>
using Z=mpz_class;
using std::vector;
bool prime_test(int n){
    if(n<2) return false;
    for(int d=2;d<=n/d;++d) if(n%d==0) return false;
    return true;
}
Z repunit(int x,int h){
    Z top;
    mpz_ui_pow_ui(top.get_mpz_t(),x,h);
    return (top-1)/(x-1);
}
int main(){
    const int C=393216,K=1<<20;
    vector<int> primes,T;
    for(int p=3;p<C;p+=2) if(prime_test(p)){
        primes.push_back(p);
        if(1L*p*p<C) for(int h:{3,5,7,11}){
            Z r=repunit(p,h);
            if(r<C && prime_test(r.get_si())) T.push_back(r.get_si());
        }
    }
    std::sort(T.begin(),T.end());
    assert(T.size()==19 && std::adjacent_find(T.begin(),T.end())==T.end());
    long checked=0,longs=0,nexact=0,opens=0,npairs=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:checked,longs,nexact,opens,npairs)
    for(int i=0;i<(int)primes.size();++i){
        int q=primes[i], L=0;
        for(int v=q;v>1;v/=2) ++L;
        bool qTarget=std::binary_search(T.begin(),T.end(),q);
        int nh=std::upper_bound(primes.begin(),primes.end(),1+K/(4*L))-primes.begin();
        int maxgap=3;
        for(int k=1;k<nh;++k) maxgap=std::max(maxgap,primes[k]-primes[k-1]);
        for(int A:qTarget?primes:T){
            if(A==q || (A>=1792 && q>=1792)) continue;
            ++npairs;checked+=nh;
            bool ATarget=std::binary_search(T.begin(),T.end(),A);
            long M=1;while(M<20000) M*=A;
            assert(M<400000000);
            vector<long> powgap(maxgap+1,1), sumgap(maxgap+1);
            for(int g=1;g<=maxgap;++g){
                powgap[g]=powgap[g-1]*q%M;
                sumgap[g]=(sumgap[g-1]*q+1)%M;
            }
            int previous=0;
            long sum=0;
            for(int k=0;k<nh;++k){
                int h=primes[k],gap=h-previous;
                previous=h;
                sum=(sum*powgap[gap]+sumgap[gap])%M;
                if(h>=23 && sum!=M-1) continue;
                if(h>=23) ++longs;
                ++nexact;
                Z P=repunit(q,h);
                if(P%4!=1 || P<=C) continue;
                Z n=P+1;int v=0;
                while(n%A==0){++v;n/=A;}
                for(int a=v;a<=v+int(ATarget);++a){
                    if(a<=0 || a%2) continue;
                    Z s=repunit(A,a+1);
                    int copies=0;
                    while(s%q==0){++copies;s/=q;}
                    if(copies>=h-1-int(qTarget)){
                        ++opens;std::printf("open %d %d %d %d\n",A,q,h,a);
                    }
                }
            }
        }
    }
    std::printf("summary %ld %ld %ld %ld %ld\n",npairs,checked,longs,nexact,opens);
    return opens!=0;
}
