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
long pw(long a,int n,int m){
    long v=1;for(;n;n/=2,a=a*a%m)if(n%2)v=v*a%m;return v;
}
int sum_mod(int p,int n,int m){
    // Integer geometric sum modulo m; the modulus (p-1)m can be large.
    long M=long(p-1)*m;
    if(M<=2000000000L)return (pw(p,n,M)-1)/(p-1);
    long a=1,s=0;
    for(int bit=1<<(31-__builtin_clz(n));bit;bit/=2){
        s=s*(1+a)%m;a=a*a%m;if(bit&n){s=(s+a)%m;a=a*p%m;}
    }
    return s;
}
struct Field{
    int p;vector<unsigned char> image;
    explicit Field(int t):p(t),image(t*(t-1)){
        for(int x=2;x<p;x++){int y=0;for(int i=0;i<p-1;i++){image[i*p+y]=1;y=(1+x*y)%p;}}
    }
    bool rejects(int d,int b,int a)const{
        int y=b==1?a:pw(a,b,p);
        return y!=d%p&&(b!=1||y!=1)&&!image[(d%(p-1))*p+y];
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
    for(int l=3;l<=cut;l+=2)if(spf[l]==l){
        lengths++;bool factor=(p-1)%l==0;
        for(int v=2*l+1;v<=lim&&!factor;v+=2*l)
            if(spf[v]==v&&p%v!=1&&pw(p,l,v)==1){
                // For l>=11 even S_l(5) exceeds lim; compare explicitly otherwise.
                long s=1;
                for(int i=1;i<l&&s<=v;i++)s=1+p*s;
                factor=s>v;
            }
        if(factor)composite++;else degrees[l].push_back(p);
    }
    for(int d=3;d<=lim;d+=2)if(d!=p&&spf[d]==d){
        int ord=d-1;
        if(p%d==1)ord=d;
        else for(int z=d-1;z>1;){
            int t=spf[z];while(z%t==0)z/=t;
            while(ord%t==0&&pw(p,ord/t,d)==1)ord/=t;
        }
        for(int l=1+ord;l<=cut;l+=ord)if(!degrees[l].empty())degrees[l].push_back(d);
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
