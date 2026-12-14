#include "widths.hpp"
#define main source_program
#include "audit_batch.cpp"
#undef main
#include <set>
int main(){
    #ifndef CAP
#define CAP 393216
#endif
    constexpr int cap=CAP,K=1<<(2*LEVEL);
    const int sieve_end=std::max(251,cap);
    vector<int> spf(sieve_end+1),bases;
    for(int i=2;i<=sieve_end;++i) if(!spf[i]){
        for(int j=i;j<=sieve_end;j+=i) if(!spf[j]) spf[j]=i;
        if(i!=2 && i<=cap) bases.push_back(i);
    }
    vector<Field> fields;
    for(int t=3;t<=251;t+=2) if(spf[t]==t) fields.emplace_back(t);
    std::set<int> single;
    for(int u:bases){
        if(u*u>=cap) break;
        long s=1;
        for(int d=2;s<=cap;++d){
            s=1+u*s;
            if(d>=3 && spf[d]==d && s<=cap && spf[s]==s){
                assert(single.insert(s).second);
                std::printf("single %d %d %ld\n",u,d,s);
            }
        }
    }
    long long count=0,exact=0,open=0;
    #pragma omp parallel for schedule(dynamic,4) reduction(+:count,exact,open)
    for(int i=0;i<(int)bases.size();++i){
        int r=bases[i],L=0;
        while((2<<L)<=r) ++L;
        vector<int> degrees;
        for(int a=1;a<= (r-1)/a;++a){
            if((r-1)%a) continue;
            int c=(r-1)/a;
            if(a>2 && spf[a]==a) degrees.push_back(a);
            if(c!=a && c>2 && spf[c]==c) degrees.push_back(c);
        }
        if(degrees.empty()) continue;
        for(int b=3;b<=K/L;b+=2){
            int residue=pw(r,b,b);
            for(int d:degrees) if(d%b==residue){
                ++count;
                bool possible=true;
                for(auto& f:fields) if(f.rejects(d,b,r%f.p)){
                    possible=false;
                    break;
                }
                if(!possible) continue;
                ++exact;
                Z power,u,top;
                mpz_ui_pow_ui(power.get_mpz_t(),r,b);
                mpz_root(u.get_mpz_t(),power.get_mpz_t(),d-1);
                mpz_pow_ui(top.get_mpz_t(),u.get_mpz_t(),d);
                if(u>10000 && top==1+power*(u-1)){
                    ++open;std::printf("open %d %d %d\n",r,d,b);
                }
            }
        }
    }
    std::printf("summary %zu %lld %lld %lld\n",single.size(),count,exact,open);
    return open!=0;
}
