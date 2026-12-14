#include "widths.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <vector>

struct SquareTest {
    int t;
    std::vector<unsigned char> allowed;
    explicit SquareTest(int prime):t(prime),allowed(t*(t-1)) {
        std::vector<bool> twice_square(t);
        for(int w=0;w<t;++w) twice_square[2*w*w%t]=true;
        for(int x=2;x<t;++x) {
            int sum=0;
            for(int j=0;j<t-1;++j) {
                allowed[x*(t-1)+j]=twice_square[(1+sum)%t];
                sum=(1+x*sum)%t;
            }
        }
    }
};
int main(){
    constexpr int K=1<<20, cap=393216;
    std::vector<bool> prime(cap+1,true);
    prime[0]=prime[1]=false;
    for(int d=2;d*d<=cap;++d) if(prime[d])
        for(int n=d*d;n<=cap;n+=d) prime[n]=false;
    std::vector<int> hs,qs;
    for(int n=3;n<=cap;n+=2) if(prime[n]){
        qs.push_back(n);
        if(n<=1+K/4) hs.push_back(n);
    }
    std::vector<SquareTest> tests;
    for(int t=3;t<=251;t+=2) if(prime[t]) tests.emplace_back(t);
    long long all=0,open=0;
    #pragma omp parallel for schedule(dynamic,32) reduction(+:all,open)
    for(int i=0;i<static_cast<int>(qs.size());++i) {
        int q=qs[i],L=0;
        while((2<<L)<=q) ++L;
        int cut=1+K/(4*L);
        for(int h:hs){
            if(h>cut) break;
            ++all;
            if(q%4==1 && h%4!=1) continue;
            bool possible=true;
            for(const auto& f:tests){
                int x=q%f.t;
                if(x>=2 && !f.allowed[x*(f.t-1)+h%(f.t-1)]) {
                    possible=false;
                    break;
                }
            }
            if(possible){
                ++open;
                std::printf("check %d %d\n",q,h);
            }
        }
    }
    std::printf("summary %zu %lld %lld\n",qs.size(),all,open);
    return open!=0;
}
