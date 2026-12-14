#include "widths.hpp"
#include <cassert>
#include <cstdio>
#include <vector>
using std::vector;
int power(int a,int n,int t){
    int y=1;
    for(;n;n/=2,a=a*a%t) if(n%2) y=y*a%t;
    return y;
}
bool prime(int n) {
    if(n<2) return false;
    for(int p=2;p<=n/p;++p) if(n%p==0) return false;
    return true;
}
int main(){
    const int C=393216,K=1<<20;
    vector<vector<unsigned char>> permits(252);
    for(int t=3;t<=251;t+=2) if(prime(t)){
        vector<bool> allowed(t);
        for(int w=0;w<t;++w) allowed[(2*w*w)%t]=true;
        permits[t].resize(t*(t-1));
        for(int x=2;x<t;++x){
            int inverse=power(x-1,t-2,t);
            for(int h=0;h<t-1;++h){
                int s=(power(x,h,t)+t-1)*inverse%t;
                permits[t][x*(t-1)+h]=allowed[(1+s)%t];
            }
        }
    }
    vector<int> primes;
    for(int n=3;n<=C;n+=2) if(prime(n)) primes.push_back(n);
    long checked=0,open=0;
    #pragma omp parallel for schedule(dynamic,8) reduction(+:checked,open)
    for(int i=0;i<(int)primes.size();++i){
        int q=primes[i],L=0;
        for(int z=q;z>1;z/=2) ++L;
        for(int h:primes){
            if(4L*L*(h-1)>K) break;
            ++checked;
            int mod4=0;
            for(int j=0;j<h%4;++j) mod4=(1+q*mod4)%4;
            if(mod4!=1) continue;
            bool ok=true;
            for(int t=3;t<=251 && ok;t+=2) if(!permits[t].empty() && q%t>=2){
                ok=permits[t][(q%t)*(t-1)+h%(t-1)];
            }
            if(ok){++open;std::printf("open %d %d\n",q,h);}
        }
    }
    std::printf("summary %zu %ld %ld\n",primes.size(),checked,open);
    return open!=0;
}
