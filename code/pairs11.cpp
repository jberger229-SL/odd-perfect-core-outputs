#include "widths.hpp"
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
#include <gmpxx.h>
using Z=mpz_class;
bool prime(int n){
    if(n<2) return false;
    for(int j=2;j<=n/j;++j) if(n%j==0) return false;
    return true;
}
bool target(int n){return n==13 || n==31 || n==307 || n==1093 || n==1723;}
Z powz(int p,int n){
    Z out;
    mpz_ui_pow_ui(out.get_mpz_t(),p,n);
    return out;
}
int main(){
    const int K=1<<22;
    std::vector<bool> primes(2+K/4,true);
    primes[0]=primes[1]=false;
    for(int i=2;i*i<(int)primes.size();++i) if(primes[i])
        for(int j=i*i;j<(int)primes.size();j+=i) primes[j]=false;
    long long pairs=0, tested=0, large=0, exact=0, open=0;
    for(int q=3;q<2048;q+=2) if(prime(q)){
        int L=0;
        while ((2<<L)<=q) ++L;
        int cut=1+K/(4*L);
        for(int A=3;A<2048;A+=2) if(prime(A) && A!=q && (target(A)||target(q))){
            ++pairs;
            long modulus=1;
            while(modulus<1000000) modulus*=A;
            // P=S_h(q), plus one is tested modulo modulus for every length.
            long sum=0;
            for(int h=1;h<=cut;++h){
                sum=(sum*q+1)%modulus;
                if(h<3 || !primes[h]) continue;
                ++tested;
                if(h>=23 && sum!=modulus-1) continue;
                if(h>=23) ++large;
                ++exact;
                Z P=(powz(q,h)-1)/(q-1);
                if(P%4!=1) continue;
                Z n=P+1, cofactor, base=A;
                int v=mpz_remove(cofactor.get_mpz_t(),n.get_mpz_t(),base.get_mpz_t());
                for(int a:{v,v+1}){
                    if(a<2 || a%2 || (a>v && !target(A))) continue;
                    Z divisor_sum=(powz(A,a+1)-1)/(A-1);
                    int required=h-1-(target(q)?1:0);
                    Z val_base=q;
                    int copies=mpz_remove(cofactor.get_mpz_t(),divisor_sum.get_mpz_t(),val_base.get_mpz_t());
                    if(copies<required) continue;
                    std::cout<<"open "<<A<<" "<<q<<" "<<h<<" "<<a<<" "<<copies<<std::endl;
                    ++open;
                }
            }
        }
    }
    std::cout<<"summary "<<pairs<<" "<<tested<<" "<<large<<" "<<exact<<" "<<open<<std::endl;
    return open!=0;
}
