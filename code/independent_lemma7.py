"""Independent Lemma 7 audit: LTE bounds, no block/modulus search, Python integers."""
from math import isqrt
from collections import Counter

def primes(n):
    s=bytearray(b'\1')*(n+1);s[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if s[p]:s[p*p::p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(3,n+1,2) if s[p]]

def S(x,h):return (x**h-1)//(x-1)
def valuation(n,p):
    v=0
    while n%p==0:n//=p;v+=1
    return v

def audit(k,C,cap,smallcut):
    ps=primes(C); Pset=set(ps)
    T=set()
    for u in ps:
        if u*u>=C:break
        for d in ps:
            r=S(u,d)
            if r>C:break
            if r in Pset:T.add(r)
    ps=[p for p in ps if p<cap]
    counts=Counter();maxw=0; maxh=0; survivors=[]
    for q in ps:
        B=q.bit_length(); lim=1+4**k//(4*(B-1))
        for A in (ps if q in T else sorted(T)):
            if A==q or A>=cap or min(A,q)>=smallcut:continue
            counts['pairs']+=1
            # w=v_q(A^(q-1)-1), computed without constructing the power.
            w=1; modulus=q*q
            while pow(A,q-1,modulus)==1:w+=1;modulus*=q
            maxw=max(w,maxw)
            # a+1 <= B*h+2 because P+1 <= q^h < 2^(B*h) and A>=3.
            # LTE gives v_q(S_{a+1}(A)) <= w+v_q(a+1).
            # Hence q^(h-1-I-w) <= B*h+2 if exponent positive.
            # Once violated it stays violated for every larger h: q>=3.
            I=int(q in T)
            h=3
            while h<=lim and (h-1-I-w<=0 or q**(h-1-I-w)<=B*h+2):
                if all(h%d for d in range(2,isqrt(h)+1)):
                    counts['exact lengths']+=1;maxh=max(maxh,h)
                    P=S(q,h)
                    if P>C and P%4==1:
                        v=valuation(P+1,A)
                        for a in range(v,v+int(A in T)+1):
                            if a>=2 and a%2==0:
                                counts['even exponent tests']+=1
                                if S(A,a+1)%q**(h-1-I)==0:survivors.append((A,q,h,a))
                h+=2
    print(k,dict(counts),'maximum w',maxw,'maximum h tested',maxh,'survivors',survivors,flush=True)
    assert not survivors

if __name__=='__main__':
    audit(10,393216,393217,1792)
    audit(11,2200,2048,2048)
