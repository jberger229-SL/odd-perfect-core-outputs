from collections import defaultdict
from math import isqrt

def sieve(n):
    prime=bytearray([1])*(n+1)
    prime[:2]=bytes(2)
    for p in range(2,isqrt(n)+1):
        if prime[p]:
            prime[p*p::p]=bytes((n-p*p)//p+1)
    return prime

def repunit(q,h):
    return (q**h-1)//(q-1)

def possible_large(q,limit,modulus):
    # Every h=block*width+j with q**h == 2-q modulo modulus.
    width=isqrt(limit)+1
    baby=defaultdict(list)
    power=1
    for j in range(width):
        baby[power].append(j)
        power=power*q%modulus
    inv=pow(power,-1,modulus)
    desired=(2-q)%modulus
    for block in range(limit//width+1):
        for j in baby.get(desired,()):
            h=block*width+j
            if 29<=h<=limit:
                yield h
        desired=desired*inv%modulus

def check():
    K=4**11
    prime=sieve(1+K//4)
    small=[p for p in range(3,2048,2) if prime[p]]
    targets={r for u in small if u*u<2200 for d in [3,5,7]
             if (r:=repunit(u,d))<=2200 and prime[r]}
    assert targets=={13,31,307,1093,1723}
    short=[p for p in range(3,29,2) if prime[p]]
    pairs=large=exact=0
    for q in small:
        limit=1+K//(4*(q.bit_length()-1))
        for A in small:
            if A==q or not (A in targets or q in targets):
                continue
            pairs+=1
            modulus=A
            while modulus<10**8:
                modulus*=A
            assert 3**27>3*modulus//2
            lengths=list(short)
            for h in possible_large(q,limit,modulus):
                if prime[h]:
                    lengths.append(h)
                    large+=1
            for h in lengths:
                exact+=1
                P=repunit(q,h)
                if P%4!=1:
                    continue
                value=P+1
                valuation=0
                while value%A==0:
                    value//=A
                    valuation+=1
                for a in (valuation,valuation+1):
                    if a<2 or a%2 or (a>valuation and A not in targets):
                        continue
                    required=h-1-int(q in targets)
                    divisor_sum=repunit(A,a+1)
                    # Check q**required | sigma(A**a) directly.
                    assert divisor_sum % (q**required), (A,q,h,a)
    print('pairs',pairs,'large lengths',large,'exact tests',exact,'survivors',0)
    assert pairs==3050
if __name__=='__main__':
    check()
