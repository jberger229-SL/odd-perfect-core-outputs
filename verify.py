"""Verify the case table, local counts, and independent numerical outputs."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path

CAP = {10:393216, 11:2200, 12:2304, 13:48, 14:12}
M = {10:5, 11:4, 12:4, 13:2, 14:1}
ARITH = {10:(50980448,14405563,589760955,822370538,53,0),
         11:(3177196,641458,47843845,69850974,7,0),
         12:(11622105,2120458,203727007,308965526,51,0),
         13:(4404918,505171,87361271,137546752,41,0),
         14:(7701385,697546,171331780,278307354,63,0)}

def check(condition, message):
    if not condition:
        raise ValueError(message)

def primes_to(n):
    live=bytearray([1])*(n+1)
    live[:2]=b'\x00\x00'
    for p in range(2,isqrt(n)+1):
        if live[p]:
            live[p*p::p]=bytes((n-p*p)//p+1)
    return [p for p in range(3,n+1,2) if live[p]]

def count_cases():
    before=[]
    after=[]
    remaining=[]
    for k in range(10,15):
        for c in range(1,16-k):
            for O in range(16-k-c):
                for s in range(4):
                    W=k+c-1+O+2*s
                    if W%2 or W>14:
                        continue
                    row=(k,c,O,s)
                    before.append(row)
                    if O<c-2 or (s==0 and O<c-1):
                        continue
                    after.append(row)
                    if c==1 and M[k]>O:
                        continue
                    if M[k]>c+O+1:
                        continue
                    remaining.append(row)
    check(remaining==[(10,2,3,0),(10,3,2,0),(11,2,2,0),(12,2,1,0)],'uncovered parameter rows')
    print(f'Counting: {len(before)} raw rows, {len(after)} after square tests, four after source counting.')
    print('Remaining:',remaining)

def audit_log(k, folder):
    cap=CAP[k]
    ps=primes_to(cap)
    def rows(paths):
        return sorted(tuple(map(int,line.split())) for file in paths for line in (folder/file).read_text().splitlines())
    primary=rows(['prefix.log','source_full.log'] if k==10 else [f'source{k}.log'])
    replay=rows(['audit_prefix.log','audit_sources.log'] if k==10 else [f'audit_source{k}.log'])
    check(primary==replay, f'source replay k={k}')
    check([x[0] for x in primary]==ps, f'prime list k={k}')
    for p,cut,n,discard,unit,marked,exact,open_count in primary:
        check(cut==1+4**k//(5*(p.bit_length()-1)) and not open_count, f'source p={p}, k={k}')
    check(tuple(sum(x[i] for x in primary) for i in range(2,8))==ARITH[k],f'totals k={k}')
    if k==10:
        normalized=''.join(' '.join(map(str,r))+'\n' for r in primary)
        check(sha256(normalized.encode()).hexdigest()=='5dcc497cd55aa38074c7297b6dde1ce86502e8143cca5de5cfe10099dd526a5d','archived source fingerprint')
    suffix='s' if k==10 else str(k)
    path=f'target{suffix}.log'
    target=(folder/path).read_text()
    check(target==(folder/('audit_'+path)).read_text(),f'target replay k={k}')
    T={}
    allowed=set(ps)
    for u in ps:
        if u*u>=cap:
            break
        for d in ps:
            r=(u**d-1)//(u-1)
            if r>cap:
                break
            if r in allowed:
                check(r not in T,'multiplicity-one collision')
                T[r]=(u,d)
    lines=target.splitlines()
    check(sorted((u,d,r) for r,(u,d) in T.items())==sorted(tuple(map(int,l.split()[1:])) for l in lines[:-1]),'target list')
    triple={10:458858,11:3204,12:3742,13:56,14:6}[k]
    check(lines[-1]==f'summary {len(T)} {triple} 0 0',f'target higher powers k={k}')
    if k in (10,11,12):
        witnesses = {
            13: 7, 1093: 547, 2801: 3, 3541: 7, 5113: 2557,
            17293: 8647, 28057: 14029, 30941: 191, 88741: 44371,
            147073: 151, 292561: 19,
        }
        in_range = {P: r for P, r in witnesses.items() if P <= cap}
        check(set(in_range) == {P for P in T if P % 4 == 1}, 'small Euler primes')
        for P, r in in_range.items():
            n = (P + 1) // 2
            e = 0
            while n % r == 0:
                n //= r
                e += 1
            check(r in allowed and r not in T and e % 2 == 1, f'odd output P={P}')
    print(f'k={k}, C={cap}: all {len(ps)} source records match; {len(T)} distinct targets; zero open.')

def main(folder):
    count_cases()
    check((folder/'root_boundaries.log').read_text().strip() ==
          '90 integer-root boundary checks passed', 'integer-root boundary tests')
    print('Integer-root boundary tests: 90 passed (log check).')
    check(prod(Fraction(p**(a+1)-1,p**a*(p-1)) for p,a in [(3,4),(11,2),(7,2),(19,2)])==Fraction(127,63)>2,'square obstruction')
    for k in CAP:
        audit_log(k,folder)
    final={'square':'summary 33334 62229903 0','square_replay':'summary 33334 62229903 0',
           'pairs':'summary 340926 1142463913 27668 2414150 0',
           'pair_replay':'summary 340926 1142463913 8878 2395360 0',
           'pairs11':'summary 3050 44350323 11 21361 0',
           'pairs11_replay':'pairs 3050 large lengths 0 exact tests 24400 survivors 0'}
    for name,expected in final.items():
        check((folder/(name+'.log')).read_text().strip()==expected,name)
    for mode in ('primary', 'replay'):
        result = (folder/f'filter_{mode}.log').read_text().strip()
        check(result == '340424 field decisions; 240 exact target residues; all matched',
              f'large-target filter arithmetic ({mode})')
    expected_lte = [
        "10 {'pairs': 340926, 'exact lengths': 173259} maximum w 5 maximum h tested 7 survivors []",
        "11 {'pairs': 3050, 'exact lengths': 1594} maximum w 4 maximum h tested 7 survivors []",
    ]
    check((folder/'independent_lemma7.log').read_text().splitlines() == expected_lte,
          'LTE check coverage or survivors')
    print('Square and valuation tests: expected coverage, zero survivors.')
if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('logs',nargs='?',type=Path,default=Path(__file__).resolve().parent/'logs')
    main(parser.parse_args().logs)
