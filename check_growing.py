"""Check the support-record injection on bounded primitive triples."""
from itertools import combinations
from math import gcd, log

def factors(n):
    out = {}
    d = 2
    while d*d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = 1
    return out

def check_records():
    limit = 512
    tables = [{}] + [factors(n) for n in range(1, limit + 1)]
    base = {2, 3, 5, 7}
    counts = [0, 0, 0]
    records = {}
    for c in range(2, limit+1):
        for a in range(1, c//2 + 1):
            b = c-a
            if gcd(a,b) != 1:
                continue
            trip = [a,b,c]
            extra = set().union(*(tables[n] for n in trip)) - base
            if not 1 <= len(extra) <= 2:
                continue
            counts[len(extra)-1] += 1
            for p in extra:
                i, = [j for j,n in enumerate(trip) if n % p == 0]
                u,v = [n for j,n in enumerate(trip) if j != i]
                missing = u+v if i == 2 else v-u
                assert missing == trip[i]
                known = base.union(extra-{p})
                assert set(tables[missing])-known == {p}
                key = (i, tuple(sorted(known)), u,v)
                assert records.setdefault(key, p) == p
                if len(extra)==2 and extra.issubset(tables[missing]):
                    counts[2] += 1
                    assert set(tables[missing])-base == extra
    assert min(counts)>0
    print("One extra prime, two extra primes, same-term markings", counts)
    print("Distinct reconstruction records",len(records))

def check_progressions():
    primes = [n for n in range(11, 150) if factors(n) == {n:1}]
    progressions = [(p,q,r) for p,q,r in combinations(primes,3) if p+r==2*q]
    assert progressions
    for p,q,r in progressions:
        assert gcd(p,r)==1 and set(factors(p*r*2*q)) == {2,p,q,r}
        assert p*r*2*q > 2*q
    print("Three-term progressions forcing new triples",len(progressions))

def check_near_misses():
    # Base equality 1 + 2 = 3 modulo 12. The lifting primes are 5, 7, 11.
    exponents = []
    for w in range(1,1201):
        u,v = [round(w*log(11)/log(p)) for p in (5,7)]
        if any(abs(w*log(11)/log(p)-t) > 1/w**0.5 for t,p in ((u,5),(v,7))):
            continue
        a,b,c = 5**(4*u),2*7**(4*v),3*11**(4*w)
        assert (a % 12,b % 12,c % 12)==(1,2,3)
        assert all(gcd(m,n)==1 for m,n in combinations((a,b,c),2))
        assert a+b != c
        exponents.append((u,v,w))
    assert len(exponents)>2
    print("Congruent unequal triples from simultaneous approximations", len(exponents))

if __name__ == "__main__":
    check_records()
    check_progressions()
    check_near_misses()
    print("PASS")
