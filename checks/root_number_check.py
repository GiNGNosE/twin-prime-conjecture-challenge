"""Round 5, K5: root number of the Frey/Legendre curve E_n : y^2 = x (x - n)(x + 2), n odd.
Claim to test:  w(E_n) = - w_2(n) * prod_{p | n} ( -(2/p) ) * prod_{p | n+2} ( -(-2/p) ),
so for n(n+2) squarefree  lambda(n) lambda(n+2) = w(E_n) * (sign depending only on n mod 2^k).
Also: the newform f_n vanishes at i/sqrt(N_n) exactly when w(E_n) = -1.
"""
import math, collections, sys
from cypari import pari


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def leg(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12001
rows = []
for n in range(3, NMAX, 2):
    E = pari(f"ellinit([0,{2 - n},0,{-2 * n},0])")
    w = int(pari.ellrootno(E))
    fn = factor(n); fm = factor(n + 2)
    g1 = 1
    for p in fn:
        g1 *= -leg(2, p)
    g2 = 1
    for p in fm:
        g2 *= -leg(-2, p)
    sqf = all(e == 1 for e in fn.values()) and all(e == 1 for e in fm.values())
    lam = (-1) ** (sum(fn.values()) + sum(fm.values()))
    rows.append((n, w, g1 * g2, sqf, lam))

# (1) w * g1(n) g2(n+2) as a function of n mod 2^k (all odd n)
for k in range(1, 9):
    M = 2 ** k
    d = collections.defaultdict(set)
    for n, w, g, sqf, lam in rows:
        d[n % M].add(w * g)
    if all(len(v) == 1 for v in d.values()):
        print(f"(1) all odd n < {NMAX}: w(E_n) * g1(n) g2(n+2) depends only on n mod {M}:")
        print("    ", {r: next(iter(v)) for r, v in sorted(d.items())})
        break
else:
    print("(1) no modulus up to 256 works")

# (2) squarefree n(n+2): w * lambda(n) lambda(n+2) as a function of n mod 2^k
for k in range(1, 9):
    M = 2 ** k
    d = collections.defaultdict(set)
    for n, w, g, sqf, lam in rows:
        if sqf:
            d[n % M].add(w * lam)
    if all(len(v) == 1 for v in d.values()):
        cnt = sum(1 for r in rows if r[3])
        print(f"(2) n(n+2) squarefree ({cnt} cases): w(E_n) * lambda(n) lambda(n+2) depends only on n mod {M}:")
        print("    ", {r: next(iter(v)) for r, v in sorted(d.items())})
        break
else:
    print("(2) no modulus up to 256 works")

# (3) share of w = +1 / -1
c = collections.Counter(w for _, w, _, _, _ in rows)
print("(3) root numbers:", dict(c))

# (4) vanishing of the newform at the Fricke fixed point: F_n = sum_k a_k exp(-2 pi k / sqrt N)
print("(4) n, conductor N, w, F_n = sum a_k exp(-2 pi k/sqrt N), |F_n| / F-scale")
for n in (3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 29, 41, 59, 71, 101):
    E = pari(f"ellinit([0,{2 - n},0,{-2 * n},0])")
    N = int(pari.ellglobalred(E)[0])
    w = int(pari.ellrootno(E))
    K = int(12 * math.sqrt(N)) + 50
    an = pari.ellan(E, K)
    s = 0.0; sabs = 0.0
    for k in range(1, K + 1):
        t = float(an[k - 1]) * math.exp(-2 * math.pi * k / math.sqrt(N))
        s += t; sabs += abs(t)
    tw = "twin" if (len(factor(n)) == 1 and sum(factor(n).values()) == 1 and sum(factor(n + 2).values()) == 1) else ""
    print(f"    n={n:4d} N={N:8d} w={w:+d}  F={s:+.6e}  |F|/sum|terms|={abs(s) / sabs:.2e} {tw}")
