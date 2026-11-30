#!/usr/bin/env python3
"""Screening candidate "other sources of parity information" (docs/23). Needs cypari.

(S1) Heath-Brown's limiting distribution of 2-Selmer ranks,
        d_r = lam * 2^r / prod_{j<=r} (2^j - 1),   lam = prod_{j>=1} (1 + 2^-j)^-1 :
     all moments  sum_r d_r 2^(k r)  split equally between even and odd r,
     i.e.  sum_r (-1)^r d_r 2^(k r) = 0  for k = 0, 1, 2, ...   (moments cannot see parity).
(S2) Frey family E_n : y^2 = x(x-n)(x+2).  2-Selmer rank above torsion  s(n) = R + s
     from PARI's ellrank;  (-1)^s(n) = root number.
     (a) pairs (n, n+2) without prime factors <= z: s(n) by type (number of primes of n, n+2);
     (b) all squarefree pairs: mean of 2^s(n) in the two parity classes, by omega(n(n+2)).
(S3) Class number relation (trace formula in weight 2, level 1)
        sum_{x^2 <= 4n} H(4n - x^2) = 2 sigma(n) - sum_{d | n} min(d, n/d),
     so  K(n) = sum_x H(4n - x^2) - 2n  vanishes exactly at primes.

usage: python3 fifth_method_screen.py [X_rough] [z] [X_all]   (X_all = 0 skips part (S2b))
"""
import sys
from collections import Counter, defaultdict
from fractions import Fraction

from cypari import pari


def s1():
    lam = 1.0
    for j in range(1, 200):
        lam /= 1 + 2.0 ** -j
    d = []
    prod = 1.0
    for r in range(0, 60):
        if r:
            prod *= 2.0 ** r - 1
        d.append(lam * 2.0 ** r / prod)
    print(f"(S1) sum d_r = {sum(d):.12f}")
    for k in range(0, 4):
        ev = sum(d[r] * 2.0 ** (k * r) for r in range(0, 60, 2))
        od = sum(d[r] * 2.0 ** (k * r) for r in range(1, 60, 2))
        print(f"     k = {k}: even part = {ev:.9f}, odd part = {od:.9f}, difference = {ev - od:+.2e}")


def selmer(n):
    E = pari.ellinit([0, 2 - n, 0, -2 * n, 0])
    r, R, s, _ = pari.ellrank(E)
    return int(R) + int(s), int(pari.ellrootno(E))


def s2(X_rough, z, X_all):
    small = [p for p in range(3, z + 1) if pari.isprime(p)]
    by_type = defaultdict(Counter)
    parity_bad = 0
    for n in range(z + 1 + z % 2, X_rough, 2):   # odd n only
        if any(n % p == 0 or (n + 2) % p == 0 for p in small):
            continue
        t = (int(pari.bigomega(n)), int(pari.bigomega(n + 2)))
        s, w = selmer(n)
        parity_bad += (-1) ** s != w
        by_type[t][s] += 1
    print(f"(S2a) pairs n < {X_rough} with n(n+2) free of primes <= {z}; parity mismatches = {parity_bad}")
    print("      type (Omega(n),Omega(n+2))   count   s: count ...                 mean 2^s   mean 4^s")
    means = {}
    for t in sorted(by_type):
        c = by_type[t]
        tot = sum(c.values())
        m1 = sum(2 ** s * v for s, v in c.items()) / tot
        m2 = sum(4 ** s * v for s, v in c.items()) / tot
        means[t] = (m1, m2)
        print(f"      {t}   {tot:6d}   {dict(sorted(c.items()))!s:32s} {m1:8.3f} {m2:10.3f}")
    if all(t in means for t in [(1, 1), (1, 2), (2, 1), (2, 2)]):
        for i, name in ((0, "2^s"), (1, "4^s")):
            comb = means[(1, 1)][i] - means[(1, 2)][i] - means[(2, 1)][i] + means[(2, 2)][i]
            print(f"      parity-sensitive combination of mean {name}: m(1,1) - m(1,2) - m(2,1) + m(2,2) = {comb:+.3f}")

    if X_all <= 3:
        return
    acc = defaultdict(lambda: [0, 0.0, 0.0])
    for n in range(3, X_all, 2):
        if not (pari.issquarefree(n) and pari.issquarefree(n + 2)):
            continue
        k = int(pari.omega(n) + pari.omega(n + 2))
        s, _ = selmer(n)
        a = acc[(k, s & 1)]
        a[0] += 1
        a[1] += 2 ** s
        a[2] += 4 ** s
    print(f"(S2b) all squarefree pairs n < {X_all}: mean of 2^s and 4^s by omega(n)+omega(n+2) and parity of s")
    print("      omega   even s: count  mean 2^s  mean 4^s |  odd s: count  mean 2^s  mean 4^s")
    for k in sorted({k for k, _ in acc}):
        e, o = acc[(k, 0)], acc[(k, 1)]
        f = lambda a: (f"{a[0]:6d} {a[1] / a[0]:9.3f} {a[2] / a[0]:9.3f}" if a[0] else "     0         -         -")
        print(f"      {k:5d}   {f(e)}        |  {f(o)}")


def s3(N=3000):
    bad = 0
    zero_at = []
    for n in range(2, N + 1):
        tot = Fraction(0)
        x = 0
        while x * x <= 4 * n:
            h = pari.qfbhclassno(4 * n - x * x)
            h = Fraction(int(pari.numerator(h)), int(pari.denominator(h)))
            tot += h if x == 0 else 2 * h
            x += 1
        divs = [int(d) for d in pari.divisors(n)]
        rhs = 2 * sum(divs) - sum(min(d, n // d) for d in divs)
        bad += tot != rhs
        if tot - 2 * n == 0:
            zero_at.append(n)
    primes = [n for n in range(2, N + 1) if pari.isprime(n)]
    print(f"(S3) class number relation checked for 2 <= n <= {N}: mismatches = {bad}; "
          f"K(n) = 0 exactly at the primes: {zero_at == primes}")


def main():
    X_rough = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10 ** 6
    z = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    X_all = int(float(sys.argv[3])) if len(sys.argv) > 3 else 20000
    s1()
    s3()
    s2(X_rough, z, X_all)


if __name__ == "__main__":
    main()
