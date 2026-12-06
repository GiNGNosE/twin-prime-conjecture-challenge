#!/usr/bin/env python3
"""Quadratic-residue bias of the members of prime pairs (p, p+h), h = 2, 4, 6 (docs/61).

Usage: python3 prime_pair_residue_bias.py      (about 3.5 minutes, about 2 GB of memory)

Heuristic.  If sum_{n <= x} Lambda(n) Lambda(n+h) chi(n+j) (j = 0 or h, chi a real character
mod a prime m) has no bias beyond its main term, then passing from the Lambda-weighted sum to
the count of prime pairs removes the terms in which one member is the square of a prime q.
Such a member is a quadratic residue for every m, so
    sum over pairs (p, p+h) <= x of chi(p)    ~  main - (1/2) #{q : q^2 <= x, q^2 + h prime},
    sum over pairs (p, p+h) <= x of chi(p+h)  ~  main - (1/2) #{q : q^2 <= x, q^2 - h prime}.
q^2 + 2 is divisible by 3 and q^2 - 4 = (q-2)(q+2), so for twin primes only the larger member
is biased and for cousin primes only the smaller one.
main = -chi(-h) #pairs/(m-2) for chi(p), -chi(h) #pairs/(m-2) for chi(p+h) (pairs equidistributed
over the m-2 admissible classes).

The script lists all pairs up to 2^32, and averages T = (sum of chi) - main over 1000 prime
moduli m (101 <= m <= 8167) at x = 2^28, 2^30, 2^32.  The +- is (sd over m)/sqrt(1000).

Numerical observation and heuristic only.  Nothing here is proved.
"""
import math

import numpy as np

E = 32
X = 1 << E
CUTS = (1 << 28, 1 << 30, 1 << 32)
NMOD = 1000


def small_primes(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for q in range(2, int(n ** 0.5) + 1):
        if s[q]:
            s[q * q::q] = False
    return np.nonzero(s)[0]


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pairs_up_to(x, ps):
    seg = 1 << 23                      # index i <-> odd number 2i+1
    tot = (x + 8) // 2 + 1
    out = {2: [], 4: [], 6: []}
    prev = np.zeros(3, dtype=bool)
    for s in range(0, tot, seg):
        n = min(seg, tot - s)
        f = np.ones(n, dtype=bool)
        lo = 2 * s + 1
        for p in ps[1:]:
            p = int(p)
            st = max(p * p, ((lo + p - 1) // p) * p)
            if st % 2 == 0:
                st += p
            i = (st - lo) // 2
            if i < n:
                f[i::p] = False
        if s == 0:
            f[0] = False
        g = np.concatenate([prev, f])
        for h in (2, 4, 6):
            k = h // 2
            idx = np.nonzero(g[:len(g) - 3] & g[k:len(g) - 3 + k])[0]
            out[h].append(lo - 6 + 2 * idx)
        prev = f[-3:].copy()
    res = {}
    for h in (2, 4, 6):
        a = np.concatenate(out[h])
        res[h] = np.unique(a[(a > 3) & (a + h <= x)])
    return res


def main():
    ps = small_primes(1 << 16)
    pairs = pairs_up_to(X, ps)
    qs = [int(q) for q in ps if q > 3]
    mods = [int(m) for m in ps if m > 100][:NMOD]
    print(f"{NMOD} prime moduli from {mods[0]} to {mods[-1]}")
    for h in (2, 4, 6):
        a64 = pairs[h]
        ends = [int(np.searchsorted(a64, x - h, side="right")) for x in CUTS]
        a = a64.astype(np.uint32)
        lo_sq = sorted(q * q for q in qs if is_prime(q * q + h))
        hi_sq = sorted(q * q for q in qs if is_prime(q * q - h))
        T = np.zeros((2, len(CUTS), NMOD))
        for j, m in enumerate(mods):
            chi = -np.ones(m)
            chi[(np.arange(1, m) ** 2) % m] = 1
            chi[0] = 0
            r = a % np.uint32(m)
            r2 = (r + np.uint32(h)) % np.uint32(m)
            c1, c2 = chi[r], chi[r2]
            bad = (r == 0) | (r2 == 0)
            for k, e in enumerate(ends):
                nn = e - int(bad[:e].sum())
                T[0, k, j] = c1[:e].sum() + chi[(-h) % m] * nn / (m - 2)
                T[1, k, j] = c2[:e].sum() + chi[h % m] * nn / (m - 2)
        print(f"\nh = {h}")
        for k, x in enumerate(CUTS):
            n1 = sum(1 for v in lo_sq if v <= x)
            n2 = sum(1 for v in hi_sq if v <= x)
            se = lambda v: v.std() / math.sqrt(NMOD)
            print(f"  x = 2^{int(math.log2(x))}: {ends[k]} pairs (sqrt = {math.sqrt(ends[k]):.0f})")
            print(f"     chi(p)  : mean T = {T[0, k].mean():7.1f} +- {se(T[0, k]):5.1f}   predicted {-n1 / 2:7.1f}")
            print(f"     chi(p+{h}): mean T = {T[1, k].mean():7.1f} +- {se(T[1, k]):5.1f}   predicted {-n2 / 2:7.1f}")


if __name__ == "__main__":
    main()
