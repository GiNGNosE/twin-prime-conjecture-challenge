#!/usr/bin/env python3
"""Further tests of the prime-square bias for prime pairs (p, p+h) (docs/61, section 4).

Usage: python3 prime_pair_residue_bias_more.py      (about 12 minutes, about 3 GB of memory)

Same statistic and prediction as prime_pair_residue_bias.py:
    T = sum over pairs (p, p+h) <= x of chi(member) - main,
    predicted mean = -(1/2) sum over primes q with q^2 <= x and q^2 +- h prime of chi(q^2).

Part 1.  Quadratic characters, more shifts: h = 8, 10, 12, 14, 16, 18, 30.
         q^2 + h is divisible by 3 when h = 2 mod 3 (h = 8, 14): only the larger member is biased.
         q^2 - h is divisible by 3 when h = 1 mod 3 (h = 10, 16): only the smaller member is biased.
Part 2.  Control with cubic characters (primes m = 1 mod 3), h = 2, 4, 6: chi(q^2) is not constant,
         so the predicted mean is small (it is computed exactly, not set to 0).

Numerical observation and heuristic only.  Nothing here is proved.
"""
import math

import numpy as np

from prime_pair_residue_bias import is_prime, small_primes

X = 1 << 32
CUTS = (1 << 28, 1 << 30, 1 << 32)
HS1 = (8, 10, 12, 14, 16, 18, 30)
HS2 = (2, 4, 6)
NMOD = 1000


def pairs_up_to(x, ps, hs):
    seg = 1 << 23
    tot = (x + 2 * max(hs) + 2) // 2 + 1
    kmax = max(hs) // 2
    out = {h: [] for h in hs}
    prev = np.zeros(kmax, dtype=bool)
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
        g = np.concatenate([prev, f])          # g[j] <-> lo - 2*kmax + 2j
        L = len(g) - kmax
        for h in hs:
            k = h // 2
            idx = np.nonzero(g[:L] & g[k:L + k])[0]
            out[h].append((lo - 2 * kmax + 2 * idx).astype(np.uint32))
        prev = f[-kmax:].copy()
    res = {}
    for h in hs:
        a = np.concatenate(out[h]).astype(np.int64)
        res[h] = np.unique(a[(a > max(hs) + 3) & (a + h <= x)])
    return res


def run(h, a64, mods, tables, qs, label):
    ends = [int(np.searchsorted(a64, x - h, side="right")) for x in CUTS]
    a = a64.astype(np.uint32)
    lo_sq = sorted(q * q for q in qs if is_prime(q * q + h))
    hi_sq = sorted(q * q for q in qs if q * q > h and is_prime(q * q - h))
    T = np.zeros((2, len(CUTS), len(mods)), dtype=complex)
    P = np.zeros((2, len(CUTS), len(mods)), dtype=complex)
    for j, m in enumerate(mods):
        chi = tables[j]
        r = a % np.uint32(m)
        r2 = (r + np.uint32(h)) % np.uint32(m)
        c1, c2 = chi[r], chi[r2]
        bad = (r == 0) | (r2 == 0)
        for k, e in enumerate(ends):
            nn = e - int(bad[:e].sum())
            T[0, k, j] = c1[:e].sum() + chi[(-h) % m] * nn / (m - 2)
            T[1, k, j] = c2[:e].sum() + chi[h % m] * nn / (m - 2)
            P[0, k, j] = -0.5 * sum(chi[v % m] for v in lo_sq if v <= CUTS[k])
            P[1, k, j] = -0.5 * sum(chi[v % m] for v in hi_sq if v <= CUTS[k])
    print(f"\nh = {h}  ({label})")
    for k, x in enumerate(CUTS):
        print(f"  x = 2^{int(math.log2(x))}: {ends[k]} pairs")
        for side, name in ((0, "chi(p)   "), (1, f"chi(p+{h})".ljust(9))):
            t = T[side, k].real
            print(f"     {name}: mean Re T = {t.mean():7.1f} +- {t.std() / math.sqrt(len(mods)):5.1f}   predicted {P[side, k].real.mean():7.1f}")


def main():
    ps = small_primes(1 << 16)
    qs = [int(q) for q in ps if q > 3]
    pairs = pairs_up_to(X, ps, tuple(sorted(set(HS1 + HS2))))
    mods = [int(m) for m in ps if m > 100][:NMOD]
    quad = []
    for m in mods:
        chi = -np.ones(m)
        chi[(np.arange(1, m) ** 2) % m] = 1
        chi[0] = 0
        quad.append(chi)
    print(f"Part 1.  quadratic characters, {len(mods)} prime moduli from {mods[0]} to {mods[-1]}")
    for h in HS1:
        run(h, pairs[h], mods, quad, qs, "quadratic")
    cmods = [m for m in mods if m % 3 == 1]
    w = np.exp(2j * math.pi / 3)
    cub = []
    for m in cmods:
        e = (m - 1) // 3
        v = np.array([pow(int(t), e, m) for t in range(m)])
        g = int(v[v > 1].min())
        chi = np.where(v == 1, 1, np.where(v == g, w, w * w)).astype(complex)
        chi[0] = 0
        cub.append(chi)
    print(f"\nPart 2.  control: cubic characters, {len(cmods)} prime moduli = 1 mod 3")
    for h in HS2:
        run(h, pairs[h], cmods, cub, qs, "cubic")


if __name__ == "__main__":
    main()
