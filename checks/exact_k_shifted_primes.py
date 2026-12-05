#!/usr/bin/env python3
"""Shifted primes p+2 with a prescribed number of prime factors (docs/40).

Usage: python3 exact_k_shifted_primes.py [XB] [XA]
       (defaults 10000000 and 100000000; about 5 s, under 1 GB)

Part B (range (XB, 2*XB]): for each k, compares
    P_k = sum_{XB < p <= 2XB, omega(p+2) = k} log p
with the model
    M_k = sum_{XB+2 < u <= 2XB+2, u odd, omega(u) = k} S(u),
    S(u) = 2*C2 * prod_{q | u, q > 2} (q-1)/(q-2),   C2 = twin prime constant,
and the same for the sums weighted by z^omega (z = -1, e(1/3), i, 1/2), and
the shares of the residues of omega(p+2) and Omega(p+2) modulo 2, 3, 4 (docs/41).

Part A (range (XA, 2*XA]): toy version of the marked structure
    p + 2 = a * s * l,  a = p1*p2 with p1 in {5,7,11}, p2 in {13,...,29},
    s odd squarefree with omega(s) = j, coprime to a, s <= 300,  l prime > 300,
comparing  sum log p  over such primes p  with  sum S(a*s*l)  over the
admissible (a, s, l).

These are checks of the main term (the function S and the bookkeeping), at a
height where the mark windows of the theorem do not exist.  They are not
evidence for the Type II estimate the theorem rests on.
"""
import sys
from itertools import combinations

import numpy as np

C2 = 0.6601618158468696


def prime_table(n):
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for q in range(2, int(n ** 0.5) + 1):
        if is_p[q]:
            is_p[q * q::q] = False
    return is_p


def omega_and_s(n):
    """omega(u), Omega(u) and S(u)/(2*C2) for all u <= n (S only meaningful for odd u)."""
    om = np.zeros(n + 1, dtype=np.int8)
    bo = np.zeros(n + 1, dtype=np.int8)
    sg = np.ones(n + 1, dtype=np.float64)
    rem = np.arange(n + 1, dtype=np.int64)
    small = prime_table(int(n ** 0.5) + 1)
    for q in np.nonzero(small)[0]:
        q = int(q)
        om[q::q] += 1
        if q > 2:
            sg[q::q] *= (q - 1.0) / (q - 2.0)
        pk = q
        while pk <= n:
            rem[pk::pk] //= q
            bo[pk::pk] += 1
            pk *= q
    big = rem > 1
    om[big] += 1
    bo[big] += 1
    r = rem[big].astype(np.float64)
    sg[big] *= (r - 1.0) / (r - 2.0)
    return om, bo, sg


def lambda2(z, pmax=10 ** 6):
    """lambda_2(z) = 2*C2 / Gamma(1+z) * 2^(-z) * prod_{p>2} (1 + z/(p-2)) (1 - 1/p)^z  (docs/43)."""
    import math
    is_p = prime_table(pmax)
    ps = np.nonzero(is_p)[0][1:].astype(np.float64)
    return 2 * C2 / math.gamma(1 + z) * 2.0 ** (-z) * float(
        np.exp(np.sum(np.log1p(z / (ps - 2)) + z * np.log1p(-1 / ps))))


def lambda2_Omega(z, pmax=10 ** 6):
    """The same constant for Omega (docs/45), valid for z < 3:
    2*C2 / Gamma(1+z) * 2^(-z) * prod_{p>2} (p(p-2)+z) / ((p-2)(p-z)) * (1 - 1/p)^z."""
    import math
    is_p = prime_table(pmax)
    ps = np.nonzero(is_p)[0][1:].astype(np.float64)
    return 2 * C2 / math.gamma(1 + z) * 2.0 ** (-z) * float(
        np.exp(np.sum(np.log((ps * (ps - 2) + z) / ((ps - 2) * (ps - z))) + z * np.log1p(-1 / ps))))


def part_b(x):
    n = 2 * x + 2
    om, bo, sg = omega_and_s(n)
    is_p = prime_table(n)
    # check omega on a short range by trial division
    for u in range(2, 3000):
        m, k, d = u, 0, 2
        while d * d <= m:
            if m % d == 0:
                k += 1
                while m % d == 0:
                    m //= d
            d += 1
        if m > 1:
            k += 1
        assert om[u] == k, u
    p = np.nonzero(is_p[x + 1:2 * x + 1])[0] + x + 1
    lp = np.log(p.astype(np.float64))
    kp = om[p + 2]
    u = np.arange(x + 3, n + 1, dtype=np.int64)
    u = u[u % 2 == 1]
    ku = om[u]
    su = 2 * C2 * sg[u]
    print(f"Part B: x = {x};  sum log p = {lp.sum():.1f},  sum S(u) = {su.sum():.1f}")
    # closed form of docs/43 (Selberg-Delange leading term), evaluated at 1.5*x
    import math
    ll = math.log(math.log(1.5 * x))
    print(f"{'k':>3} {'P_k':>12} {'M_k':>12} {'P_k/M_k':>8} {'leading term':>13} {'M_k/leading':>11}")
    for k in range(1, 9):
        a = float(lp[kp == k].sum())
        b = float(su[ku == k].sum())
        if b > 0:
            lead = x / math.log(1.5 * x) * ll ** (k - 1) / math.factorial(k - 1) * lambda2((k - 1) / ll)
            print(f"{k:>3} {a:>12.1f} {b:>12.1f} {a / b:>8.4f} {lead:>13.1f} {b / lead:>11.4f}")
    # the same comparison for Omega (docs/45)
    kpO, kuO = bo[p + 2], bo[u]
    print(f"{'k':>3} {'P_k (Omega)':>12} {'M_k (Omega)':>12} {'P_k/M_k':>8} {'leading term':>13} {'M_k/leading':>11}")
    for k in range(1, 12):
        a = float(lp[kpO == k].sum())
        b = float(su[kuO == k].sum())
        if b > 0:
            zz = (k - 1) / ll
            if zz < 2.9:
                lead = x / math.log(1.5 * x) * ll ** (k - 1) / math.factorial(k - 1) * lambda2_Omega(zz)
                print(f"{k:>3} {a:>12.1f} {b:>12.1f} {a / b:>8.4f} {lead:>13.1f} {b / lead:>11.4f}")
            else:
                print(f"{k:>3} {a:>12.1f} {b:>12.1f} {a / b:>8.4f} {'-':>13} {'-':>11}")
    for name, z in [("-1", -1.0), ("e(1/3)", np.exp(2j * np.pi / 3)),
                    ("i", 1j), ("1/2", 0.5)]:
        a = (lp * z ** kp.astype(np.float64)).sum()
        b = (su * z ** ku.astype(np.float64)).sum()
        print(f"  z = {name:>6}: primes {a.real / x:+.5f}{a.imag / x:+.5f}i   "
              f"model {b.real / x:+.5f}{b.imag / x:+.5f}i   (divided by x)")
    # positive z (docs/45, corollary on the mean of z^omega and z^Omega): ratio of the two sides
    for z in (0.25, 0.5, 2.0, 3.0, 5.0):
        a = float((lp * z ** kp.astype(np.float64)).sum())
        b = float((su * z ** ku.astype(np.float64)).sum())
        line = f"  z = {z:>4}: omega: primes/model = {a / b:.4f}  (model/(x log^(z-1)(1.5x)) = {b / (x * math.log(1.5 * x) ** (z - 1)):.4f})"
        if z < 3:
            aO = float((lp * z ** kpO.astype(np.float64)).sum())
            bO = float((su * z ** kuO.astype(np.float64)).sum())
            line += f";  Omega: primes/model = {aO / bO:.4f}"
        print(line)
    # residues of omega(p+2) and Omega(p+2) modulo m (docs/41)
    tot, totm = float(lp.sum()), float(su.sum())
    for label, arr in (("omega", om), ("Omega", bo)):
        for m in (2, 3, 4):
            a = [float(lp[arr[p + 2] % m == r].sum()) / tot for r in range(m)]
            b = [float(su[arr[u] % m == r].sum()) / totm for r in range(m)]
            print(f"  {label} mod {m}: primes " + " ".join(f"{v:.4f}" for v in a)
                  + "   model " + " ".join(f"{v:.4f}" for v in b))
    # total variation distance between the laws of (omega, Omega)(p+2) and of the model (docs/43, Theorem D)
    kb, ub = bo[p + 2].astype(np.int64), bo[u].astype(np.int64)
    ha = np.bincount(kp.astype(np.int64) * 64 + kb, weights=lp, minlength=4096) / tot
    hb = np.bincount(ku.astype(np.int64) * 64 + ub, weights=su, minlength=4096) / totm
    noise = 0.5 * float(np.sqrt(2 * hb * (1 - hb) / (np.pi * len(p))).sum())
    print(f"  total variation distance, joint law of (omega, Omega): {0.5 * float(np.abs(ha - hb).sum()):.5f}"
          f"   (sampling noise alone would give about {noise:.5f}; {int((hb > 0).sum())} cells, {len(p)} primes)")
    ha1 = np.bincount(kp.astype(np.int64), weights=lp, minlength=64) / tot
    hb1 = np.bincount(ku.astype(np.int64), weights=su, minlength=64) / totm
    noise1 = 0.5 * float(np.sqrt(2 * hb1 * (1 - hb1) / (np.pi * len(p))).sum())
    print(f"  total variation distance, law of omega: {0.5 * float(np.abs(ha1 - hb1).sum()):.5f}"
          f"   (sampling noise about {noise1:.5f})")


def part_a(x):
    n = 2 * x + 2
    is_p = prime_table(n)
    lim = n // 65 + 1
    primes = np.nonzero(is_p[:lim + 1])[0].astype(np.int64)
    marks1, marks2 = [5, 7, 11], [13, 17, 19, 23, 29]
    others = [q for q in range(3, 300) if is_p[q] and q not in marks1 + marks2]

    def sfac(q):
        return (q - 1.0) / (q - 2.0)

    print(f"Part A: x = {x};  p + 2 = a*s*l")
    print(f"{'j':>3} {'#p':>9} {'sum log p':>12} {'model':>12} {'ratio':>7}")
    for j in range(0, 3):
        svals = []
        for c in combinations(others, j):
            s = int(np.prod(c)) if c else 1
            if s <= 300:
                svals.append((s, c))
        cnt, lhs, rhs = 0, 0.0, 0.0
        for p1 in marks1:
            for p2 in marks2:
                a = p1 * p2
                for s, c in svals:
                    t = a * s
                    lo, hi = (x + 2) // t, (2 * x + 2) // t
                    i0 = np.searchsorted(primes, max(lo, 300), side="right")
                    i1 = np.searchsorted(primes, hi, side="right")
                    ell = primes[i0:i1]
                    ell = ell[(ell * t > x + 2) & (ell * t <= 2 * x + 2)]
                    if ell.size == 0:
                        continue
                    f = 2 * C2 * sfac(p1) * sfac(p2)
                    for q in c:
                        f *= sfac(q)
                    rhs += f * float(((ell - 1.0) / (ell - 2.0)).sum())
                    hit = is_p[ell * t - 2]
                    cnt += int(hit.sum())
                    lhs += float(np.log((ell[hit] * t - 2).astype(np.float64)).sum())
        print(f"{j:>3} {cnt:>9} {lhs:>12.1f} {rhs:>12.1f} {lhs / rhs:>7.4f}")


def main():
    xb = int(sys.argv[1]) if len(sys.argv) > 1 else 10_000_000
    xa = int(sys.argv[2]) if len(sys.argv) > 2 else 100_000_000
    part_b(xb)
    part_a(xa)


if __name__ == "__main__":
    main()
