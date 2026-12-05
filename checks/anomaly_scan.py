#!/usr/bin/env python3
"""Anomaly scan: statistics of the Liouville function near primes and Chowla sums, compared with
"random signs" (docs/59).

Usage: python3 anomaly_scan.py      (about 2 min, about 6 GB of memory)

Part 1.  About 60 single statistics over primes p <= 2^24 (two- and three-point products
         lambda(p+i)lambda(p+j)..., midpoints and gaps of consecutive primes, lag correlations
         along consecutive primes, linear forms 2p+1, 3p+2), each as z = sum/sqrt(count),
         sorted by |z|; and a chi-square test for the 64 sign patterns of lambda(p+1..p+6).
Part 2.  Aggregated scan: Chowla sums C(h) = sum_{n<=Y} lambda(n)lambda(n+h) for all h < Y by FFT,
         mean of C(h) and of C(h)^2/Y over classes of h, at Y = 2^24 and 2^22.
Part 3.  Number of n <= Y with n(n+h) a perfect square, averaged over the same classes of h
         (these n contribute +1 to C(h)).

Observations only; nothing is proved.
"""
import math
import random

import numpy as np

X = 1 << 24
NMAX = 1 << 25


def sieve(n):
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for q in range(2, int(n ** 0.5) + 1):
        if is_p[q]:
            is_p[q * q::q] = False
    return is_p


def liouville(n, is_p):
    bo = np.zeros(n + 1, dtype=np.int8)
    rem = np.arange(n + 1, dtype=np.int64)
    for q in np.nonzero(is_p[:int(n ** 0.5) + 1])[0]:
        q = int(q)
        pk = q
        while pk <= n:
            bo[pk::pk] += 1
            rem[pk::pk] //= q
            pk *= q
    bo[rem > 1] += 1
    lam = (1 - 2 * (bo & 1)).astype(np.float64)
    lam[0] = 0
    return lam


def part1(is_p, lam):
    pr = np.nonzero(is_p[:X + 1])[0]
    pr = pr[pr > 5]
    n = len(pr)
    rows = []

    def add(name, v):
        v = np.asarray(v, dtype=np.float64)
        rows.append((abs(v.sum()) / math.sqrt(len(v)), name, v.sum() / math.sqrt(len(v)), int(v.sum()), len(v)))

    for i, j in [(-1, 1), (1, 2), (1, 3), (2, 4), (2, 6), (-2, 2), (1, 5), (2, 3), (-1, 2), (4, 6), (6, 12), (2, 8), (-6, 6), (1, 7), (3, 5)]:
        add(f"lam(p{i:+d})*lam(p{j:+d})", lam[pr + i] * lam[pr + j])
    for i, j, k in [(-1, 1, 2), (1, 2, 3), (2, 4, 6), (-2, 2, 4), (1, 3, 5)]:
        add(f"lam(p{i:+d})lam(p{j:+d})lam(p{k:+d})", lam[pr + i] * lam[pr + j] * lam[pr + k])
    g = np.diff(pr)
    mid = pr[:-1] + g // 2
    add("lam(midpoint of consecutive primes)", lam[mid])
    add("lam(gap)", lam[g])
    for name, sel in (("gap=2", g == 2), ("gap=4", g == 4), ("gap=6", g == 6), ("gap>=30", g >= 30)):
        add(f"lam(midpoint) | {name}", lam[mid[sel]])
        add(f"lam(p_n-1) | {name}", lam[pr[:-1][sel] - 1])
        add(f"lam(p_(n+1)+1) | {name}", lam[pr[1:][sel] + 1])
        add(f"lam(p_n-1)lam(p_(n+1)+1) | {name}", lam[pr[:-1][sel] - 1] * lam[pr[1:][sel] + 1])
    for sh in (2, 1, -1, 6):
        e = lam[pr + sh]
        for lag in (1, 2, 3, 5):
            add(f"lam(p_n{sh:+d})*lam(p_(n+{lag}){sh:+d})", e[:-lag] * e[lag:])
    pr2 = pr[pr <= (NMAX - 3) // 2]
    pr3 = pr[pr <= (NMAX - 3) // 3]
    add("lam(2p+1)", lam[2 * pr2 + 1])
    add("lam(2p-1)", lam[2 * pr2 - 1])
    add("lam(3p+2)", lam[3 * pr3 + 2])
    add("lam(3p-2)", lam[3 * pr3 - 2])
    pat = np.zeros(n, dtype=np.int64)
    for t, j in enumerate((1, 2, 3, 4, 5, 6)):
        pat |= ((lam[pr + j] < 0).astype(np.int64) << t)
    cnt = np.bincount(pat, minlength=64)
    chi = float(((cnt - n / 64) ** 2 / (n / 64)).sum())
    print(f"Part 1.  {n} primes.  Sign patterns of lam(p+1..p+6): chi^2 = {chi:.1f} with 63 degrees of freedom")
    rows.sort(reverse=True)
    print(f"  {'statistic':44s} {'z':>8s} {'sum':>9s} {'count':>9s}")
    for _, name, zz, s, m in rows[:14]:
        print(f"  {name:44s} {zz:8.2f} {s:9d} {m:9d}")
    rest = [abs(r[2]) for r in rows[5:]]
    print(f"  ... {len(rows)} statistics in all; apart from the first five, max |z| = {max(rest):.2f}, "
          f"mean z^2 = {np.mean(np.square(rest)):.2f}")


def part2(is_p, lam):
    for Y in (X, X // 4):
        F = np.zeros(2 * NMAX)
        F[1:Y + 1] = lam[1:Y + 1]
        G = np.zeros(2 * NMAX)
        G[:NMAX + 1] = lam
        C = np.rint(np.fft.irfft(np.conj(np.fft.rfft(F)) * np.fft.rfft(G), n=2 * NMAX)[:Y]).astype(np.int64)
        del F, G
        assert C[1] == int((lam[1:Y + 1] * lam[2:Y + 2]).sum())
        h = np.arange(1, Y)
        c = C[1:Y].astype(float)
        print(f"\nPart 2.  Y = {Y}: C(h) = sum_(n<=Y) lam(n)lam(n+h), classes of 1 <= h < Y")
        print("  class                      number    mean C   (s.e.)   mean C^2/Y   (deviation from 1 in s.e.)")
        for name, sel in (("all", h > 0), ("(h,6)=1", (h % 2 != 0) & (h % 3 != 0)), ("2|h, 3 nmid h", (h % 2 == 0) & (h % 3 != 0)),
                          ("3|h, 2 nmid h", (h % 3 == 0) & (h % 2 != 0)), ("6|h", h % 6 == 0), ("30|h", h % 30 == 0),
                          ("210|h", h % 210 == 0), ("2310|h", h % 2310 == 0), ("30030|h", h % 30030 == 0),
                          ("8|h", h % 8 == 0), ("9|h", h % 9 == 0), ("h prime", is_p[h])):
            k = int(sel.sum())
            m2 = float((c[sel] ** 2).mean()) / Y
            print(f"  {name:22s} {k:10d} {c[sel].mean():9.2f} ({math.sqrt(Y / k):6.2f}) {m2:10.5f}   ({(m2 - 1) / math.sqrt(2 / k):+.1f})")


def divisors(n):
    ds, m, p = [1], n, 2
    while p * p <= m:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            ds = [d * p ** k for d in ds for k in range(e + 1)]
        p += 1
    if m > 1:
        ds = [d * m ** k for d in ds for k in range(2)]
    return ds


def squarefree(n):
    p = 2
    while p * p <= n:
        if n % (p * p) == 0:
            return False
        p += 1
    return True


def square_count(h, Y):
    """Number of n in [1, Y] with n(n+h) a perfect square: n = s u^2, n+h = s v^2, s squarefree."""
    cnt = 0
    for s in divisors(h):
        if not squarefree(s):
            continue
        t = h // s
        for d in divisors(t):
            e = t // d
            if d < e and (e - d) % 2 == 0 and s * ((e - d) // 2) ** 2 <= Y and e > d:
                cnt += (e - d) // 2 >= 1
    return cnt


def part3():
    rng = random.Random(1)
    Y = X
    print(f"\nPart 3.  Mean number of n <= {Y} with n(n+h) a perfect square (4000 random h per class)")
    for name, Q, cop in (("(h,6)=1", 1, 6), ("2|h, 3 nmid h", 2, 3), ("3|h, 2 nmid h", 3, 2), ("6|h", 6, 0), ("30|h", 30, 0),
                         ("210|h", 210, 0), ("2310|h", 2310, 0)):
        tot = m = 0
        while m < 4000:
            h = Q * rng.randrange(1, Y // Q)
            if (cop == 2 and h % 2 == 0) or (cop == 3 and h % 3 == 0) or (cop == 6 and (h % 2 == 0 or h % 3 == 0)):
                continue
            tot += square_count(h, Y)
            m += 1
        print(f"  {name:18s} {tot / m:8.2f}")


def main():
    is_p = sieve(NMAX)
    lam = liouville(NMAX, is_p)
    part1(is_p, lam)
    part2(is_p, lam)
    part3()


if __name__ == "__main__":
    main()
