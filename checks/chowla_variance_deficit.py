#!/usr/bin/env python3
"""Where the variance deficit of C(h) = sum_{n <= Y} lambda(n) lambda(n+h) sits (docs/60).

Usage: python3 chowla_variance_deficit.py      (about 15 s, about 1 GB of memory)

Part 1.  Ratio mean(C(h)^2)/Y over h = 0 mod Q, separately for h < Y, Y <= h < 8Y, h >= 8Y.
Part 2.  The same for windows (a, a+Y] moved away from 0, shifts h < Y.
Part 3.  Controls for the symmetric sums C'(h) = sum_{n, n+h <= Y} f(n) f(n+h):
         random signs and random completely multiplicative functions.
Part 4.  Y = 2^10: number of pairs (n, n') with n(n+h) n'(n'+h) = D * square, by D, and the
         partial sums of lambda(D) * (pairs); the full sum over D equals C(h)^2.

Numerical observations only.  Nothing here is proved.
"""
import math
import warnings

import numpy as np

warnings.filterwarnings("ignore")
NMAX = 1 << 23
QS = (1, 6, 30, 210)


def liouville(n):
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for q in range(2, int(n ** 0.5) + 1):
        if is_p[q]:
            is_p[q * q::q] = False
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


def corr(f, a, Y, H):
    """C_a(h) = sum_{a < n <= a+Y} f(n) f(n+h) for 0 <= h < H."""
    L = 1
    while L < Y + H + 1:
        L *= 2
    F = np.zeros(L)
    F[:Y] = f[a + 1:a + Y + 1]
    G = np.zeros(L)
    G[:Y + H] = f[a + 1:a + Y + H + 1]
    return np.rint(np.fft.irfft(np.conj(np.fft.rfft(F)) * np.fft.rfft(G), n=L)[:H])


def cell(c, Y):
    k = len(c)
    if k < 20:
        return "        -        "
    r = float((c * c).mean()) / Y
    return f"{r:.4f} [{(r - 1) / math.sqrt(2 / k):+5.1f}]"


def symmetric(f, Y):
    F = np.zeros(2 * Y)
    F[:Y] = f[1:Y + 1]
    C = np.rint(np.fft.irfft(np.abs(np.fft.rfft(F)) ** 2, n=2 * Y)[:Y])
    return [float((C[Q::Q] ** 2).sum() / (Y - np.arange(Q, Y, Q)).sum()) for Q in QS]


def main():
    lam = liouville(NMAX)
    rng = np.random.default_rng(1)

    print("Part 1.  mean(C(h)^2)/Y over h = 0 mod Q   [deviation from 1 in units of sqrt(2/#h)]")
    for e in (14, 16, 18):
        Y = 1 << e
        C = corr(lam, 0, Y, NMAX - Y)
        print(f"  Y = 2^{e}:      h < Y           Y <= h < 8Y         h >= 8Y")
        for Q in QS:
            cols = [cell(C[((lo + Q - 1) // Q) * Q:hi:Q], Y) for lo, hi in ((1, Y), (Y, 8 * Y), (8 * Y, NMAX - Y))]
            print(f"    Q = {Q:3d}:  " + "   ".join(cols))

    print("\nPart 2.  windows (a, a+Y], shifts h < Y, h = 0 mod Q")
    for e in (14, 16):
        Y = 1 << e
        print(f"  Y = 2^{e}:       a = 0             a = Y          a = 2Y, 3Y      a = 8Y, ..., 71Y")
        for Q in (1, 6, 30):
            cols = []
            for a_list in ([0], [Y], [2 * Y, 3 * Y], [j * Y for j in range(8, 72)]):
                c = np.concatenate([corr(lam, a, Y, Y)[Q::Q] for a in a_list])
                cols.append(cell(c, Y))
            print(f"    Q = {Q:3d}:  " + "   ".join(cols))

    print("\nPart 3.  symmetric sums: sum C'(h)^2 / sum (Y - h) over 0 < h < Y, h = 0 mod Q, Q = 1, 6, 30, 210")
    NM = 1 << 16
    spf = np.zeros(NM + 1, dtype=np.int64)
    for p in range(2, NM + 1):
        if spf[p] == 0:
            spf[p::p] = np.where(spf[p::p] == 0, p, spf[p::p])
    for e in (14, 16):
        Y = 1 << e
        fmt = lambda v: " ".join(f"{x:.4f}" for x in v)
        print(f"  Y = 2^{e}")
        print("    lambda:                            ", fmt(symmetric(lam, Y)))
        r = np.array([symmetric(rng.choice([-1.0, 1.0], size=Y + 1), Y) for _ in range(40)])
        print("    random signs, mean of 40:          ", fmt(r.mean(0)), "  sd of one sample:", fmt(r.std(0)))
        rows = []
        for _ in range(12):
            eps = rng.choice([-1.0, 1.0], size=NM + 1)
            f = np.ones(NM + 1)
            f[0] = 0
            for n in range(2, Y + 1):
                f[n] = f[n // spf[n]] * eps[spf[n]]
            rows.append(symmetric(f, Y))
        r = np.array(rows)
        print("    random compl. mult., mean of 12:   ", fmt(r.mean(0)), "  sd of one sample:", fmt(r.std(0)))

    Y = 1 << 10
    li = lam.astype(np.int64)
    sq = np.arange(2 * Y + 1, dtype=np.int64)
    sq[0] = 1
    for d in range(2, int((2 * Y) ** 0.5) + 1):
        while True:
            m = sq % (d * d) == 0
            if not m.any():
                break
            sq[m] //= d * d
    Ds = [d for d in range(1, 501) if sq[d] == d]
    N = dict.fromkeys(Ds, 0)
    act = 0
    n = np.arange(1, Y + 1)
    for h in range(1, Y):
        a, b = sq[n], sq[n + h]
        g = np.gcd(a, b)
        u, c = np.unique((a // g) * (b // g), return_counts=True)
        act += int((li[n] * li[n + h]).sum()) ** 2 - Y
        for d in Ds:
            if d == 1:
                N[d] += int((c * c).sum()) - Y
            else:
                gd = np.gcd(u, d)
                t = (u // gd) * (d // gd)
                i = np.searchsorted(u, t)
                i[i >= len(u)] = 0
                N[d] += int((c * c[i])[u[i] == t].sum())
    print(f"\nPart 4.  Y = 2^10, all 0 < h < Y: mean of C(h)^2 - Y = {act / (Y - 1):.1f}")
    print("    D  lambda(D)  pairs per shift  partial sum of lambda(D) * pairs")
    cum = 0.0
    for d in Ds:
        cum += li[d] * N[d] / (Y - 1)
        if d <= 15 or d in (21, 30, 42, 70, 101, 199, 299, 399, 499):
            print(f"  {d:3d}     {int(li[d]):+d}     {N[d] / (Y - 1):9.2f}      {cum:9.2f}")


if __name__ == "__main__":
    main()
