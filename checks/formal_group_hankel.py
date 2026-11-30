#!/usr/bin/env python3
"""Hankel determinants of the exponential of a formal group: divisibility against size.

Toy model of the "divisibility versus size" mechanism (docs/25).

E(z) = sum_a c_a z^a : exponential of a one-dimensional formal group over Z
                       (the parameter as a function of the logarithm z).
If E(zeta z) = zeta E(z) for a root of unity zeta of order s, put g_k = c_{s k + 1}.
H_m = det( g_{i+j} )_{0 <= i,j < m}   (a rational number, H_m = N_m / D_m in lowest terms).

p-adic side:  v_p(c_a) >= -(a-1)/(p^h - 1),  h = height at p  (h = 1 ordinary, h = 2 supersingular),
              so  v_p(H_m) >= - s m (m-1) / (p^h - 1).
complex side: E is meromorphic on C of order 2 (elliptic curves) or entire of order 1 (G_m),
              and |H_m| = exp( -(s/rho) m^2 log m + O(m^2) )  (rho = order).
N_m is a nonzero integer, so log D_m >= -log|H_m|, which is a lower bound for
    S_ord(x) = sum_{p ordinary, p <= x} log p / (p - 1),    x = s (2m - 2) + 1.

The script prints, for each curve:
  -log|H_m| / (m^2 log m),  log D_m / (m^2 log m),  log|N_m| / m^2,
  the lower bound for S_ord obtained from the inequality, and the true value of S_ord,
and a least-squares fit  -log|H_m| = alpha m^2 log m + beta m^2 + gamma m log m.

usage: python3 formal_group_hankel.py [M_lemniscate] [M_others]      (defaults 64 and 40; needs cypari)
"""
import sys
from fractions import Fraction
from math import log

import numpy as np
import cypari

pari = cypari.pari
pari.allocatemem(1500000000)

SIZES = (2, 3, 4, 6, 8, 12, 16, 20, 24, 32, 40, 48, 64, 80, 96, 128)


def lemniscate_coeffs(n):
    """c_a for sl(z), from sl'' = -2 sl^3."""
    s = [Fraction(0)] * (n + 3)
    s[1] = Fraction(1)
    sq = [Fraction(0)] * (n + 3)
    cu = [Fraction(0)] * (n + 3)
    nz = [1]
    for a in range(0, n + 1):
        if a % 4 == 2:
            sq[a] = sum(s[i] * s[a - i] for i in nz if 0 < a - i)
        if a % 4 == 3:
            cu[a] = sum(sq[a - i] * s[i] for i in nz if a - i >= 2)
        if a + 2 <= n and (a + 2) % 4 == 1:
            s[a + 2] = -2 * cu[a] / ((a + 2) * (a + 1))
            if s[a + 2]:
                nz.append(a + 2)
    return s[:n + 1]


def pari_exp_coeffs(ainv, n):
    E = pari.ellinit(ainv)
    ser = pari.ellformalexp(E, n + 2, 'z')
    out = [Fraction(0)] * (n + 1)
    for a in range(1, n + 1):
        c = pari.polcoef(ser, a)
        out[a] = Fraction(int(pari.numerator(c)), int(pari.denominator(c)))
    return E, out


def primes_upto(n):
    return [p for p in range(2, n + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


def vp(m, p):
    v = 0
    while m % p == 0:
        m //= p
        v += 1
    return v


def run(name, c, s, M, is_ord, special=()):
    """special: primes where the formal group is not a height 1 or 2 group over Z_p (their part of D is measured, not bounded)."""
    print(f"== {name}   (symmetry of order s = {s})")
    top_all = len(c) - 1
    # the p-adic bound on single coefficients
    checked = viol = 0
    for p in primes_upto(top_all):
        if p in special:
            continue
        h = 1 if is_ord(p) else 2
        for a in range(1, top_all + 1):
            if c[a] == 0:
                continue
            v = vp(c[a].numerator, p) - vp(c[a].denominator, p)
            checked += 1
            viol += v < -((a - 1) // (p ** h - 1))
    print(f"   v_p(c_a) >= -floor((a-1)/(p^h-1)):  {checked} pairs (a, p) checked, {viol} violations")
    g = [c[s * k + 1] for k in range(2 * M - 1)]
    print("     m  -log|H|/(m^2 log m)  log D/(m^2 log m)  log|N|/m^2   bound for S_ord   S_ord (true)   difference    x")
    data = []
    for m in SIZES:
        if m > M:
            break
        mat = pari.matrix(m, m, [pari(f"{g[i + j].numerator}/{g[i + j].denominator}") for i in range(m) for j in range(m)])
        d = pari.matdet(mat)
        N = abs(int(pari.numerator(d)))
        D = int(pari.denominator(d))
        if N == 0:
            print(f"{m:6d}  determinant is zero")
            continue
        if m == 2:
            print(f"        (H_2 = {d})")
        L = log(D) - log(N)
        top = s * (2 * m - 2) + 1
        logD_ord = other = 0.0
        S_true = 0.0
        for p in primes_upto(top):
            v = vp(D, p)
            if p not in special and is_ord(p):
                logD_ord += v * log(p)
                S_true += log(p) / (p - 1)
        other = log(D) - logD_ord                 # supersingular and special primes: measured
        S_low = (L - other) / (s * m * (m - 1))
        data.append((m, L))
        print(f"{m:6d}  {L / (m * m * log(m)):12.4f}      {log(D) / (m * m * log(m)):12.4f}     {log(N) / (m * m):10.4f}"
              f"   {S_low:12.4f}   {S_true:12.4f}   {S_true - S_low:10.4f}   {top:5d}")
    pts = [(m, L) for m, L in data if m >= 8]
    if len(pts) >= 4:
        A = np.array([[m * m * log(m), m * m, m * log(m)] for m, _ in pts])
        b = np.array([L for _, L in pts])
        sol, *_ = np.linalg.lstsq(A, b, rcond=None)
        print(f"   fit over m >= 8:  -log|H_m| = {sol[0]:.3f} m^2 log m + {sol[1]:.3f} m^2 + {sol[2]:.3f} m log m")


def main():
    M1 = int(sys.argv[1]) if len(sys.argv) > 1 else 64
    M2 = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    c = [Fraction(0)] * (2 * M2 + 2)
    f = 1
    for a in range(1, 2 * M2 + 2):
        f *= a
        c[a] = Fraction(1, f)
    run("multiplicative group, E = exp(z) - 1  [order 1; expected leading coefficient s/rho = 1]", c[:2 * M2], 1, M2, lambda p: True)
    c = lemniscate_coeffs(4 * (2 * M1 - 2) + 1)
    run("lemniscate sine, CM by Z[i]  [order 2; expected 4/2 = 2; ordinary iff p = 1 mod 4]", c, 4, M1, lambda p: p % 4 == 1, special=(2,))
    E, c = pari_exp_coeffs([0, 0, 0, 0, 1], 6 * (2 * M2 - 2) + 1)
    run("y^2 = x^3 + 1, CM by Z[w]  [order 2; expected 6/2 = 3; ordinary iff p = 1 mod 3]", c, 6, M2, lambda p: p % 3 == 1, special=(2, 3))
    E, c = pari_exp_coeffs([0, 0, 1, -1, 0], 2 * M2 - 1)
    run("y^2 + y = x^3 - x (conductor 37, no CM)  [order 2; expected 1/2]", c, 1, M2, lambda p: int(pari.ellap(E, p)) % p != 0)


main()
