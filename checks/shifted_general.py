#!/usr/bin/env python3
"""Shifted primes p+h for a general fixed shift h != 0 (docs/54).

Usage: python3 shifted_general.py [X] [h1 h2 ...]
       (defaults X = 10000000 and h in -1 1 2 -2 3 4 6 -6 15 30; about 10 s, under 1 GB)

Model for the shift h: integers u with weight
    S_h(u) = 1[(u,h)=1] * 1[2 | u*h] * 2*C2 * prod_{q | u*h, q > 2} (q-1)/(q-2),
so that S_h(u)/log u is the Hardy--Littlewood prediction for "u - h is prime".
Constants (lam, lam_Omega are those of the shift 2, docs/43 and docs/45):
    lam_h(z)       = lam(z)       * [z if h odd]       * prod_{q | h, q > 2} (q-1)/(q-2+z),
    lam_h_Omega(z) = lam_Omega(z) * [z/(2-z) if h odd] * prod_{q | h, q > 2} (q-1)(q-z)/(q(q-2)+z),
the second for 0 <= z < q0(h) = smallest prime not dividing h.

For each h the script prints
  * sum log p over X < p <= 2X against the model total (should both be about X);
  * the largest deviation of P_k/M_k from 1 over the k with M_k >= X/100, for omega and Omega;
  * sum of 2^omega(p+h) over X < p <= 2X divided by X, against the classical limit phi(|h|)/|h|
    and against 2*lam_h(2) (these two must coincide exactly);
  * sum of z^Omega for one z between 2 and q0(h) (when q0(h) > 2) against the model, to see the wider range;
  * the count of p with p+h = m*q, q = P^+(p+h) > m, m <= 100, against the model.

These are checks of the main term.  They are not evidence for the Type II hypothesis.
"""
import sys
from math import gamma, log, gcd

import numpy as np

C2 = 0.6601618158468696


def prime_table(n):
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for q in range(2, int(n ** 0.5) + 1):
        if is_p[q]:
            is_p[q * q::q] = False
    return is_p


def factor_data(n):
    om = np.zeros(n + 1, dtype=np.int8)
    bo = np.zeros(n + 1, dtype=np.int8)
    sg = np.ones(n + 1, dtype=np.float64)       # prod over odd q | u of (q-1)/(q-2)
    rem = np.arange(n + 1, dtype=np.int64)
    pl = np.ones(n + 1, dtype=np.int64)
    small = prime_table(int(n ** 0.5) + 1)
    for q in np.nonzero(small)[0]:
        q = int(q)
        om[q::q] += 1
        pl[q::q] = q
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
    pl[big] = rem[big]
    return om, bo, sg, pl


def odd_prime_factors(h):
    h = abs(h)
    out = []
    q = 3
    while h % 2 == 0:
        h //= 2
    while q * q <= h:
        if h % q == 0:
            out.append(q)
            while h % q == 0:
                h //= q
        q += 2
    if h > 1:
        out.append(h)
    return out


def smallest_prime_not_dividing(h):
    q = 2
    while h % q == 0:
        q += 1
        while any(q % d == 0 for d in range(2, int(q ** 0.5) + 1)):
            q += 1
    return q


PS = None


def lam2(z, omega=True):
    global PS
    if PS is None:
        PS = np.nonzero(prime_table(2_000_000))[0][1:].astype(np.float64)
    if omega:
        f = (1 + z / (PS - 2)) * (1 - 1 / PS) ** z
    else:
        f = (PS * (PS - 2) + z) / ((PS - 2) * (PS - z)) * (1 - 1 / PS) ** z
    return 2 * C2 * 2.0 ** (-z) * float(np.prod(f)) / gamma(1 + z)


def lam_h(h, z):
    v = lam2(z, True) * (z if h % 2 else 1.0)
    for q in odd_prime_factors(h):
        v *= (q - 1) / (q - 2 + z)
    return v


def main():
    args = sys.argv[1:]
    X = int(args[0]) if args else 10_000_000
    hs = [int(a) for a in args[1:]] or [-1, 1, 2, -2, 3, 4, 6, -6, 15, 30]
    hmax = max(abs(h) for h in hs)
    n = 2 * X + hmax
    is_p = prime_table(n)
    om, bo, sg, pl = factor_data(n)
    p = np.nonzero(is_p[X + 1:2 * X + 1])[0] + X + 1
    lp = np.log(p.astype(np.float64))
    pr = np.nonzero(is_p)[0]
    lpr = np.log(pr.astype(np.float64))
    print(f"X = {X}, {len(p)} primes in (X, 2X], sum log p = {lp.sum():.1f}")
    print("    h  q0  model total   max|P/M-1| om  Om   sum 2^om / X   phi(h)/h  2lam_h(2)"
          "   z^Om: z  ratio   cofactor m<=100: count  model  ratio")
    for h in hs:
        ah = abs(h)
        ch = 2 * C2
        for q in odd_prime_factors(h):
            ch *= (q - 1.0) / (q - 2.0)
        u = np.arange(X + 1 + h, 2 * X + 1 + h, dtype=np.int64)
        ok = np.gcd(u, ah) == 1
        if h % 2:
            ok &= (u % 2 == 0)
        u = u[ok]
        S = ch * sg[u]
        up = p + h
        dev = []
        for arr in (om, bo):
            worst = 0.0
            for k in range(1, 16):
                b = S[arr[u] == k].sum()
                if b >= X / 100:
                    a = lp[arr[up] == k].sum()
                    worst = max(worst, abs(a / b - 1))
            dev.append(worst)
        t2 = (2.0 ** om[up].astype(np.float64)).sum() / X
        phi = ah
        for q in set(odd_prime_factors(h) + ([2] if h % 2 == 0 else [])):
            phi = phi // q * (q - 1)
        q0 = smallest_prime_not_dividing(ah)
        if q0 > 2:
            z = (2 + q0) / 2
            a = (lp * z ** bo[up].astype(np.float64)).sum()
            b = (S * z ** bo[u].astype(np.float64)).sum()
            zs = f"{z:4.1f} {a / b:7.4f}"
        else:
            zs = "   -       -"
        # cofactor: p + h = m q with q = P^+ > m, m <= 100
        qq = pl[up]
        mm = up // qq
        cnt = int(((mm <= 100) & (mm < qq)).sum())
        mod = 0.0
        for m in range(1, 101):
            if gcd(m, ah) != 1 or (h % 2 and m % 2):
                continue
            lo, hi = np.searchsorted(pr, [(X + h) // m + 1, (2 * X + h) // m + 1])
            mod += ch * sg[m] * float((1.0 / (log(m) + lpr[lo:hi])).sum())
        print(f"  {h:3d}  {q0:2d}  {S.sum():11.1f}      {dev[0]:.4f}  {dev[1]:.4f}"
              f"      {t2:.4f}     {phi / ah:.4f}    {2 * lam_h(h, 2.0):.4f}"
              f"       {zs}        {cnt:8d} {mod:10.1f} {cnt / mod:7.4f}")


if __name__ == "__main__":
    main()
