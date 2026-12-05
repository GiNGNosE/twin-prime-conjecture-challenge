#!/usr/bin/env python3
"""The Liouville function at shifted primes: bias and variance over the shift (docs/56).

Usage: python3 liouville_shifted_primes.py [--no-spectral]
       (about 50 s, about 6 GB of memory; --no-spectral skips Part E and saves 40 s)

X = 2^24.  For every shift 1 <= b < X the script computes, by one FFT,
    S_b = sum over primes p <= X of lambda(p+b),            lambda = Liouville function.
If the signs lambda(p+b) were random, S_b would have mean 0 and variance pi(X).

Part A.  S_b for all b; mean and mean square by parity of b.
Part B.  The predicted bias.  Model: "u - b is prime" has probability S_b(u)/log(u-b) with
         S_b(u) = 1[(u,b)=1] 1[2 | ub] 2 C_2 prod_{q | ub, q > 2} (q-1)/(q-2)   (docs/54).
         The Dirichlet series sum_u lambda(u) S_b(u) u^{-s} equals zeta(2s)/zeta(s) * H_b(s),
             H_b(s) = prod_{p | b} (p/(p-1)) (1 + p^{-s}) * prod_{p nmid b} ( kappa_p - p^{1-s}/(p-1)^2 ),
             kappa_p = p(p-2)/(p-1)^2,
         so the pole of zeta(2s) at s = 1/2 predicts the bias
             E[S_b] ~ K(X) * H_b(1/2),     K(X) = li(sqrt(X)) / (2 zeta(1/2))  < 0.
         Printed: regression of S_b on H_b(1/2) over b < 10^6, means over classes of b,
         and individual shifts (primorials and odd analogues).
Part C.  The exact model sum M_b = sum_u lambda(u) S_b(u)/log(u-b) for a few shifts
         (it contains the oscillating terms that the single constant K(X) ignores).
Part D.  A fast version of M_b for all b <= 40000 (log(u-b) replaced by log u), and the
         residual z_b = (S_b - M_b)/sqrt(pi(X)): mean, variance, variance by class of b.
Part E.  Spectral prediction of the residual variance from the exponential sums of lambda at
         rationals a/q, q <= 1200:  Var(S_b - M_b) ~ pi(X) - Lambda_2 * sum_q mu(q)^2/phi(q) * (1 - w_q),
         where w_q is the mean over reduced a of |sum_{n<=X} lambda(n) e(an/q)|^2 / X after
         removing the mean over a, and Lambda_2 = sum_{p<=X} 1/log p.

These are numerical observations and heuristics.  Nothing here is proved.
"""
import math
import sys

import numpy as np

C2 = 0.6601618158468696
ZETA_HALF = -1.4603545088095868
X = 1 << 24
NMAX = 1 << 25


def sieve(n):
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for q in range(2, int(n ** 0.5) + 1):
        if is_p[q]:
            is_p[q * q::q] = False
    return is_p


def liouville_and_g(n, is_p):
    """lambda(u) and g(u) = prod_{odd p | u} (p-1)/(p-2) for u <= n."""
    par = np.zeros(n + 1, dtype=np.int8)
    g = np.ones(n + 1)
    rem = np.arange(n + 1, dtype=np.int64)
    for q in np.nonzero(is_p[:int(n ** 0.5) + 1])[0]:
        q = int(q)
        if q > 2:
            g[q::q] *= (q - 1.0) / (q - 2.0)
        pk = q
        while pk <= n:
            par[pk::pk] ^= 1
            rem[pk::pk] //= q
            pk *= q
    big = rem > 1
    par[big] ^= 1
    big2 = rem > 2
    r = rem[big2].astype(np.float64)
    g[big2] *= (r - 1) / (r - 2)
    lam = 1.0 - 2.0 * par
    lam[0] = 0
    return lam, g


def odd_prime_factors(b):
    out, b = [], abs(b)
    while b % 2 == 0:
        b //= 2
    q = 3
    while q * q <= b:
        if b % q == 0:
            out.append(q)
            while b % q == 0:
                b //= q
        q += 2
    if b > 1:
        out.append(b)
    return out


def li(x, n=400000):
    t = np.linspace(2.0, x, n)
    y = 1.0 / np.log(t)
    return float(((y[1:] + y[:-1]) / 2 * np.diff(t)).sum()) + 1.04516


def main():
    spectral = "--no-spectral" not in sys.argv
    is_p = sieve(NMAX)
    lam, g = liouville_and_g(NMAX, is_p)
    piX = int(is_p[:X + 1].sum())
    sig = math.sqrt(piX)
    print(f"X = 2^24 = {X}, pi(X) = {piX}, sqrt(pi(X)) = {sig:.1f}, sqrt(X) = {math.sqrt(X):.0f}, "
          f"L(X)/sqrt(X) = {lam[1:X + 1].sum() / math.sqrt(X):.4f}")

    # ---------------- Part A ----------------
    P = np.zeros(2 * NMAX)
    P[:X + 1] = is_p[:X + 1]
    Lm = np.zeros(2 * NMAX)
    Lm[:NMAX + 1] = lam
    c = np.fft.irfft(np.conj(np.fft.rfft(P)) * np.fft.rfft(Lm), n=2 * NMAX)
    S = np.rint(c[:X]).astype(np.int64)
    del P, Lm, c
    pr = np.nonzero(is_p[:X + 1])[0]
    for b in (1, 2, 7, 1000, 123456):
        assert S[b] == int(lam[pr + b].sum())
    print("\nPart A.  S_b = sum_{p <= X} lambda(p+b), all 1 <= b < 10^6")
    bb = np.arange(1, 10 ** 6)
    s = S[1:10 ** 6].astype(float)
    for name, sel in (("even b", bb % 2 == 0), ("odd b", bb % 2 == 1)):
        print(f"  {name}: mean S_b = {s[sel].mean():8.1f}, mean S_b^2 / pi(X) = {(s[sel] ** 2).mean() / piX:.3f}")

    # ---------------- Part B ----------------
    ps = np.nonzero(is_p[:10 ** 7])[0].astype(np.float64)
    kap = ps * (ps - 2) / (ps - 1) ** 2
    f_no = kap - np.sqrt(ps) / (ps - 1) ** 2
    f_yes = ps / (ps - 1) * (1 + ps ** -0.5)
    H = np.full(10 ** 6, float(np.prod(f_no)))
    for i, p in enumerate(np.nonzero(is_p[:10 ** 6])[0]):
        H[p::p] *= f_yes[i] / f_no[i]
    H[0] = 0
    K = li(math.sqrt(X)) / (2 * ZETA_HALF)
    h = H[1:]
    A = np.vstack([h, np.ones_like(h)]).T
    coef = np.linalg.lstsq(A, s, rcond=None)[0]
    print("\nPart B.  Predicted bias K(X) * H_b(1/2)")
    print(f"  K(X) = li(sqrt X)/(2 zeta(1/2)) = {K:.1f};  mean of H_b(1/2) over b < 10^6 = {h.mean():.4f} "
          f"(even b: {h[bb % 2 == 0].mean():.3f}, odd b: {h[bb % 2 == 1].mean():.3f})")
    print(f"  least squares S_b = a H_b(1/2) + c over b < 10^6:  a = {coef[0]:.1f}, c = {coef[1]:.1f}   (prediction: a = K, c = 0)")
    print("  class of b            number   mean S_b   K * mean H_b")
    for name, sel in (("6 | b", bb % 6 == 0), ("2 | b, 3 nmid b", (bb % 2 == 0) & (bb % 3 != 0)),
                      ("b odd, 3 | b", (bb % 2 == 1) & (bb % 3 == 0)), ("b odd, 3 nmid b", (bb % 2 == 1) & (bb % 3 != 0)),
                      ("30 | b", bb % 30 == 0), ("210 | b", bb % 210 == 0), ("2310 | b", bb % 2310 == 0),
                      ("30030 | b", bb % 30030 == 0)):
        print(f"  {name:18s} {int(sel.sum()):8d} {s[sel].mean():10.1f} {K * h[sel].mean():12.1f}")

    # ---------------- Part C ----------------
    lg = lam * g

    def model(b):
        cb = 2 * C2
        for q in odd_prime_factors(b):
            cb *= (q - 1.0) / (q - 2.0)
        u = np.arange(b + 3, X + b + 1)
        ok = np.gcd(u, b) == 1
        if b % 2:
            ok &= (u % 2 == 0)
        u = u[ok]
        return cb * float((lg[u] / np.log(u - b)).sum())

    print("\nPart C.  Individual shifts: S_b, exact model sum M_b, K * H_b(1/2), S_b in units of sqrt(pi(X))")
    print("        b      S_b       M_b    K*H_b   S_b/sigma  (S_b-M_b)/sigma")
    for b in (1, 2, 3, 4, 6, 12, 15, 30, 105, 210, 1155, 2310, 30030, 510510):
        M = model(b)
        print(f"  {b:7d} {S[b]:8d} {M:9.1f} {K * H[b]:8.1f} {S[b] / sig:9.2f} {(S[b] - M) / sig:12.2f}")

    # ---------------- Part D ----------------
    B = 40000
    F = np.zeros(X + 1)
    F[3:] = lg[3:X + 1] / np.log(np.arange(3, X + 1))
    Asum = np.zeros(2 * B + 1)
    for d in range(1, 2 * B + 1):
        Asum[d] = F[d::d].sum()
    spf = np.zeros(B + 1, dtype=int)
    for p in range(2, B + 1):
        if spf[p] == 0:
            spf[p::p] = np.where(spf[p::p] == 0, p, spf[p::p])

    def primes_of(b):
        out = []
        while b > 1:
            p = int(spf[b])
            out.append(p)
            while b % p == 0:
                b //= p
        return out

    M = np.zeros(B + 1)
    nprimes = np.zeros(B + 1, dtype=int)
    for b in range(1, B + 1):
        pl = primes_of(b)
        nprimes[b] = len(pl)
        cb = 2 * C2
        for q in pl:
            if q > 2:
                cb *= (q - 1.0) / (q - 2.0)
        base = 1 if b % 2 == 0 else 2
        tot = 0.0
        for mask in range(1 << len(pl)):
            d, sgn = 1, 1
            for i in range(len(pl)):
                if mask >> i & 1:
                    d *= pl[i]
                    sgn = -sgn
            if base * d <= 2 * B:
                tot += sgn * Asum[base * d]
        M[b] = cb * tot
    b4 = np.arange(1, B + 1)
    z = (S[1:B + 1] - M[1:]) / sig
    s4 = S[1:B + 1].astype(float)
    print(f"\nPart D.  Residual z_b = (S_b - M_b)/sqrt(pi(X)) for 1 <= b <= {B}")
    print(f"  mean S_b^2/pi(X): raw {(s4 ** 2).mean() / piX:.3f}; after removing K*H_b {((s4 - K * H[1:B + 1]) ** 2).mean() / piX:.3f}; "
          f"after removing M_b {(z ** 2).mean():.3f}")
    print("  class of b                  number   mean z   mean z^2")
    for name, sel in (("all", b4 > 0), ("even", b4 % 2 == 0), ("odd", b4 % 2 == 1), ("6 | b", b4 % 6 == 0),
                      ("b prime", is_p[b4]), ("b with >= 3 prime factors", nprimes[1:] >= 3)):
        print(f"  {name:26s} {int(sel.sum()):7d} {z[sel].mean():8.3f} {(z[sel] ** 2).mean():9.3f}")

    # ---------------- Part E ----------------
    if spectral:
        QC = 1200
        lamX = lam[:X + 1]
        n = np.arange(X + 1, dtype=np.int32)
        E = np.zeros(QC + 1)
        T0 = np.zeros(QC + 1)
        for d in range(1, QC + 1):
            T = np.bincount(n % d, weights=lamX, minlength=d)
            E[d] = float((T * T).sum())
            T0[d] = T[0]
        mu = np.ones(QC + 1, dtype=int)
        phi = np.arange(QC + 1)
        for p in range(2, QC + 1):
            if is_p[p]:
                mu[p::p] *= -1
                mu[p * p::p * p] = 0
                phi[p::p] -= phi[p::p] // p
        tot, tot_raw = 0.0, 0.0
        print(f"\nPart E.  Exponential sums of lambda at rationals a/q, squarefree q <= {QC}")
        print("     q   w_q (mean of |.|^2/X)   w_q after removing the mean over a")
        for q in range(1, QC + 1):
            if mu[q] == 0:
                continue
            Aq = sum(mu[q // d] * d * E[d] for d in range(1, q + 1) if q % d == 0)
            Cq = sum(mu[q // d] * d * T0[d] for d in range(1, q + 1) if q % d == 0)
            w = Aq / (phi[q] * X)
            wres = (Aq - Cq * Cq / phi[q]) / (phi[q] * X)
            tot += (1 - wres) / phi[q]
            if q <= 15:
                print(f"  {q:4d} {w:12.3f} {wres:24.3f}")
        L2 = float((1 / np.log(pr[1:])).sum())
        print(f"  sum over q <= {QC} of mu(q)^2/phi(q) * (1 - w_q) = {tot:.3f};  Lambda_2/pi(X) = {L2 / piX:.4f}")
        print(f"  predicted mean z^2 = 1 - {L2 / piX * tot:.3f} = {1 - L2 / piX * tot:.3f}   (measured in Part D: {(z ** 2).mean():.3f})")


if __name__ == "__main__":
    main()
