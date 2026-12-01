#!/usr/bin/env python3
"""Certificates for the parity of omega(p+2) read from the curve E_p: y^2 = x (x - p) (x + 2), one curve at a time
(docs/33).  None of them uses the factorization of p + 2.

Notation: N = conductor, w = root number, a_m = coefficients of the L-function, x = 2 pi / sqrt N.
For primes p = 5, 7 mod 8 with p + 2 squarefree, w = -mu(p+2) (docs/21, docs/32).

    Theta  = sum a_m exp(-m x)                 = f(i / sqrt N), the newform at the fixed point of the Fricke involution
    Theta1 = sum a_m (1 - m x) exp(-m x)
    A      = sum (a_m / m) exp(-m x)           L(E,1)  = (1 + w) A
    S      = sum (a_m / m) E_1(m x)            L'(E,1) = (1 - w) S      (E_1 = exponential integral)

  T1  w = -1  =>  Theta = 0;   w = +1  =>  Theta1 = 0.   So Theta != 0 certifies omega(p+2) odd.
  T2  L(E,1) >= 0 and L'(E,1) >= 0 (when w = -1).  So A < 0 certifies w = -1 and S < 0 certifies w = +1.
      Counts of these events by omega(p+2); A < 0 and S < 0 never together.
  T3  (assuming the Riemann hypothesis for L(E_p, s))  the explicit formula with the triangle g(u) = max(0, 1 - |u|/T),
      T = theta log p, gives  rank <= B(p, theta), with primes up to p^theta only.
      B < 1 certifies rank 0, hence omega(p+2) odd.  Counts, and the smallest B on the curves with w = -1 (must be >= 1).
  T4  Fourier transform of n -> a_l(E_n) modulo a prime l:
      sum_{n mod l} a_l(E_n) e(h n / l) = - chi(-h) tau(chi) e(-h / l) S(1, h^2 / 4; l)   (Kloosterman sum), h != 0.
      For squarefree m = l1 l2 the same with a factor mu(m):  mu(m) chi_m(-h) tau(chi_m) e(-h/m) S(1, h^2/4; m).
  T5  class numbers: for squarefree m = 5 mod 8,  h(-4m) = 2 mod 4  <=>  m is prime.
  T6  the 2-isogenous curve E'_p: y^2 = x (x^2 + 2(p-2) x + (p+2)^2): at a prime r | p+2 the fibre is I_4 and the
      Tamagawa number is 4 if r = 1, 3 mod 8 and 2 otherwise.  So the parity that the isogeny formula of Cassels
      reads off is the parity of #{r | p+2 : r = 1, 3 mod 8}: local data at the prime factors of p + 2.

usage: python3 frey_certificates.py [PMAX]      (default 2000, 7 seconds; 4000 takes about 20 seconds)
needs numpy, scipy, cypari
"""
import sys
from math import pi, sqrt, log, exp
import numpy as np
from scipy.special import exp1
from scipy.integrate import quad
from cypari import pari

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
EULER = 0.5772156649015329


def curve(n):
    return pari.ellinit([0, 2 - n, 0, -2 * n, 0])


def coeffs(E, M):
    s = str(pari.ellan(E, M))
    return np.array(s.strip()[1:-1].split(','), dtype=np.float64)


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


PR = primes_upto(PMAX + 10)


def rank_bound(E, N, p, theta):
    """explicit formula, triangle test function with T = theta log p; valid under RH for L(E, s)"""
    T = theta * log(p)
    Y = exp(T)
    gam = 2 * (-EULER + quad(lambda t: t / np.expm1(t), 0, T)[0] / T - log(1 - exp(-T)))
    tot = log(N) - 2 * log(2 * pi) + gam
    for l in PR:
        if l > Y:
            break
        l = int(l)
        a = int(pari.ellap(E, l))
        ll = log(l)
        if N % l == 0:
            b_prev, b = None, a
            k = 1
            while k * ll <= T:
                tot -= 2 * (a ** k) * ll / l ** k * (1 - k * ll / T)
                k += 1
        else:
            b0, b1 = 2.0, float(a)          # b_k = alpha^k + beta^k, alpha beta = l
            k = 1
            while k * ll <= T:
                tot -= 2 * b1 * ll / l ** k * (1 - k * ll / T)
                b0, b1 = b1, a * b1 - l * b0
                k += 1
    return tot / T


rows = {}
t1_bad = 0
both_neg = 0
worst_minus = {1.0: 9e9, 0.75: 9e9, 0.5: 9e9}
checkL = 0.0
for p in PR:
    p = int(p)
    if p < 11 or p > PMAX or p % 8 not in (5, 7) or not pari.issquarefree(p + 2):
        continue
    E = curve(p)
    N = int(pari.ellglobalred(E)[0])
    w = int(pari.ellrootno(E))
    om = int(pari.omega(p + 2))
    x = 2 * pi / sqrt(N)
    M = int(45 / x) + 10
    a = coeffs(E, M)
    m = np.arange(1, M + 1, dtype=np.float64)
    e = np.exp(-m * x)
    Theta = (a * e).sum()
    Theta1 = (a * (1 - m * x) * e).sum()
    A = (a / m * e).sum()
    S = (a / m * exp1(m * x)).sum()
    if w == -1:
        t1_bad += abs(Theta) / p > 1e-8
    else:
        t1_bad += abs(Theta1) / p > 1e-8
    both_neg += (A < -1e-9 and S < -1e-9)
    if p < 400:
        L0 = float(pari.lfun(E, 1))
        L1 = float(pari.lfun(E, 1, 1))
        checkL = max(checkL, abs(L0 - 2 * A) if w == 1 else abs(L1 - 2 * S))
    B = {th: rank_bound(E, N, p, th) for th in (1.0, 0.75, 0.5)}
    if w == -1:
        for th in B:
            worst_minus[th] = min(worst_minus[th], B[th])
    r = rows.setdefault(om, dict(n=0, theta_zero=0, theta_min=9e9, A_neg=0, S_neg=0, B={1.0: 0, 0.75: 0, 0.5: 0}, pos=0, neg=0, tsum=0.0))
    r['n'] += 1
    r['pos'] += Theta / p > 1e-8
    r['neg'] += Theta / p < -1e-8
    r['tsum'] += Theta / p
    if abs(Theta) / p <= 1e-8:
        r['theta_zero'] += 1
    else:
        r['theta_min'] = min(r['theta_min'], abs(Theta) / p)
    r['A_neg'] += A < -1e-9
    r['S_neg'] += S < -1e-9
    for th in B:
        r['B'][th] += B[th] < 1

print(f"T1  primes p = 5, 7 mod 8, 11 <= p <= {PMAX}, p + 2 squarefree: violations of (w = -1 => Theta = 0, w = +1 => Theta1 = 0): {t1_bad}")
print(f"    largest |L(E,1) - 2A| (w = +1) or |L'(E,1) - 2S| (w = -1) for p < 400: {checkL:.1e};  A < 0 and S < 0 together: {both_neg}")
print("T1/T2/T3 by omega(p+2):  primes | Theta = 0 | min |Theta|/p otherwise | A < 0 | S < 0 | B < 1 for theta = 1, 0.75, 0.5")
for om in sorted(rows):
    r = rows[om]
    tm = f"{r['theta_min']:.3f}" if r['theta_min'] < 9e9 else "-"
    print(f"      omega = {om}: {r['n']} | {r['theta_zero']} | {tm} | {r['A_neg']} | {r['S_neg']} | "
          f"{r['B'][1.0]}, {r['B'][0.75]}, {r['B'][0.5]}")
print("    sign of Theta where it is not 0: " + "; ".join(
    f"omega = {om}: {rows[om]['pos']} positive, {rows[om]['neg']} negative, mean of Theta/p {rows[om]['tsum'] / rows[om]['n']:+.3f}"
    for om in sorted(rows) if om % 2 == 1))
print("T3  smallest bound B on curves with w = -1 (rank >= 1): " + ", ".join(f"theta={th}: {v:.2f}" for th, v in worst_minus.items()))


# T4
def jacobi_table(m):
    return np.array([int(pari.kronecker(x, m)) for x in range(m)])


def kloosterman(a, b, m):
    tot = 0j
    for x in range(1, m):
        if np.gcd(x, m) == 1:
            tot += np.exp(2j * pi * ((a * x + b * pow(x, -1, m)) % m) / m)
    return tot


def a_table(l):
    chi = jacobi_table(l)
    xs = np.arange(l)
    return np.array([-chi[(xs * (xs - n) * (xs + 2)) % l].sum() for n in range(l)])


worst = 0.0
for l in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
    al = a_table(l)
    chi = jacobi_table(l)
    tau = (chi * np.exp(2j * pi * np.arange(l) / l)).sum()
    inv4 = pow(4, -1, l)
    for h in range(1, l):
        lhs = (al * np.exp(2j * pi * h * np.arange(l) / l)).sum()
        rhs = -chi[(-h) % l] * tau * np.exp(-2j * pi * h / l) * kloosterman(1, (h * h * inv4) % l, l)
        worst = max(worst, abs(lhs - rhs))
print(f"T4  prime moduli 5..37, all h != 0: largest |lhs - rhs| = {worst:.1e}")
worst = 0.0
for l1, l2 in ((3, 5), (3, 7), (5, 7), (5, 11), (7, 11), (3, 13)):
    mm = l1 * l2
    a1, a2 = a_table(l1), a_table(l2)
    n = np.arange(mm)
    am = a1[n % l1] * a2[n % l2]
    chi = jacobi_table(mm)
    tau = (chi * np.exp(2j * pi * n / mm)).sum()
    inv4 = pow(4, -1, mm)
    for h in range(1, mm):
        if np.gcd(h, mm) != 1:
            continue
        lhs = (am * np.exp(2j * pi * h * n / mm)).sum()
        rhs = chi[(-h) % mm] * tau * np.exp(-2j * pi * h / mm) * kloosterman(1, (h * h * inv4) % mm, mm)   # mu(m) = +1
        worst = max(worst, abs(lhs - rhs))
print(f"T4  moduli l1 l2 (six cases), gcd(h, m) = 1: largest |lhs - mu(m) chi_m(-h) tau e(-h/m) S(1, h^2/4; m)| = {worst:.1e}")

# T5
bad = cnt = 0
for mm in range(5, 40000, 8):
    if not pari.issquarefree(mm):
        continue
    cnt += 1
    bad += (int(pari.qfbclassno(-4 * mm)) % 4 == 2) != bool(pari.isprime(mm))
print(f"T5  squarefree m = 5 mod 8, m < 40000: {cnt} cases, failures of (h(-4m) = 2 mod 4 <=> m prime): {bad}")

# T6
bad = cnt = 0
for p in PR:
    p = int(p)
    if p < 11 or p > min(PMAX, 2000) or p % 8 not in (5, 7) or not pari.issquarefree(p + 2):
        continue
    E = curve(p)
    E2 = pari.ellinit([0, 2 * (p - 2), 0, (p + 2) ** 2, 0])
    if any(int(pari.ellap(E, l)) != int(pari.ellap(E2, l)) for l in (101, 103, 107)):
        bad += 1
    f = pari.factor(p + 2)
    for i in range(f.nrows()):
        r = int(f[i, 0])
        lr = pari.elllocalred(E2, r)
        cnt += 1
        bad += int(lr[1]) != 8 or int(lr[3]) != (4 if r % 8 in (1, 3) else 2)
print(f"T6  2-isogenous curve, p <= {min(PMAX, 2000)}: {cnt} primes r | p+2, failures of (I_4, c_r = 4 iff r = 1, 3 mod 8): {bad}")
