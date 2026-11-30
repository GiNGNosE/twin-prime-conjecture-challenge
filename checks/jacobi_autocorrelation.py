#!/usr/bin/env python3
"""A factorization-free formula for mu via quadratic characters, and its Fourier side (docs/31, section 2).

For odd squarefree N and gcd(t, N) = 1 (Jacobi symbols; the symbol is 0 when the gcd is not 1):
  T1  sum_{a mod N} (a(a+t) / N) = mu(N).            In particular mu(n) mu(n+2) = sum_{a mod n(n+2)} (a(a+1) / n(n+2)).
With S_N(h) = sum_{a mod N} (a(a+1)/N) e(h a / N):
  T2  S_{n(n+2)}(h) = S_n(h * inv(2) mod n) * S_{n+2}(-h * inv(2) mod n+2)      (odd n, n(n+2) squarefree).
  T3  max_h |S_N(h)| <= 2 sqrt(N)  holds exactly when N is prime, for odd squarefree N with least prime factor >= 11
      (in the range tested; with a prime factor 3, 5 or 7 it can fail).
  T4  sum_h |S_N(h)|^4 / N^3 is close to 2^omega(N) when N has no small prime factor.
  T5  c_a = E_n[(a(a+1) / n(n+2))] (mean over odd n) and the partial sums of sum_a c_a: the part of
      sum_n mu(n(n+2)) that comes from a much smaller than sqrt(n).  The partial sums do not converge:
      c_a is of size 1/3 or so whenever a(a+1) is 4^k * 3 * square (a Pell equation).

  T6  (1/N) sum_h |S_N(h)/sqrt N|^s is close to m(s)^omega(N), m(s) = E|2 cos theta|^s for the Sato-Tate measure
      = (2/pi) 2^s B((s+1)/2, 3/2);  m(1) = 8/(3 pi), m(4) = 2, m(6) = 5.  So the moments of the Fourier side are
      the values of w^omega(N) at w = m(s): the same data as the generating function of section 4.

usage: python3 jacobi_autocorrelation.py
needs numpy, cypari
"""
from math import sqrt, pi, gamma
import numpy as np
from cypari import pari


def factor(n):
    M = pari.factor(n)
    return [int(M[i, 0]) for i in range(M.nrows())]


def chi_table(N, ps):
    """Jacobi symbol (a / N) for a = 0..N-1, N odd squarefree with prime factors ps."""
    a = np.arange(N)
    out = np.ones(N, dtype=np.int64)
    for p in ps:
        leg = np.zeros(p, dtype=np.int64)
        leg[(np.arange(1, p) ** 2) % p] = 1
        leg[leg == 0] = -1
        leg[0] = 0
        out *= leg[a % p]
    return out


def S_of(N, ps):
    chi = chi_table(N, ps)
    f = chi * np.roll(chi, -1)                 # (a(a+1)/N)
    return np.fft.fft(f).conj()                # S_N(h) = sum_a f(a) e(+h a / N)


# T1
bad = cnt = 0
for N in range(3, 6000, 2):
    if not pari.issquarefree(N):
        continue
    ps = factor(N)
    chi = chi_table(N, ps)
    mu = (-1) ** len(ps)
    for t in (1, 2, 3, 5):
        if np.gcd(t, N) != 1:
            continue
        cnt += 1
        bad += int((chi * np.roll(chi, -t)).sum()) != mu
print(f"T1  odd squarefree N < 6000, shifts t in (1, 2, 3, 5) coprime to N: {cnt} cases, sum != mu(N): {bad}")

# T2
bad = cnt = 0
worst = 0.0
for n in range(3, 400, 2):
    N = n * (n + 2)
    if not pari.issquarefree(N):
        continue
    SN = S_of(N, factor(N))
    Sn = S_of(n, factor(n))
    Sm = S_of(n + 2, factor(n + 2))
    i2n = pow(2, -1, n)
    i2m = pow(2, -1, n + 2)
    h = np.arange(N)
    pred = Sn[(h * i2n) % n] * Sm[(-h * i2m) % (n + 2)]
    err = np.abs(SN - pred).max()
    worst = max(worst, err)
    cnt += 1
    bad += err > 1e-6 * N
print(f"T2  odd n < 400 with n(n+2) squarefree: {cnt} cases, largest |S_N(h) - S_n S_(n+2)| = {worst:.1e}, failures: {bad}")

# T3, T4
ok = True
cnt = 0
fails_small = set()
for N in range(15, 9000, 2):
    if not pari.issquarefree(N):
        continue
    ps = factor(N)
    S = S_of(N, ps)
    mx = np.abs(S).max()
    good = (mx <= 2 * sqrt(N) + 1e-6) == (len(ps) == 1)
    if ps[0] >= 11:
        cnt += 1
        ok &= good
    elif not good:
        fails_small.add(ps[0])
print(f"T3  odd squarefree N < 9000 with least prime factor >= 11: (max_h |S_N(h)| <= 2 sqrt N) <=> (N prime) in all {cnt} cases: {ok}"
      f"   (it fails for some N whose least prime factor is in {sorted(fails_small)})")
print("T4  N, prime factors, max|S|/sqrt(N), sum|S|^4/N^3:")
for N in (8999, 8881, 83 * 89, 97 * 101, 19 * 23 * 29, 11 * 13 * 17 * 19):
    ps = factor(N)
    S = S_of(N, ps)
    print(f"      {N} = {'*'.join(map(str, ps))}: {np.abs(S).max() / sqrt(N):.3f}, {(np.abs(S) ** 4).sum() / N ** 3:.3f}")

# T5: c_a = mean over odd n (one period) of the Kronecker symbol (a(a+1) / n(n+2))
def c_of(a):
    x = a * (a + 1)
    v2 = 0
    while x % 2 == 0:
        x //= 2
        v2 += 1
    if v2 % 2:
        return 0.0                      # the factor (2/N) averages to zero over n mod 8
    val = float(pari.kronecker(-1, x))  # (A/N) = (N/A)(-1/A) because N = 3 mod 4
    M = pari.factor(x)
    for i in range(M.nrows()):
        l, e = int(M[i, 0]), int(M[i, 1])
        val *= (-1.0 / l) if e % 2 else (l - 2.0) / l
    return val


C = 0.0
marks = {}
for a in range(1, 200001):
    C += c_of(a)
    if a in (10, 100, 1000, 10000, 100000, 200000):
        marks[a] = C
print("T5  partial sums of C = sum_a c_a: " + ", ".join(f"a<={k}: {v:+.5f}" for k, v in marks.items()))
# direct check of c_a for small a by averaging over odd n
errs = []
for a in (3, 4, 11, 15, 27):
    x = a * (a + 1)
    per = 8 * x
    vals = [int(pari.kronecker(x, n * (n + 2))) for n in range(1, 2 * per, 2)]
    errs.append(abs(sum(vals) / len(vals) - c_of(a)))
print(f"    direct averages for a in (3, 4, 11, 15, 27) agree with the formula to {max(errs):.1e}")


# T6: general moments
def m_of(s):
    return (2 / pi) * 2 ** s * gamma((s + 1) / 2) * gamma(1.5) / gamma(s / 2 + 2)


print("T6  N: (1/N) sum_h |S_N(h)/sqrt N|^s  versus  m(s)^omega(N), for s = 1, 3, 6")
for N in (8999, 9973, 83 * 107, 97 * 101, 41 * 43 * 47, 23 * 29 * 31 * 37):
    ps = factor(N)
    A = np.abs(S_of(N, ps)) / sqrt(N)
    print("      " + f"{N} = {'*'.join(map(str, ps))}: "
          + ", ".join(f"{(A ** s).mean():.3f} vs {m_of(s) ** len(ps):.3f}" for s in (1, 3, 6)))
