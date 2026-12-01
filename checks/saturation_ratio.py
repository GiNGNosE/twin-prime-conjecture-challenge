#!/usr/bin/env python3
"""How much of a "divisibility versus size" integer is explained by the target class of primes (docs/32, section 4).

For an integer N built without knowing the primes, and a class C of primes that divide N for a local reason,
the saturation ratio is  (sum over p in C of v_p(N) log p) / log N.

  T1  N = binomial(2n, n), C = primes in (n, 2n]: ratio tends to 1 / log 4 = 0.7213.
  T2  N = product over composite n <= X + 2 of (n - 2)^{t(n)}, t(n) = number of ways n = a b with 2 <= a <= b.
      A prime p <= X with p + 2 composite divides N through the factor n = p + 2 ("k = 1 term");
      a twin prime p only divides N through n = k p + 2 with k >= 2.
      Ratio of the k = 1 terms: about c / log X, tending to 0.
  T3  N = product over 1 <= a <= 2m of Phi_m(a) (cyclotomic polynomial): every prime factor not dividing m is 1 mod m,
      the only such prime below 2m is m + 1.  Share of the prime m + 1 in log N.
  T4  von Staudt: for odd N, N divides the denominator of the Bernoulli number B_{N-1}
      if and only if N is prime or a Carmichael number (so this does not characterize primes).
  T5  Clement: n (n + 2) divides 4 ((n - 1)! + 1) + n  if and only if  n, n + 2 are both prime (n >= 3 odd).

usage: python3 saturation_ratio.py
needs numpy, cypari
"""
from math import lgamma, log
import numpy as np
from cypari import pari


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


# T1
out = []
for n in (10 ** 4, 10 ** 5, 10 ** 6):
    s = primes_upto(2 * n)
    idx = np.nonzero(s[n + 1:])[0] + n + 1
    theta = np.log(idx).sum()
    logbin = lgamma(2 * n + 1) - 2 * lgamma(n + 1)
    out.append(f"n={n}: {theta / logbin:.4f}")
print("T1  binomial(2n, n), primes in (n, 2n]: " + ", ".join(out) + f"   (limit 1/log 4 = {1 / log(4):.4f})")

# T2
out = []
for X in (10 ** 4, 10 ** 5, 10 ** 6):
    M = X + 2
    d = np.zeros(M + 1, dtype=np.int64)
    for a in range(1, M + 1):
        d[a::a] += 1
    n = np.arange(M + 1)
    root = np.rint(np.sqrt(n)).astype(np.int64)
    sq = (root * root == n).astype(np.int64)
    t = (d - 2 + sq) // 2                       # unordered factorizations n = a b, 2 <= a <= b
    t[:4] = 0
    logN = (t[4:] * np.log(n[4:] - 2)).sum()
    s = primes_upto(M)
    p = np.nonzero(s[:X + 1])[0]
    p = p[p >= 3]
    k1 = (t[p + 2] * np.log(p)).sum()
    twins = int(s[p + 2].sum())
    assert all((t[p + 2] == 0) == s[p + 2])
    out.append(f"X={X}: {k1 / logN:.4f} (times log X: {k1 / logN * log(X):.3f}; twin primes missing from the k=1 terms: {twins})")
print("T2  product of (ab - 2): share of the k = 1 terms: " + "; ".join(out))

# T3
out = []
for m in (30, 100, 1008):
    q = m + 1
    assert pari.isprime(q)
    tot = 0.0
    vq = 0
    pol = pari.polcyclo(m)
    for a in range(1, 2 * m + 1):
        v = abs(int(pari.subst(pol, 'x', a)))
        if v > 1:
            tot += float(pari.log(pari(v)))
        while v % q == 0:
            v //= q
            vq += 1
    out.append(f"m={m}: v_(m+1) = {vq}, share {vq * log(q) / tot:.5f}")
print("T3  product of Phi_m(a), a <= 2m: " + "; ".join(out))

# T4
bad = []
carm = []
for N in range(3, 3000, 2):
    den = int(pari.denominator(pari.bernfrac(N - 1)))
    div = den % N == 0
    isp = bool(pari.isprime(N))
    f = pari.factor(N)
    korselt = (not isp) and all(int(f[i, 1]) == 1 and (N - 1) % (int(f[i, 0]) - 1) == 0 for i in range(f.nrows()))
    if div != (isp or korselt):
        bad.append(N)
    if div and not isp:
        carm.append((N, bool(pari.isprime(N - 2))))
print(f"T4  odd N < 3000: N | denom(B_(N-1)) <=> N prime or Carmichael: failures {bad};"
      f" composite N that divide: {[c[0] for c in carm]}; of these, N - 2 prime: {[c[0] for c in carm if c[1]]}")

# T5
bad = 0
cnt = 0
for n in range(3, 3000, 2):
    N = n * (n + 2)
    f = 1
    for j in range(2, n):
        f = f * j % N
    clement = (4 * (f + 1) + n) % N == 0
    twin = bool(pari.isprime(n)) and bool(pari.isprime(n + 2))
    cnt += twin
    bad += clement != twin
print(f"T5  Clement's criterion, odd n < 3000: {cnt} twin pairs, failures: {bad}")
