"""Split of sum_n Lambda(n) Lambda(n+2) by Vaughan's identity on both factors.

Vaughan's identity (parameters U, V) writes, for n > U,
    Lambda(n) = I_n + II_n,
    II_n = - sum_{m k = n, m > U, k > V} Lambda(m) * delta_k,
    delta_k = sum_{d | k, d <= V} mu(d),
and I_n is a combination of divisor sums with divisors d <= U V ("Type I").
II_n vanishes when n is prime.  The twin prime sum is then

    T = (I,I) + (I,II) + (II,I) + (II,II).

docs/18 records which known estimates apply to each part.  This script
computes the four parts and splits (II,II) according to whether n and n+2 have
a prime factor in a window ("marks").

usage: python3 vaughan_twin_split.py [x] [u] [window_lo] [window_hi]
       (U = V = x^u)
"""
import sys
from math import log

import numpy as np

x = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**7
u = float(sys.argv[2]) if len(sys.argv) > 2 else 0.2
wlo = int(sys.argv[3]) if len(sys.argv) > 3 else 5
whi = int(sys.argv[4]) if len(sys.argv) > 4 else 47
U = V = int(x**u)
n_max = x + 2

# smallest prime factor, primes, von Mangoldt
spf = np.zeros(n_max + 1, dtype=np.int32)
for i in range(2, int(n_max**0.5) + 1):
    if spf[i] == 0:
        sl = spf[i * i::i]
        sl[sl == 0] = i
idx = np.arange(n_max + 1, dtype=np.int32)
spf[spf == 0] = idx[spf == 0]
spf[:2] = 0
primes = np.flatnonzero(spf == idx)
primes = primes[primes >= 2]

lam = np.zeros(n_max + 1)
for p in primes:
    p = int(p)
    q = p
    while q <= n_max:
        lam[q] = log(p)
        q *= p


def mobius(n):
    res = 1
    while n > 1:
        p = int(spf[n])
        n //= p
        if n % p == 0:
            return 0
        res = -res
    return res


# delta_k for k <= n_max / U
K = n_max // U + 1
delta = np.zeros(K + 1)
mu_small = {d: mobius(d) for d in range(1, V + 1)}
for d in range(1, V + 1):
    if mu_small[d]:
        delta[d::d] += mu_small[d]

# II_n
II = np.zeros(n_max + 1)
m_list = np.flatnonzero(lam[: n_max // V + 1] > 0)
for m in m_list:
    m = int(m)
    if m <= U:
        continue
    kmax = n_max // m
    if kmax <= V:
        continue
    II[m * (V + 1): m * kmax + 1: m] -= lam[m] * delta[V + 1: kmax + 1]
I = lam - II


# independent check of the identity on a sample of n
def type_one(n):
    ps = []
    t = n
    while t > 1:
        p = int(spf[t])
        e = 0
        while t % p == 0:
            t //= p
            e += 1
        ps.append((p, e))
    divs = [1]
    for p, e in ps:
        divs = [d * p**j for d in divs for j in range(e + 1)]
    s = 0.0
    for d in divs:
        if d <= V and mu_small[d]:
            s += mu_small[d] * log(n / d)
        if d <= U * V:
            # c_d = sum_{a b = d, a <= V, b <= U} mu(a) Lambda(b)
            c = 0.0
            for a in range(1, min(V, d) + 1):
                if d % a == 0 and mu_small[a]:
                    b = d // a
                    if b <= U and lam[b] > 0:
                        c += mu_small[a] * lam[b]
            s -= c
    return s


rng = np.random.default_rng(1)
sample = rng.integers(U + 1, n_max, size=1500)
worst = max(abs(type_one(int(n)) - I[int(n)]) for n in sample)
print(f"x = {x}, U = V = {U}, window primes in [{wlo}, {whi}]")
print(f"identity check on 1500 random n: max |I_n (divisor sums) - (Lambda - II)_n| = {worst:.2e}")

n = np.arange(U + 1, x + 1)
a0, a2 = n, n + 2
T = float((lam[a0] * lam[a2]).sum())
s_ii = float((I[a0] * I[a2]).sum())
s_cross = float((I[a0] * II[a2] + II[a0] * I[a2]).sum())
s_22 = float((II[a0] * II[a2]).sum())
abs_22 = float(np.abs(II[a0] * II[a2]).sum())
print("all values divided by x:")
print(f"  T = sum Lambda(n) Lambda(n+2)     = {T / x:+.4f}")
print(f"  (I,I)                             = {s_ii / x:+.4f}")
print(f"  (I,II) + (II,I)                   = {s_cross / x:+.4f}")
print(f"  (II,II)                           = {s_22 / x:+.4f}")
print(f"  sum of the four parts             = {(s_ii + s_cross + s_22) / x:+.4f}")
print(f"  sum |II_n II_(n+2)|               = {abs_22 / x:+.4f}")
c_part = float((lam[a0] * I[a2] + I[a0] * lam[a2]).sum())
print("rearranged:  T = [C - (I,I)] + (II,II),  C = sum Lambda(n) I_(n+2) + I_n Lambda(n+2)")
print(f"  C                                 = {c_part / x:+.4f}")
print(f"  C - (I,I)  (Type I data only)     = {(c_part - s_ii) / x:+.4f}")

marked = np.zeros(n_max + 1, dtype=bool)
for p in primes:
    if wlo <= p <= whi:
        marked[int(p)::int(p)] = True
prod = II[a0] * II[a2]
m0, m2 = marked[a0], marked[a2]
print("(II,II) split by window primes of n and n+2 (value, and sum of absolute values):")
for name, mask in (("neither has one", ~m0 & ~m2), ("only n", m0 & ~m2),
                   ("only n+2", ~m0 & m2), ("both", m0 & m2)):
    print(f"  {name:16s} {float(prod[mask].sum()) / x:+.4f}   {float(np.abs(prod[mask]).sum()) / x:.4f}")
