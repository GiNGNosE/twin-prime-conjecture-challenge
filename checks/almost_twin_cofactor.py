"""Primes p for which p+2 is a prime times a small cofactor (docs/47, docs/48).

Part 1 (model).  For x < p <= 2x write p + 2 = m * q with q = P^+(p+2) the largest prime
factor; m = 1 is the twin prime case.  For each odd m the Hardy-Littlewood heuristic predicts

    N_m(x) = #{x < p <= 2x : p prime, (p+2)/m prime}
           ~ S(m) * integral_{(x+2)/m}^{(2x+2)/m} dt / (log t * log(m t - 2)),
    S(m) = 2 C_2 prod_{p | m, p > 2} (p-1)/(p-2),   C_2 = prod_{p>2} (1 - 1/(p-1)^2).

The script compares the counts with the predictions, for single m and summed over odd
m <= M.  This tests the model only; it is not evidence for Theorem E of docs/48, whose
range of the cofactor is far beyond computation.

Part 2 (partition identity for a function that does not see the marked primes).  With toy
bands, checks exactly (rational arithmetic) that for every clean u

    sum over K-subsets T of sum over a in A_T, a | u of gamma_T(u/a)  =  Phi(u) * [u covered],

for Phi(u) = 1[P^+(u) >= Q] with Q above all marked primes (docs/48, Proposition G), and
shows that the identity fails for Phi(u) = 1[u / P^+(u) <= D], which does see them.

Part 3 (model sum).  Checks sum_{m <= y, m odd} S(m) = y + O(sqrt y) and compares
sum_{m <= D, m odd} S(m)/m with log D.

Usage: python3 almost_twin_cofactor.py [x]      (default x = 10**7; about 25 MB, a few seconds)
"""
import sys
from fractions import Fraction
from itertools import combinations, product
from math import comb, log

import numpy as np


def part1(x, Ms=(1, 3, 9, 31, 101, 301, 1001)):
    nmax = 2 * x + 4
    sieve = np.ones(nmax + 1, dtype=bool)
    sieve[:2] = False
    for i in range(2, int(nmax**0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = False
    primes = np.flatnonzero(sieve)

    ps = primes[(primes > 2) & (primes < 10**6)].astype(np.float64)
    c2 = float(np.exp(np.sum(np.log1p(-1.0 / (ps - 1.0) ** 2))))

    def sing(m):
        s, n, p = 2 * c2, m, 3
        while p * p <= n:
            if n % p == 0:
                s *= (p - 1) / (p - 2)
                while n % p == 0:
                    n //= p
            p += 2
        if n > 1:
            s *= (n - 1) / (n - 2)
        return s

    def pred(m):
        t = np.linspace((x + 2) / m, (2 * x + 2) / m, 4001)
        f = 1.0 / (np.log(t) * np.log(m * t - 2.0))
        return sing(m) * float(np.sum((f[1:] + f[:-1]) * 0.5) * (t[1] - t[0]))

    def count(m):
        lo = np.searchsorted(primes, (x + 2) / m, side="right")
        hi = np.searchsorted(primes, (2 * x + 2) / m, side="right")
        p = m * primes[lo:hi] - 2
        p = p[(p > x) & (p <= 2 * x)]
        return int(np.count_nonzero(sieve[p]))

    n_primes = int(np.count_nonzero(sieve[x + 1:2 * x + 1]))
    big_l = log(1.5 * x)
    print("Part 1: counts against the Hardy-Littlewood prediction")
    print(f"x = {x}, primes in (x, 2x]: {n_primes}, C_2 = {c2:.6f}")
    print("single m:   m   count   prediction   ratio")
    cum_c, cum_p, rows, k = 0, 0.0, [], 0
    for m in range(1, max(Ms) + 1, 2):
        c, pr = count(m), pred(m)
        cum_c += c
        cum_p += pr
        if m <= 15:
            print(f"          {m:4d} {c:7d} {pr:12.1f}   {c / pr:.4f}")
        if m == Ms[k]:
            rows.append((m, cum_c, cum_p))
            k += 1
    print("summed over odd m <= M:   M   count   prediction   ratio   share of primes   leading term (x/L) log(L/(L - log M))")
    for big_m, c, pr in rows:
        lead = x / big_l * log(big_l / (big_l - log(big_m))) if big_m > 1 else 0.0
        print(f"                      {big_m:5d} {c:8d} {pr:12.1f}  {c / pr:.4f}   {c / n_primes:.4f}   {lead:12.1f}")
    return sing


def part2(limit=200000):
    bands = [(3, 5), (7, 11), (13, 17, 19)]
    big_k = 2
    marked = [p for b in bands for p in b]
    spf = list(range(limit + 1))
    for i in range(2, int(limit**0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i

    def pplus(n):
        best = 1
        while n > 1:
            p = spf[n]
            best = max(best, p)
            n //= p
        return best

    def omegas(n):
        return [sum(1 for p in b if n % p == 0) for b in bands]

    def run(phi, name):
        bad = checked = covered = 0
        for u in range(1, limit + 1):
            if any(u % (p * p) == 0 for p in marked):
                continue  # not clean
            om = omegas(u)
            hits = [i for i, w in enumerate(om) if w]
            total = Fraction(0)
            for t in combinations(range(len(bands)), big_k):
                if not all(om[i] for i in t):
                    continue
                for choice in product(*[[p for p in bands[i] if u % p == 0] for i in t]):
                    a = 1
                    for p in choice:
                        a *= p
                    h = u // a
                    oh = omegas(h)
                    hits_h = {i for i, w in enumerate(oh) if w} | set(t)
                    g = Fraction(phi(h))
                    for i in t:
                        g /= oh[i] + 1
                    total += g / comb(len(hits_h), big_k)
            target = phi(u) if len(hits) >= big_k else 0
            checked += 1
            covered += len(hits) >= big_k
            bad += total != target
        print(f"  {name}: clean u checked {checked}, covered {covered}, failures {bad}")

    print("Part 2: partition identity with toy bands {3,5}, {7,11}, {13,17,19}, K = 2, u <= %d" % limit)
    run(lambda n: int(pplus(n) >= 23), "Phi(u) = 1[P+(u) >= 23]     (blind to marked primes)")
    run(lambda n: int(n // pplus(n) <= 30), "Phi(u) = 1[u/P+(u) <= 30]   (sees marked primes)    ")


def part3(sing, ys=(10**3, 10**4, 10**5, 10**6)):
    print("Part 3: sum of S(m) over odd m <= y, and of S(m)/m, against y and log y")
    tot = totm = 0.0
    it = iter(ys)
    y = next(it)
    for m in range(1, max(ys) + 1, 2):
        s = sing(m)
        tot += s
        totm += s / m
        if m >= y - 1:
            print(f"  y = {y:8d}   sum S(m) = {tot:12.1f}   (sum - y)/sqrt(y) = {(tot - y) / y**0.5:7.3f}"
                  f"   sum S(m)/m = {totm:8.4f}   minus log y = {totm - log(y):7.4f}")
            y = next(it, None)
            if y is None:
                break


def part4(x, sing, Ds=(30, 100, 300, 1000)):
    """Both sides of (E1) of docs/48 at finite x, and their restriction to covered integers.

    Left:  sum of log p over primes x < p <= 2x with P^+(p+2) >= x/D.
    Model: sum of S(u) over odd u in (x+2, 2x+2] with P^+(u) >= x/D.
    Covered means: the cofactor has prime factors in at least 2 of the toy bands
    {3,5}, {7,11}, {13,17,19} (Proposition G of docs/48 with these bands in place of the real ones).
    """
    nmax = 2 * x + 4
    sieve = np.ones(nmax + 1, dtype=bool)
    sieve[:2] = False
    for i in range(2, int(nmax**0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = False
    primes = np.flatnonzero(sieve)
    bands = [(3, 5), (7, 11), (13, 17, 19)]
    big_l = log(x)
    print("Part 4: both sides of (E1) at x = %d (toy bands for 'covered')" % x)
    print("     D   sum log p     model M    ratio | covered: sum log p   model    ratio | x log(L/(L-log D))   M / that")
    for d in Ds:
        q_min = x / d
        lhs = mod = lhs_c = mod_c = 0.0
        for m in range(1, int((2 * x + 2) / q_min) + 2, 2):
            lo = np.searchsorted(primes, max(q_min, (x + 2) / m), side="left")
            hi = np.searchsorted(primes, (2 * x + 2) / m, side="right")
            q = primes[lo:hi]
            q = q[(m * q > x + 2) & (q >= q_min)]
            if q.size == 0:
                continue
            p = m * q - 2
            a = float(np.sum(np.log(p[sieve[p]])))
            b = sing(m) * float(np.sum((q - 1.0) / (q - 2.0)))
            cov = sum(1 for band in bands if any(m % r == 0 for r in band)) >= 2
            lhs += a
            mod += b
            if cov:
                lhs_c += a
                mod_c += b
        main = x * log(big_l / (big_l - log(d)))
        print(f"  {d:5d} {lhs:11.1f} {mod:11.1f}   {lhs / mod:.4f} |      {lhs_c:11.1f} {mod_c:11.1f}   {lhs_c / mod_c:.4f} |"
              f"      {main:11.1f}     {mod / main:.4f}")


if __name__ == "__main__":
    x0 = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**7
    s = part1(x0)
    part2()
    part3(s)
    part4(x0, s)
