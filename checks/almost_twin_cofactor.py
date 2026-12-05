"""Primes p for which p+2 is a prime times a small cofactor (docs/47).

For x < p <= 2x write p + 2 = m * q with q = P^+(p+2) the largest prime factor.
m = 1 is the twin prime case.  For each odd m the Hardy-Littlewood heuristic predicts

    N_m(x) = #{x < p <= 2x : p prime, (p+2)/m prime}
           ~ S(m) * integral_{(x+2)/m}^{(2x+2)/m} dt / (log t * log(m t - 2)),
    S(m) = 2 C_2 prod_{p | m, p > 2} (p-1)/(p-2),   C_2 = prod_{p>2} (1 - 1/(p-1)^2).

The script compares the counts with the predictions, for single m and summed over
odd m <= M.  This tests the model only; it is not evidence for the conditional
theorem proposed in docs/47, whose range of M is far beyond computation.

Usage: python3 almost_twin_cofactor.py [x]      (default x = 10**7; needs about 25 MB at 10**7)
"""
import sys

import numpy as np


def main(x=10**7, Ms=(1, 3, 9, 31, 101, 301, 1001)):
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
    print("summed over odd m <= M:   M   count   prediction   ratio   share of the primes")
    for big_m, c, pr in rows:
        print(f"                      {big_m:5d} {c:8d} {pr:12.1f}  {c / pr:.4f}   {c / n_primes:.4f}")


if __name__ == "__main__":
    main(int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**7)
