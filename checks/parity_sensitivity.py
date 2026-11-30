#!/usr/bin/env python3
"""A sensitivity meter for candidate "sources of parity information" (docs/24). Needs cypari.

On pairs (n, n+2) of odd numbers without prime factors <= z (so each is a prime
or a product of two primes when z >= X^(1/3)), the sieve-invisible direction is
t(n) = lambda(n) lambda(n+2).  For each candidate function q(n) this script
prints its correlation with t(n) and with the root number w(E_n) of
E_n : y^2 = x(x-n)(x+2)  (w = -(-2/n) t for squarefree n, n+2).

Candidates:
  kron      (-2/n)                                  (a residue symbol; no sensitivity expected)
  a_p       a_103(E_n)                              (a function of n mod 103)
  nagao_P   sum_{p <= P} a_p(E_n) log p / p         (truncated explicit-formula sum)
  fermat    [2^(n-1) = 1 mod n][2^(n+1) = 1 mod n+2]  (primality of both)

usage: python3 parity_sensitivity.py [X] [z] [sample_for_large_P]
"""
import math
import sys

from cypari import pari


def corr(xs, ys):
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    vx = sum((x - mx) ** 2 for x in xs)
    vy = sum((y - my) ** 2 for y in ys)
    if vx == 0 or vy == 0:
        return float("nan")
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(vx * vy)


def main():
    X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 400000
    z = int(sys.argv[2]) if len(sys.argv) > 2 else 74
    sample = int(sys.argv[3]) if len(sys.argv) > 3 else 1500
    small = [p for p in range(3, z + 1) if pari.isprime(p)]
    primes = [int(p) for p in pari.primes(pari.primepi(10 ** 5))]
    logs = [math.log(p) / p for p in primes]
    cut = {P: sum(1 for p in primes if p <= P) for P in (10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5)}

    rows = []
    for n in range(z + 1 + z % 2, X, 2):
        if any(n % p == 0 or (n + 2) % p == 0 for p in small):
            continue
        lam = (-1) ** int(pari.bigomega(n) + pari.bigomega(n + 2))
        E = pari.ellinit([0, 2 - n, 0, -2 * n, 0])
        w = int(pari.ellrootno(E))
        big = len(rows) < sample
        an = pari.ellan(E, 10 ** 5 if big else 10 ** 4)
        bad = n * (n + 2)
        nag = {}
        acc = 0.0
        i = 0
        for P in (10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5):
            if P == 10 ** 5 and not big:
                break
            while i < cut[P]:
                p = primes[i]
                if bad % p:
                    acc += int(an[p - 1]) * logs[i]
                i += 1
            nag[P] = acc
        rows.append({
            "t": lam, "w": w,
            "kron": int(pari.kronecker(-2, n)),
            "a_p": int(an[102]),
            "fermat": int(pow(2, n - 1, n) == 1 and pow(2, n + 1, n + 2) == 1),
            **{f"nagao_{P}": v for P, v in nag.items()},
        })
    print(f"pairs n < {X} with n(n+2) free of primes <= {z}: {len(rows)}")
    print(f"correlation of t = lambda(n)lambda(n+2) with w(E_n): {corr([r['t'] for r in rows], [r['w'] for r in rows]):+.3f}"
          f"   and of  -(-2/n) t  with w: "
          f"{corr([-r['kron'] * r['t'] for r in rows], [r['w'] for r in rows]):+.3f}")
    print(f"{'candidate':12s} {'pairs':>6s} {'corr with t':>12s} {'corr with w':>12s}")
    for name in ("kron", "a_p", "nagao_100", "nagao_1000", "nagao_10000", "nagao_100000", "fermat"):
        sub = [r for r in rows if name in r]
        print(f"{name:12s} {len(sub):6d} {corr([r[name] for r in sub], [r['t'] for r in sub]):+12.3f} "
              f"{corr([r[name] for r in sub], [r['w'] for r in sub]):+12.3f}")
    # mean of the longest Nagao sum by sign of the root number
    for name in ("nagao_10000", "nagao_100000"):
        sub = [r for r in rows if name in r]
        for sgn in (1, -1):
            v = [r[name] for r in sub if r["w"] == sgn]
            print(f"  mean {name} when w = {sgn:+d}: {sum(v) / len(v):+.3f}  (n = {len(v)})")


if __name__ == "__main__":
    main()
