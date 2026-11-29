"""Round 16, experiment 3.  Which pattern counts would have to be known?
 Same linear program (Type I level 1/2 exact, shapes = prime-factor patterns of p+2 with all prime factors >= x^(5/60)).
 Instead of a Type II window, the asymptotic count is assumed for a chosen family of patterns (r = 0 there); all other patterns are free.
 Output: minimum of 1 + r(prime).  A value 0 means: knowing those counts exactly (plus Bombieri-Vinogradov) still cannot produce twin primes.
 (Positive values are only indicative: the program does not let the adversary use numbers with prime factors below x^(5/60).)"""
import sys, time, math
import numpy as np
from scipy.optimize import linprog
from lp_eta import build
t0 = time.time(); G, g0 = 60, 5
shapes, idx, subs, A = build(G, g0, 0.5)
def run(name, pinned):
    bounds = [((0.0, 0.0) if (len(s) > 1 and pinned(s)) else (-1.0, None)) for s in shapes]
    c = np.zeros(len(shapes)); c[idx[(G,)]] = 1.0
    res = linprog(c, A_eq=A, b_eq=np.zeros(A.shape[0]), bounds=bounds, method="highs")
    npin = sum(1 for s in shapes if len(s) > 1 and pinned(s))
    print("   %-78s %s   (%d of %d patterns known)   [%.0fs]" % (name, "%.3f" % (1 + res.fun) if res.status == 0 else "infeasible", npin, len(shapes) - 1, time.time() - t0), flush=True)
half = G // 2
print("minimum of 1 + r(prime) when the counts of the listed patterns are known exactly:")
run("products of two primes (all sizes)", lambda s: len(s) == 2)
run("products of two primes with the smaller one in [x^(1/3), x^(1/2)]", lambda s: len(s) == 2 and 3 * s[0] >= G)
run("products of two or three primes", lambda s: len(s) <= 3)
run("products of at most four primes", lambda s: len(s) <= 4)
run("products of at most five primes", lambda s: len(s) <= 5)
run("products of at least three primes", lambda s: len(s) >= 3)
run("products of an even number of primes", lambda s: len(s) % 2 == 0)
run("products of an odd number (>= 3) of primes", lambda s: len(s) % 2 == 1)
run("patterns with all prime factors below x^(1/2)", lambda s: max(s) < half)
run("patterns with a prime factor above x^(1/2)", lambda s: max(s) > half)
run("patterns with a prime factor in [x^(1/3), x^(1/2)]", lambda s: any(3 * t >= G and t <= half for t in s))
run("patterns with a divisor in [x^(1/3), x^(1/2)] (the Type II window)", lambda s: any(((subs[idx[s]] >> v) & 1) for v in range(G // 3, half + 1)))
