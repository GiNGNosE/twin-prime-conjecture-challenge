"""Round 16, experiment 3 (robustness).  Does 'knowing the counts of products of two primes' still help when smaller prime factors are allowed?
 Same program as lp_patterns.py for decreasing cut-off g0 (smallest allowed prime factor x^(g0/60))."""
import sys, time
import numpy as np
from scipy.optimize import linprog
from lp_eta import build
t0 = time.time(); G = 60
for g0 in (6, 5, 4, 3):
    shapes, idx, subs, A = build(G, g0, 0.5)
    out = []
    for name, pinned in (("two primes", lambda s: len(s) == 2), ("two or three primes", lambda s: len(s) <= 3), ("at most four primes", lambda s: len(s) <= 4),
                         ("a prime factor above x^(1/2)", lambda s: max(s) > G // 2), ("even number of primes", lambda s: len(s) % 2 == 0)):
        bounds = [((0.0, 0.0) if (len(s) > 1 and pinned(s)) else (-1.0, None)) for s in shapes]
        c = np.zeros(len(shapes)); c[idx[(G,)]] = 1.0
        res = linprog(c, A_eq=A, b_eq=np.zeros(A.shape[0]), bounds=bounds, method="highs")
        out.append("%s: %.3f" % (name, 1 + res.fun))
    print("smallest prime factor x^(%d/60) = x^%.3f (%d patterns): %s   [%.0fs]" % (g0, g0 / G, len(shapes), " ; ".join(out), time.time() - t0), flush=True)
