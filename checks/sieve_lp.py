"""Round 15, experiment A.  How much bilinear (Type II) information is needed to detect primes?  A linear program over 'fake worlds'.

 Setting (the framework of Ford-Maynard, 'On the theory of prime producing sieves', arXiv:2407.14368):
   Type I information:  sums over n = d*m with d <= x^gamma (arbitrary coefficients on d, m unrestricted);
   Type II information: sums over n = m1*m2 with m1 in [x^theta, x^(theta+nu)] (arbitrary coefficients on both).
 A 'fake world' multiplies the density of integers of each prime-factor shape s = (t_1,...,t_k), t_i = log p_i / log x, by 1 + r(s), r >= -1.
 It is invisible to the Type II information if r(s) = 0 whenever some sub-sum of s lies in [theta, theta+nu] or [1-theta-nu, 1-theta],
 and to the Type I information if, for every shape tau with |tau| <= gamma,   sum_rho w(rho) r(tau + rho) = 0   (rho = shape of the cofactor).
 The smallest possible value of 1 + r(prime) over all fake worlds is an upper bound for the best constant C^- in a lower bound for primes;
 if it is 0, no argument using only this information can produce primes.

 Discretisation: exponents on a grid of step 1/G; shapes = partitions of G into parts >= g0 (fake worlds are restricted to numbers without
 prime factors below x^(g0/G); this restriction can only raise the minimum).  Density of a shape: w = G * prod(1/t_i) / prod(multiplicity!).
 Usage: python3 sieve_lp.py                 (runs the checks against published values and the tables)"""
import sys, math, itertools, time
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
from functools import lru_cache

def free_shapes(G, g0, pmask):
    """partitions of G into parts >= g0 none of whose proper sub-sums is pinned (pmask = bit mask of pinned sums); pruned search"""
    out = []; full = (1 << (G + 1)) - 1
    def rec(rem, lo, cur, bits):
        if rem == 0: out.append(tuple(cur)); return
        for p in range(lo, rem + 1):
            if p != rem and rem - p < p: continue
            nb = (bits | (bits << p)) & full
            if nb & pmask: continue
            cur.append(p); rec(rem - p, p, cur, nb); cur.pop()
    rec(G, g0, [], 1)
    return out

def weight(shape):
    w = 1.0
    for t in shape: w /= t
    for v in set(shape): w /= math.factorial(shape.count(v))
    return w

def submultisets(shape):
    """distinct sub-multisets (as sorted tuples), including the empty one and the shape itself"""
    vals = sorted(set(shape)); cnts = [shape.count(v) for v in vals]
    for choice in itertools.product(*[range(c + 1) for c in cnts]):
        yield tuple(v for v, c in zip(vals, choice) for _ in range(c)), tuple(v for v, c, cc in zip(vals, choice, cnts) for _ in range(cc - c))

def solve(G, g0, gamma, windows, rmax=None, verbose=False, gamma_strict=False):
    """windows: list of (lo, hi) in exponent units; returns (minimum of 1 + r(prime), number of free shapes, number of constraints)"""
    pinned = np.zeros(G + 1, dtype=bool)
    for lo, hi in windows:
        a = math.ceil(lo * G - 1e-9); b = math.floor(hi * G + 1e-9)
        for s in range(max(a, 1), min(b, G - 1) + 1): pinned[s] = True; pinned[G - s] = True
    pmask = sum(1 << s for s in range(G + 1) if pinned[s])
    lim = gamma * G - (1e-9 if gamma_strict else -1e-9)
    free = free_shapes(G, g0, pmask)
    idx = {sh: i for i, sh in enumerate(free)}
    rows = {}; R = []; C = []; V = []
    for sh, j in idx.items():
        for tau, rho in submultisets(sh):
            if len(rho) == 0: continue
            if sum(tau) > lim: continue
            i = rows.setdefault(tau, len(rows))
            R.append(i); C.append(j); V.append(weight(rho) * (G if len(tau) == 0 else 1.0))
    A = coo_matrix((V, (R, C)), shape=(len(rows), len(free))).tocsr()
    c = np.zeros(len(free)); c[idx[(G,)]] = 1.0
    res = linprog(c, A_eq=A, b_eq=np.zeros(len(rows)), bounds=[(-1.0, rmax)] * len(free), method="highs")
    if res.status != 0: return None, len(free), len(rows)
    return 1.0 + res.fun, len(free), len(rows)

if __name__ == "__main__":
    t0 = time.time()
    print("(1) check against Ford-Maynard, Theorem 2.7: gamma = 1/2, Type II range [0, nu]")
    print("    published: C^-(1/2, 0, 1/5) ~ 0.362 ; C^- = 0 at nu = 0.1616 ; C^- > 0 for nu >= 0.1663")
    for G in (60, 120, 240, 480):
        vals = []
        for nu in (0.30, 0.25, 0.20, 0.18, 0.17, 0.1663, 0.1616, 0.15):
            v, nf, nc = solve(G, max(2, G // 60), 0.5, [(1.0 / G, nu)])
            vals.append("nu=%.4f: %.3f" % (nu, v))
        print("    G = %3d: %s   [%.0fs]" % (G, " ; ".join(vals), time.time() - t0), flush=True)
