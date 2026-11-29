"""Round 17, experiment 1.  Is one-point parity information enough?
 Information assumed (no Type II information at all):
   (I)   Type I sums of the sequence (level 1/2, arbitrary coefficients)                      -- Bombieri-Vinogradov for p+2;
   (I-L) the same sums twisted by the Liouville function:  sum over n = d*m, d <= x^gl, of a_n * lambda(n)  ('lambda-twisted Type I'),
         known up to a relative error eta (eta = 0: exactly).
 Fake worlds multiply the weight of each prime-factor shape s by 1 + r(s), r >= -1, and must leave (I) unchanged and (I-L) within eta.
 Output: minimum of 1 + r(prime).  The parity world r = lambda is excluded by (I-L) as soon as eta < 1.
 Shapes: partitions of G = 60 into parts >= g0 (numbers p+2 without prime factors below x^(g0/60))."""
import sys, math, time
import numpy as np
from scipy.sparse import coo_matrix, vstack
from scipy.optimize import linprog
from sieve_lp import weight, submultisets
from lp_eta import all_shapes

def build2(G, g0, gamma, gl):
    shapes = all_shapes(G, g0); idx = {s: i for i, s in enumerate(shapes)}
    rows = {}; R = []; C = []; V = []
    rowsL = {}; RL = []; CL = []; VL = []; triv = {}
    for sh, j in idx.items():
        for tau, rho in submultisets(sh):
            if len(rho) == 0: continue
            st = sum(tau); w = weight(rho) * (G if len(tau) == 0 else 1.0)
            if st <= gamma * G + 1e-9:
                i = rows.setdefault(tau, len(rows)); R.append(i); C.append(j); V.append(w)
            if st <= gl * G + 1e-9:
                i = rowsL.setdefault(tau, len(rowsL)); RL.append(i); CL.append(j); VL.append(w * (-1) ** len(rho))
                triv[i] = triv.get(i, 0.0) + w
    A = coo_matrix((V, (R, C)), shape=(len(rows), len(shapes))).tocsr()
    AL = coo_matrix((VL, (RL, CL)), shape=(len(rowsL), len(shapes))).tocsr()
    tv = np.array([triv[i] for i in range(len(rowsL))])
    return shapes, idx, A, AL, tv

def solve(G, built, eta):
    shapes, idx, A, AL, tv = built
    c = np.zeros(len(shapes)); c[idx[(G,)]] = 1.0
    bounds = [(-1.0, None)] * len(shapes)
    if eta == 0:
        res = linprog(c, A_eq=vstack([A, AL]).tocsr(), b_eq=np.zeros(A.shape[0] + AL.shape[0]), bounds=bounds, method="highs")
    else:
        res = linprog(c, A_eq=A, b_eq=np.zeros(A.shape[0]), A_ub=vstack([AL, -AL]).tocsr(), b_ub=np.concatenate([eta * tv, eta * tv]), bounds=bounds, method="highs")
    return (1 + res.fun) if res.status == 0 else None

if __name__ == "__main__":
    t0 = time.time(); G = 60
    print("(a) Type I (level 1/2) + exact lambda-twisted Type I (level gl), no Type II: minimum of 1 + r(prime)")
    for g0 in (10, 6, 5, 4):
        out = []
        for gl in (0.5, 0.4, 0.3, 0.2, 0.1, 0.0):
            b = build2(G, g0, 0.5, gl)
            out.append("gl=%.1f: %.3f" % (gl, solve(G, b, 0.0)))
        print("    smallest prime factor x^(%d/60): %s   [%.0fs]" % (g0, " ; ".join(out), time.time() - t0), flush=True)
    print("(b) lambda-twisted Type I (level 1/2) known only up to a relative error eta:")
    for g0 in (6, 5):
        b = build2(G, g0, 0.5, 0.5)
        print("    smallest prime factor x^(%d/60): " % g0 + " ; ".join("eta=%.1f: %.2f" % (e, solve(G, b, e)) for e in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0)) + "   [%.0fs]" % (time.time() - t0), flush=True)
