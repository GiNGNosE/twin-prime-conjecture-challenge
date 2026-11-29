"""Round 16, experiment 1.  How accurate must the Type II information be?
 Same linear program as sieve_lp.py, but shapes inside the Type II window are no longer pinned exactly: their weight may change by a
 relative amount r(s) with  -eta_minus <= r(s) <= eta_plus  (a fake world of this kind changes every Type II sum with coefficients
 bounded by 1 by at most max(eta_minus, eta_plus) times the trivial size of that sum).  Shapes outside the window: r >= -1.
 Type I information (level gamma, arbitrary coefficients) is kept exact.
 Output: the minimum of 1 + r(prime).  If it is 0, Type II bounds of that accuracy cannot produce primes.
 The parity world r(s) = (-1)^(number of prime factors) has eta = 1."""
import sys, math, itertools, time
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
from sieve_lp import weight, submultisets

def all_shapes(G, g0):
    out = []
    def rec(rem, lo, cur):
        if rem == 0: out.append(tuple(cur)); return
        for p in range(lo, rem + 1):
            if p != rem and rem - p < p: continue
            cur.append(p); rec(rem - p, p, cur); cur.pop()
    rec(G, g0, [])
    return out

def build(G, g0, gamma):
    shapes = all_shapes(G, g0); idx = {s: i for i, s in enumerate(shapes)}
    lim = gamma * G + 1e-9
    rows = {}; R = []; C = []; V = []
    subs = []
    for sh, j in idx.items():
        bits = 1
        for t in sh: bits |= bits << t
        subs.append(bits)
        for tau, rho in submultisets(sh):
            if len(rho) == 0 or sum(tau) > lim: continue
            i = rows.setdefault(tau, len(rows))
            R.append(i); C.append(j); V.append(weight(rho) * (G if len(tau) == 0 else 1.0))
    A = coo_matrix((V, (R, C)), shape=(len(rows), len(shapes))).tocsr()
    return shapes, idx, subs, A

def solve_eta(G, built, windows, em, ep, rmax=None):
    shapes, idx, subs, A = built
    pm = 0
    for lo, hi in windows:
        a = math.ceil(lo * G - 1e-9); b = math.floor(hi * G + 1e-9)
        for s in range(max(a, 1), min(b, G - 1) + 1): pm |= (1 << s) | (1 << (G - s))
    bounds = [((-em, ep) if (subs[j] & pm) else (-1.0, rmax)) for j in range(len(shapes))]
    c = np.zeros(len(shapes)); c[idx[(G,)]] = 1.0
    res = linprog(c, A_eq=A, b_eq=np.zeros(A.shape[0]), bounds=bounds, method="highs")
    return (1.0 + res.fun) if res.status == 0 else None

if __name__ == "__main__":
    t0 = time.time()
    G = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    g0 = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    built = build(G, g0, 0.5)
    print("G = %d, smallest prime factor x^(%d/%d): %d shapes, %d Type I constraints   [%.0fs]" % (G, g0, G, len(built[0]), built[3].shape[0], time.time() - t0), flush=True)
    wins = {"[x^%.3f, x^0.5] (everything)" % (g0 / G): [(g0 / G, 0.5)], "[x^(1/3), x^0.5]": [(1 / 3, 0.5)], "[x^0.40, x^0.5]": [(0.40, 0.5)],
            "[x^%.3f, x^0.20]" % (g0 / G): [(g0 / G, 0.20)], "[x^%.3f, x^(1/3)]" % (g0 / G): [(g0 / G, 1 / 3)]}
    etas = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
    print("(a) two-sided accuracy eta (|r| <= eta inside the window); columns eta = " + " ".join("%.1f" % e for e in etas))
    for name, w in wins.items():
        print("    %-28s " % name + " ".join("%.2f" % solve_eta(G, built, w, e, e) for e in etas) + "   [%.0fs]" % (time.time() - t0), flush=True)
    print("(b) only upper bounds known inside the window: -1 <= r <= eta_plus ; columns eta_plus = 0, 0.25, 0.5, 0.75, 1, 2, 3")
    for name, w in wins.items():
        print("    %-28s " % name + " ".join("%.2f" % solve_eta(G, built, w, 1.0, e) for e in (0.0, 0.25, 0.5, 0.75, 1.0, 2.0, 3.0)), flush=True)
    print("(c) only lower bounds known inside the window: -eta_minus <= r (no upper limit) ; columns eta_minus = 0, 0.25, 0.5, 0.75, 1")
    for name, w in wins.items():
        print("    %-28s " % name + " ".join("%.2f" % solve_eta(G, built, w, e, None) for e in (0.0, 0.25, 0.5, 0.75, 1.0)), flush=True)
