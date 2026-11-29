"""Round 15, experiment A (tables).  Uses sieve_lp.solve.
 (2) gamma = 1/2 (the Bombieri-Vinogradov level), Type II range [theta, 1/2] ending at the balanced point;
 (3) effect of the cut-off g0 and of the grid;  (4) effect of a higher Type I level gamma."""
import sys, time, math
from sieve_lp import solve
t0 = time.time()
which = sys.argv[1] if len(sys.argv) > 1 else "2"
if which == "2":
    print("(2) gamma = 1/2, Type II range [theta, 1/2]: minimum of 1 + r(prime) over fake worlds")
    for G, g0 in ((60, 3), (60, 2), (84, 3), (120, 4)):
        out = []
        for th in (0.30, 0.34, 0.36, 0.38, 0.40, 0.42, 0.44, 0.46, 0.48):
            v, nf, nc = solve(G, g0, 0.5, [(th, 0.5)])
            out.append("%.2f: %s (%d)" % (th, "%.3f" % v if v is not None else "fail", nf))
            if time.time() - t0 > 500: break
        print("    G = %3d, g0 = %d: %s   [%.0fs]" % (G, g0, " ; ".join(out), time.time() - t0), flush=True)
        if time.time() - t0 > 500: break
if which == "4":
    print("(4) higher Type I level gamma; Type II range [0, nu]: value at each nu  (G = 120)")
    G = 120
    for gam in (0.5, 0.55, 0.6, 0.617, 0.66, 0.75):
        out = []
        for nu in (0.25, 0.20, 0.18, 0.17, 0.16, 0.15, 0.14, 0.13, 0.12, 0.10):
            v, nf, nc = solve(G, 2, gam, [(1.0 / G, nu)])
            out.append("%.2f: %.3f" % (nu, v))
            if time.time() - t0 > 520: break
        print("    gamma = %.3f: %s   [%.0fs]" % (gam, " ; ".join(out), time.time() - t0), flush=True)
        if time.time() - t0 > 520: break
    print("(4b) higher Type I level gamma; Type II range [theta, 1/2]  (G = 60, g0 = 3)")
    for gam in (0.5, 0.55, 0.6, 0.66):
        out = []
        for th in (0.34, 0.38, 0.42, 0.46):
            v, nf, nc = solve(60, 3, gam, [(th, 0.5)])
            out.append("%.2f: %.3f" % (th, v))
        print("    gamma = %.3f: %s   [%.0fs]" % (gam, " ; ".join(out), time.time() - t0), flush=True)
