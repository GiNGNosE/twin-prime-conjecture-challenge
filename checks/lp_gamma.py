"""Round 15, experiment A (higher Type I level).  Thresholds on a grid of step 1/60.
 (a) Type II range [0, nu]: smallest nu (multiple of 1/60) for which the minimum over fake worlds is positive, for several gamma.
 (b) Type II range [theta, 1/2]: value at theta = 0.40, 0.4333, 0.45 for several gamma.
 (c) near the threshold for gamma = 1/2 and range [theta, 1/2]: effect of bounding r from above (bounded sequences)."""
import time, sys
from sieve_lp import solve
t0 = time.time(); G = 60
print("(a) range [0, nu], G = 60:")
for gam in (0.5, 0.55, 0.6, 0.617, 0.667, 0.75, 0.8):
    row = []
    for k in range(14, 4, -1):
        v, nf, nc = solve(G, 1, gam, [(1.0 / G, k / G)])
        row.append((k, v))
        if v < 1e-9: break
    pos = [k for k, v in row if v > 1e-9]
    print("    gamma = %.3f: positive down to nu = %d/60 = %.3f (value there %.3f); zero at nu = %d/60 = %.3f   [%.0fs]"
          % (gam, pos[-1], pos[-1] / G, dict(row)[pos[-1]], row[-1][0], row[-1][0] / G, time.time() - t0), flush=True)
print("(b) range [theta, 1/2], G = 60, g0 = 3:")
for gam in (0.5, 0.55, 0.6, 0.667):
    out = []
    for k in (24, 26, 27):
        v, nf, nc = solve(G, 3, gam, [(k / G, 0.5)])
        out.append("theta=%d/60: %.3f" % (k, v))
    print("    gamma = %.3f: %s   [%.0fs]" % (gam, " ; ".join(out), time.time() - t0), flush=True)
print("(c) gamma = 1/2, range [theta, 1/2], G = 60, g0 = 3, with r bounded above by rmax:")
for k in (26, 27, 28, 29):
    out = []
    for rmax in (None, 10.0, 3.0, 1.0):
        v, nf, nc = solve(G, 3, 0.5, [(k / G, 0.5)], rmax=rmax)
        out.append("rmax=%s: %s" % (rmax, "%.3f" % v if v is not None else "infeasible"))
    print("    theta = %d/60 = %.3f: %s   [%.0fs]" % (k, k / G, " ; ".join(out), time.time() - t0), flush=True)
