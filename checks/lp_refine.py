"""Round 15, experiment A (refinement near the threshold): gamma = 1/2, Type II range [theta, 1/2], finer grid."""
import time, sys
from sieve_lp import solve
t0 = time.time()
G, g0 = 100, 5
for k in (44, 45, 46, 47, 48):
    out = []
    for rmax in (None, 3.0):
        v, nf, nc = solve(G, g0, 0.5, [(k / G, 0.5)], rmax=rmax)
        out.append("rmax=%s: %.3f" % (rmax, v))
        print("    G = %d, g0 = %d, theta = %.2f: %s  (%d free shapes, %d constraints)   [%.0fs]" % (G, g0, k / G, out[-1], nf, nc, time.time() - t0), flush=True)
