"""Round 16, experiment 1 (one-sided versions).  See lp_eta.py.
 (b) inside the window only upper bounds are known:  -1 <= r <= eta_plus   (eta_plus = 3 is what an upper-bound sieve of level 1/2 gives);
 (c) inside the window only lower bounds are known:  -eta_minus <= r, no upper limit."""
import sys, time
from lp_eta import build, solve_eta
t0 = time.time(); G, g0 = 60, 5
built = build(G, g0, 0.5)
wins = {"[x^(1/3), x^0.5]": [(1 / 3, 0.5)], "[x^%.3f, x^0.5] (everything)" % (g0 / G): [(g0 / G, 0.5)]}
print("(b) -1 <= r <= eta_plus inside the window; columns eta_plus = 0, 0.25, 0.5, 0.75, 1, 3")
for name, w in wins.items():
    print("    %-28s " % name + " ".join("%.2f" % solve_eta(G, built, w, 1.0, e) for e in (0.0, 0.25, 0.5, 0.75, 1.0, 3.0)) + "   [%.0fs]" % (time.time() - t0), flush=True)
print("(c) -eta_minus <= r inside the window, no upper limit; columns eta_minus = 0, 0.25, 0.5, 0.75, 1")
for name, w in wins.items():
    print("    %-28s " % name + " ".join("%.2f" % solve_eta(G, built, w, e, None) for e in (0.0, 0.25, 0.5, 0.75, 1.0)) + "   [%.0fs]" % (time.time() - t0), flush=True)
