"""Round 17, experiment 1 (b): lambda-twisted Type I information (level 1/2) known only up to a relative error eta.  See lp_lambda.py."""
import time
from lp_lambda import build2, solve
t0 = time.time(); G = 60
for g0 in (10, 6, 5):
    b = build2(G, g0, 0.5, 0.5)
    print("smallest prime factor x^(%d/60): " % g0 + " ; ".join("eta=%.2f: %.2f" % (e, solve(G, b, e)) for e in (0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0)) + "   [%.0fs]" % (time.time() - t0), flush=True)
