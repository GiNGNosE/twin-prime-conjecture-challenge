"""Round 17: dependence of the Type II accuracy threshold (docs/11, section 1) on the smallest allowed prime factor x^(g0/60)."""
import time
from lp_eta import build, solve_eta
t0 = time.time(); G = 60
for g0 in (10, 6, 5):
    b = build(G, g0, 0.5)
    print("smallest prime factor x^(%d/60), window [x^(1/3), x^(1/2)]: " % g0 + " ".join("eta=%.1f: %.2f" % (e, solve_eta(G, b, [(1 / 3, 0.5)], e, e)) for e in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)) + "   [%.0fs]" % (time.time() - t0), flush=True)
