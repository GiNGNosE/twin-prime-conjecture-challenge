"""Round 14, experiment 2b.  Same moments as moments_small_vs_haar.py, but with residue-model windows of the SAME length as the
 physical window [X, 2X), so that the natural fluctuation between windows is known.  All traces exact (no random probes)."""
import numpy as np, math
exec(open("moments_small_vs_haar.py").read().split('print("primes:"')[0])
for X, nh in ((500, 300), (2000, 80)):
    phys = moments({p: X % p for p in P}, X, X, None)
    hs = np.array([moments({p: int(rng.integers(0, p)) for p in P}, 0, X, None) for _ in range(nh)])
    mu = hs.mean(0); sd = hs.std(0)
    print("X = %5d (%d residue-model windows of length X):" % (X, nh))
    print("   ratio physical/residue-model mean: " + " ".join("%.3f" % (phys[k] / mu[k]) for k in range(K)))
    print("   deviation in units of the window-to-window std: " + " ".join("%+.1f" % ((phys[k] - mu[k]) / sd[k]) for k in range(K)))
    print("   window-to-window std / mean:        " + " ".join("%.3f" % (sd[k] / mu[k]) for k in range(K)))
