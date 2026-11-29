"""Round 14, experiment 3.  How much does the step 'largest eigenvalue <= trace' give away?
 Block of Y consecutive positions, M = (R^{2k}) restricted to the block (positive semidefinite, Y x Y), toy operator with primes <= 97.
 The proof uses  lambda_max(M) <= trace(M), i.e. it allows lambda_max to be Y times the average diagonal entry.
 Printed: lambda_max(M) / (trace(M)/Y)  -- the factor actually present -- and its 2k-th root next to Y^(1/2k)."""
import numpy as np, math
exec(open("moments_small_vs_haar.py").read().split('print("primes:"')[0])
def block(res0, size):
    pad = K * PM; length = size + 2 * pad
    r0 = {p: (res0[p] - pad) % p for p in P}
    div, w = setup(r0, length)
    F = np.zeros((length, size)); F[pad + np.arange(size), np.arange(size)] = 1.0
    out = []
    for k in range(1, K + 1):
        F = apply(F, div, w)
        M = F.T @ F
        ev = np.linalg.eigvalsh(M)
        out.append((ev[-1], np.trace(M) / size))
    return out
for name, res0, Y in (("physical block at 10^6", {p: 10**6 % p for p in P}, 600), ("physical block at 10^6", {p: 10**6 % p for p in P}, 2400),
                      ("residue-model block", {p: int(rng.integers(0, p)) for p in P}, 2400)):
    o = block(res0, Y)
    print("%s, Y = %d:" % (name, Y))
    print("   k:                         " + " ".join("%7d" % k for k in range(1, K + 1)))
    print("   lambda_max / (trace/Y):    " + " ".join("%7.1f" % (a / b) for a, b in o))
    print("   its 2k-th root:            " + " ".join("%7.3f" % ((a / b) ** (1 / (2 * k))) for k, (a, b) in enumerate(o, 1)))
    print("   Y^(1/2k) (what is allowed):" + " ".join("%7.3f" % (Y ** (1 / (2 * k))) for k in range(1, K + 1)))
    print("   lambda_max^(1/2k):         " + " ".join("%7.3f" % (a ** (1 / (2 * k))) for k, (a, b) in enumerate(o, 1)))
