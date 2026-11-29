"""Largest singular values of the matrix lambda(e*f + 2) (docs/13, section 6).

If lambda(p+2) is to cancel over primes p in the way the folded identity of
docs/12 needs, then (after decomposing the prime p into products e*f) the
matrix L[e,f] = lambda(e*f+2) must have no large singular value.  Compared
here with matrices of independent random signs of the same shape.
"""
import numpy as np, sys
rng = np.random.default_rng(1)

def liouville(N):
    om = np.zeros(N + 1, dtype=np.int8)
    sieve = np.ones(N + 1, dtype=bool); sieve[:2] = False
    for i in range(2, int(N**0.5) + 1):
        if sieve[i]: sieve[i*i::i] = False
    for p in np.nonzero(sieve)[0]:
        pk = int(p)
        while pk <= N:
            om[pk::pk] += 1; pk *= int(p)
    return (1 - 2 * (om & 1)).astype(np.int8)

def report(name, e, f, lam):
    A = lam[np.outer(e, f) + 2].astype(np.float64)
    s = np.linalg.svd(A, compute_uv=False)
    r = [np.linalg.svd(rng.choice([-1.0, 1.0], size=A.shape), compute_uv=False)[0] for _ in range(3)]
    triv = np.sqrt(A.size)
    print(f"{name}: shape {A.shape}, mean entry {A.mean():+.4f}")
    print(f"   top three singular values {s[0]:.1f} {s[1]:.1f} {s[2]:.1f};  random signs {np.mean(r):.1f};  trivial bound {triv:.1f}")
    print(f"   sigma_1 / trivial = {s[0]/triv:.4f}   (random: {np.mean(r)/triv:.4f})")

N = 3 * 10**7 + 10
lam = liouville(N)
print("balanced ranges")
for E in (1000, 2000, 3500):
    e = np.arange(E, min(2 * E, int((N - 10) ** 0.5)))
    report(f"e, f in [{E}, {e[-1]+1})", e, e, lam)
print("unbalanced ranges")
for (E1, E2) in ((20, 40), (100, 200), (400, 800)):
    e = np.arange(E1, E2); F = (N - 10) // (2 * E2)
    f = np.arange(F, 2 * F)
    report(f"e in [{E1},{E2}), f in [{F},{2*F})", e, f, lam)
print("odd e, f only (e*f+2 odd)")
e = np.arange(2001, 4001, 2)
report("e, f odd in [2001, 4001)", e, e, lam)
print("rows restricted to primes e (the shape used for shifted primes)")
is_p = np.ones(4001, dtype=bool); is_p[:2] = False
for i in range(2, 64):
    if is_p[i]: is_p[i*i::i] = False
e = np.nonzero(is_p)[0]; e = e[e >= 2000]; f = np.arange(2000, 4000)
report("e prime in [2000,4000), f in [2000,4000)", e, f, lam)
