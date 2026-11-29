"""Round 9, test B: in F_3[t] the Moebius function is 'periodic' along the additive direction g -> f + g^3.
Claim (Pellet/Stickelberger + (g^3)' = 0; the mechanism used by Sawin-Shusterman):
  for fixed f and monic g of fixed degree k (3k > deg f), mu(f + g^3) depends only on g mod f'.
Control: for F = f + t*g^3 the derivative changes with g and no such dependence is expected."""
import itertools, sys, time, random
from sympy import Poly, symbols, GF
t = symbols('t')
K = GF(3)

def P(coeffs_low_to_high):
    return Poly(list(reversed(coeffs_low_to_high)), t, domain=K)

def mu(F):
    if F.degree() <= 0: return 1
    _, fac = F.factor_list()
    if any(e > 1 for _, e in fac): return 0
    return -1 if len(fac) % 2 else 1

def run(fc, k, control=False):
    f = P(fc); fp = f.diff(t)
    d = fp.degree()
    classes = {}
    t0 = time.time()
    for low in itertools.product(range(3), repeat=k):
        g = P(list(low) + [1])
        F = f + (P([0, 1]) * g**3 if control else g**3)
        key = tuple(g.rem(fp).all_coeffs())
        classes.setdefault(key, []).append(mu(F))
    const = sum(1 for v in classes.values() if len(set(v)) == 1)
    sizes = sorted(set(len(v) for v in classes.values()))
    vals = {}
    for v in classes.values():
        if len(set(v)) == 1: vals[v[0]] = vals.get(v[0], 0) + 1
    print("%s f=%s  f'=%s (deg %d)  k=%d  deg F=%d  #g=%d  classes mod f': %d (sizes %s)  constant on %d classes  values per class %s  [%.0fs]"
          % ("CONTROL f+t*g^3:" if control else "f+g^3:", f.as_expr(), fp.as_expr(), d, k, 3 * k + (1 if control else 0), 3**k, len(classes), sizes, const, vals, time.time() - t0), flush=True)

run([2, 1, 1, 0, 0, 0, 1], 4)            # f = t^6+t^2+t+2, f' = 2t+1  (degree 1)
run([0, 2, 1, 0, 1], 5)                  # f = t^4+t^2+2t, f' = t^3+2t+2 (degree 3)
run([1, 1, 0, 0, 1, 0, 0, 1], 7)         # f = t^7+t^4+t+1, f' = t^6+t^3+1 (degree 6)
run([1, 1, 0, 0, 1, 0, 0, 1], 8)
run([2, 1, 1, 0, 0, 0, 1], 4, control=True)
run([0, 2, 1, 0, 1], 5, control=True)
