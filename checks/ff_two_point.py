"""Round 12, experiment 1b.  How the p-th power structure settles two-point sums in F_3[t]:
for fixed f, the sum  S(f) = sum_{g mod f'} mu(f + g^3) mu(f + 1 + g^3)  runs over a full period (both factors depend on g mod f' only,
since (f+1)' = f').  Compare |S(f)| with the number of terms."""
import itertools, math
from sympy import Poly, symbols, GF
t = symbols('t'); K = GF(3)
def P(c): return Poly(list(reversed(c)), t, domain=K)
def mu(F):
    if F.degree() <= 0: return 1
    _, fac = F.factor_list()
    return 0 if any(e > 1 for _, e in fac) else (-1) ** len(fac)
for fc in ([0, 2, 1, 0, 1], [1, 0, 2, 0, 1, 1], [2, 1, 0, 1, 1, 0, 0, 1], [1, 2, 0, 0, 2, 1, 0, 1]):
    f = P(fc); fp = f.diff(t); d = fp.degree()
    k = max(d, (f.degree() // 3) + 1)        # g monic of degree k >= deg f' : every class mod f' occurs equally often among monic g of degree k
    S = 0; cnt = 0; nz = 0
    for low in itertools.product(range(3), repeat=k):
        g = P(list(low) + [1]); F = f + g**3
        v = mu(F) * mu(F + 1)
        S += v; cnt += 1; nz += (v != 0)
    per = 3 ** d
    print("f=%s  f'=%s (degree %d; factors %s): %d polynomials g (%d periods), nonzero terms %d, sum = %d  -> per period %+.2f of %d"
          % (f.as_expr(), fp.as_expr(), d, [str(a.as_expr()) + "^%d" % e for a, e in fp.factor_list()[1]], cnt, cnt // per, nz, S, S / (cnt / per), per), flush=True)
