"""Round 12, experiment 1.  The four-variable sum on the determinant equation in F_3[t]:
      M = sum_{ad - bc = h; a,b,c,d monic of degree k} mu(a) mu(b) mu(c) mu(d),     h = 1 or h = t,
written as sum_F U(F) U(F - h) with U(F) = sum_{ad = F} mu(a) mu(d).  N = same sum with mu^2 (number of solutions on the support)."""
import numpy as np, math, itertools, time
from sympy import Poly, symbols, GF
t = symbols('t')
def mu_table(k):
    out = np.zeros(3 ** k, dtype=np.int64)
    for idx, low in enumerate(itertools.product(range(3), repeat=k)):
        coeffs = list(low[::-1])            # itertools: first coordinate varies slowest; we want index = sum c_i 3^i with c_0 fastest
        c = [ (idx // 3 ** i) % 3 for i in range(k) ] + [1]
        f = Poly(list(reversed(c)), t, domain=GF(3))
        _, fac = f.factor_list()
        out[idx] = 0 if any(e > 1 for _, e in fac) else (-1) ** len(fac)
    return out
def run(k):
    t0 = time.time()
    n = 3 ** k
    mu = mu_table(k)
    A = np.zeros((n, k + 1), dtype=np.int64)
    idx = np.arange(n)
    for i in range(k): A[:, i] = (idx // 3 ** i) % 3
    A[:, k] = 1
    code = np.zeros((n, n), dtype=np.int64)
    for s in range(2 * k):                       # coefficient of t^s in a*d
        cs = np.zeros((n, n), dtype=np.int64)
        for i in range(max(0, s - k), min(k, s) + 1):
            cs += A[:, None, i] * A[None, :, s - i]
        code += (cs % 3) * 3 ** s
    code = code.ravel()
    w = (mu[:, None] * mu[None, :]).ravel()
    size = 3 ** (2 * k)
    U = np.bincount(code, weights=w, minlength=size)
    U2 = np.bincount(code, weights=np.abs(w), minlength=size)
    U1 = np.bincount(code, minlength=size).astype(float)
    F = np.arange(size)
    res = []
    for name, shift in (("h=1", np.where(F % 3 != 0, F - 1, F + 2)), ("h=t", np.where((F // 3) % 3 != 0, F - 3, F + 6))):
        M = float(np.dot(U, U[shift])); N = float(np.dot(U2, U2[shift])); Nall = float(np.dot(U1, U1[shift]))
        res.append("%s: M=%+d N=%d M/N=%+.4f 1/sqrt(N)=%.4f (all solutions %d)" % (name, M, N, M / N, 1 / math.sqrt(N), Nall))
    print("k=%d (variables: %d each):  %s   [%.0fs]" % (k, n, " ;  ".join(res), time.time() - t0), flush=True)
for k in (3, 4, 5, 6, 7):
    run(k)
