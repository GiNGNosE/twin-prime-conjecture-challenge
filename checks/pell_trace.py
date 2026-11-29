"""Round 11, experiment 3.  The pair (m-1, m+1) as one object.
 (a) c(m) := lambda(m-1) lambda(m+1) = lambda(m^2-1) is invariant under the Chebyshev maps:  c(T_j(m)) = c(m)
     (because T_j(m)^2 - 1 = (m^2-1) U_{j-1}(m)^2, the Pell identity).
 (b) m^2-1 = D Y^2 (D squarefree): c(m) = mu(D); 4(m^2-1) is the discriminant of the SL_2(Z) classes of trace 2m.
 (c) genus theory: for even m with m^2-1 squarefree, the 2-rank of the narrow class group of Q(sqrt(m^2-1)) equals omega(m^2-1);
     so (m-1, m+1) is a twin prime pair  <=>  that 2-rank equals 2 (the smallest value in the family)."""
from sympy import factorint, isprime
import cypari
pari = cypari.pari
def lam(n): return (-1) ** sum(factorint(n).values())
def cheb(j, m):
    a, b = 1, m
    for _ in range(j - 1): a, b = b, 2 * m * b - a
    return b
bad = 0; cnt = 0
for m in range(3, 400):
    c = lam(m - 1) * lam(m + 1)
    for j in (2, 3):
        t = cheb(j, m); cnt += 1
        if lam(t - 1) * lam(t + 1) != c: bad += 1
print("(a) c(T_j(m)) = c(m): %d checks (m<400, j=2,3), failures %d" % (cnt, bad))
bad = 0; cnt = 0; tw = 0; rank2 = 0; v2 = {}
for m in range(4, 1500, 2):
    n = m * m - 1
    f = factorint(n)
    if any(e > 1 for e in f.values()): continue
    cnt += 1
    cyc = pari("bnfnarrow(bnfinit(x^2-%d,1)).cyc" % n)
    r2 = sum(1 for c in cyc if int(c) % 2 == 0)
    if r2 != len(f): bad += 1
    istw = isprime(m - 1) and isprime(m + 1)
    tw += istw; rank2 += (r2 == 2)
    if istw:
        h = 1
        for c in cyc: h *= int(c)
        v = 0
        while h % 2 == 0: h //= 2; v += 1
        v2[v] = v2.get(v, 0) + 1
print("(c) even m<1500 with m^2-1 squarefree: %d fields; 2-rank of the narrow class group = omega(m^2-1) in all but %d; twin pairs %d, fields with 2-rank 2: %d"
      % (cnt, bad, tw, rank2))
print("    2-adic valuation of the narrow class number over the twin pairs:", dict(sorted(v2.items())))
