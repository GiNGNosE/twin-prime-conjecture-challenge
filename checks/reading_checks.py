"""Checks for the sections read in round 10 (parity manuscript 02, 04, 06; companion Lemma 2.9, 7.4).
 (a) Linnik's counting lemma used in the mean-value recursion: for z' in (Z/r^k)^k with distinct residues mod r,
     the number of z' with  sum z'_i^j = s_j (mod r^j), 1<=j<=k,  is at most k! r^{k(k-1)/2}.
 (b) Block sieve: polynomials V <= 1[no bad condition] <= U, coefficients in {-1,0,1}, level <= z^{4h+2}.
 (c) Buchstab identity behind Lemma 7.4:  D_gamma(w) = omega(w/gamma)/gamma on 2 <= w/gamma <= 3, and
     int_b^{1/2} D_a(1-a) da/a = D_b(1) - 1  (checked for b in [1/3,1/2) and b in [1/4,1/3) with the closed forms).
 (d) Slot-deletion identity a(v) = sum_{p in Q0, p|v} a^-(v/p) (ordered tuples with repetition).
 (e) Group mass identity  sum_r q^{omega(r)-1} omega(r) / (V r) = Z'(q)/V,  Z(q) = prod (1 + q/(p-1))."""
import itertools, math
from fractions import Fraction
from collections import Counter

# (a)
def linnik(k, r):
    mod = [r ** j for j in range(1, k + 1)]
    N = r ** k
    counts = Counter()
    for z in itertools.product(range(N), repeat=k):
        if len(set(x % r for x in z)) < k: continue
        key = tuple(sum(pow(x, j, mod[j - 1]) for x in z) % mod[j - 1] for j in range(1, k + 1))
        counts[key] += 1
    return max(counts.values()), math.factorial(k) * r ** (k * (k - 1) // 2)
for k, r in ((2, 3), (2, 5), (2, 7), (3, 5)):
    mx, bound = linnik(k, r)
    print("(a) k=%d r=%d: max number of solutions %d, bound k! r^{k(k-1)/2} = %d" % (k, r, mx, bound))

# (b)
def block_sieve(z, h):
    primes = [p for p in range(2, z + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
    blocks = []; j = 0
    while True:
        lo, hi = z ** (2.0 ** (-j - 1)), z ** (2.0 ** (-j))
        B = [p for p in primes if lo < p <= hi]
        if hi < 2: break
        blocks.append(B); j += 1
    def evalUV(n):
        ts = [sum(1 for p in B if n % p == 0) for B in blocks]
        Us = []; Es = []
        for j, t in enumerate(ts):
            hj = (j + 1) * h
            Us.append(sum((-1) ** a * math.comb(t, a) for a in range(hj + 1)))
            Es.append(math.comb(t, hj + 1))
        U = math.prod(Us)
        corr = sum(Es[j] * math.prod(Us[k] for k in range(len(Us)) if k != j) for j in range(len(Us)))
        return U, U - corr, all(t == 0 for t in ts)
    bad = 0; over = 0
    for n in range(1, 200001):
        U, V, ok = evalUV(n)
        if not (V <= (1 if ok else 0) <= U and U >= 0): bad += 1
        over += U - (1 if ok else 0)
    # largest monomial of U: product of the h_j largest primes of each block
    lev = 1
    for j, B in enumerate(blocks):
        for p in sorted(B)[-(j + 1) * h:]: lev *= p
    return bad, over, lev <= z ** (4 * h + 2), [len(B) for B in blocks]
for z, h in ((30, 2), (100, 2), (50, 4)):
    bad, over, levok, sizes = block_sieve(z, h)
    print("(b) z=%d h=%d blocks %s: sandwich failures for n<=200000: %d ; total overcount U-1: %d ; level bound holds: %s" % (z, h, sizes, bad, over, levok))

# (c)
def integrate(f, a, b, n=20000):
    hstep = (b - a) / n
    return sum(f(a + (i + 0.5) * hstep) for i in range(n)) * hstep
def omega(u):   # Buchstab function on [1,4]
    if u <= 2: return 1 / u
    if u <= 3: return (1 + math.log(u - 1)) / u
    return (1 + math.log(2) + integrate(lambda v: (1 + math.log(v - 2)) / (v - 1), 3, u, 4000)) / u
def D(gamma, w):   # direct definition, terms l = 1, 2, 3
    val = 1 / w
    if w >= 2 * gamma:
        val += 0.5 * integrate(lambda t: 1 / (t * (w - t)), gamma, w - gamma, 4000)
    if w >= 3 * gamma:
        def inner(t1):
            return integrate(lambda t2: 1 / (t2 * (w - t1 - t2)), gamma, w - gamma - t1, 400) / t1 if w - gamma - t1 > gamma else 0.0
        val += integrate(inner, gamma, w - 2 * gamma, 400) / 6
    return val
for g, w in ((0.3, 0.7), (0.25, 0.7), (0.2, 0.55), (0.3, 0.95)):
    print("(c) D_%.2f(%.2f) = %.5f ; omega(w/gamma)/gamma = %.5f" % (g, w, D(g, w), omega(w / g) / g))
for b in (0.4, 0.3, 0.27):
    lhs = integrate(lambda a: omega((1 - a) / a) / a / a, b, 0.5, 20000)
    print("    b=%.2f: int_b^{1/2} D_a(1-a) da/a = %.5f ; D_b(1) - 1 = %.5f" % (b, lhs, omega(1 / b) / b - 1))

# (d)
Q0 = [2, 3, 5]; Q1 = [7, 11]; r0 = 2
def a_full(slots0, slots1):
    c = Counter()
    for t0 in itertools.product(Q0, repeat=slots0):
        for t1 in itertools.product(Q1, repeat=slots1):
            c[math.prod(t0) * math.prod(t1)] += 1
    return c
full = a_full(r0, r0); minus = a_full(r0 - 1, r0)
norm = math.factorial(r0) ** 2
ok = all(Fraction(full[v], norm) == sum(Fraction(minus[v // p], norm) for p in Q0 if v % p == 0) for v in full)
ok2 = all(Fraction(full[v], norm) == math.prod(Fraction(1, math.factorial(e)) for e in [sum(1 for _ in range(10) if v % (p ** (_ + 1)) == 0) for p in Q0 + Q1]) for v in full)
print("(d) slot-deletion identity on %d integers: %s ; a(v) = prod 1/e_p!: %s" % (len(full), ok, ok2))

# (e)
G = [101, 103, 107, 109]; q = Fraction(1, 2)
V = sum(Fraction(1, p) for p in G)
Zp = sum(Fraction(1, p - 1) * math.prod(1 + q / (pp - 1) for pp in G if pp != p) for p in G)   # Z'(q)
lhs = Fraction(0)
for S in range(1, 2 ** len(G)):
    ps = [G[i] for i in range(len(G)) if S >> i & 1]
    lhs += q ** (len(ps) - 1) * len(ps) * math.prod(Fraction(1, p - 1) for p in ps)      # sum over exponents >=1 of p^-k = 1/(p-1)
print("(e) group mass: sum = %.12f ; Z'(q)/V = %.12f ; equal: %s" % (float(lhs / V), float(Zp / V), lhs == Zp))
