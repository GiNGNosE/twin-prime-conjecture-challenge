"""Round 9, test A: 'additive decompositions whose COUNT detects primes' (Euler / genus theory).
 (a) n = 1 (mod 4): n prime  <=>  exactly one representation n = a^2+b^2 with 0<=a<=b, and gcd(a,b)=1.
 (b) n = 3 (mod 8): n prime  <=>  exactly one representation n = c^2+2d^2 with c,d>=0, and gcd(c,d)=1.
 (c) twin primes p = 1 (mod 8)  <=>  points (a,b,c,d) with c^2+2d^2-a^2-b^2 = 2, both representations unique+primitive.
 (d) r_3(n) = 24 (mod 48)  <=>  n prime, for squarefree n = 3,5 (mod 8).
 (e) the count is a divisor sum: #reps of n by x^2+y^2 (ordered, signed) = 4*sum_{d|n} chi_{-4}(d)."""
import numpy as np, math
N = 2_000_000
sieve = np.ones(N + 3, dtype=bool); sieve[:2] = False
for i in range(2, int((N + 3) ** 0.5) + 1):
    if sieve[i]: sieve[i * i::i] = False

def rep_counts(D):
    """cnt[n] = #{(a,b): a^2 + D b^2 = n, a,b>=0, (a<=b if D==1)}, prim[n] = same with gcd(a,b)=1"""
    cnt = np.zeros(N + 3, dtype=np.int32); prim = np.zeros(N + 3, dtype=np.int32)
    bmax = int(math.isqrt((N + 2) // D))
    for b in range(0, bmax + 1):
        amax = int(math.isqrt(N + 2 - D * b * b))
        a = np.arange(0, (min(amax, b) if D == 1 else amax) + 1, dtype=np.int64)
        v = a * a + D * b * b
        np.add.at(cnt, v, 1)
        g = np.gcd(a, b)
        np.add.at(prim, v[g == 1], 1)
    return cnt, prim

c1, p1 = rep_counts(1)
c2, p2 = rep_counts(2)
n = np.arange(N + 3)
A = (n % 4 == 1) & (n > 1) & (n <= N)
crit1 = (c1 == 1) & (p1 == 1)
print("(a) n=1 mod 4, n<=%d: primes %d, criterion true %d, mismatches %d" %
      (N, int((sieve & A).sum()), int((crit1 & A).sum()), int(((crit1 != sieve) & A).sum())))
B = (n % 8 == 3) & (n <= N + 2)
crit2 = (c2 == 1) & (p2 == 1)
print("(b) n=3 mod 8: primes %d, criterion true %d, mismatches %d" %
      (int((sieve & B).sum()), int((crit2 & B).sum()), int(((crit2 != sieve) & B).sum())))
p = n[:N + 1]
tw = sieve[:N + 1] & sieve[2:N + 3] & (p % 8 == 1)
geo = crit1[:N + 1] & crit2[2:N + 3] & (p % 8 == 1)
print("(c) twin primes p=1 mod 8 up to %d: %d ; points on the quadric with both representations unique: %d ; mismatches %d"
      % (N, int(tw.sum()), int(geo.sum()), int((tw != geo).sum())))
ex = p[tw][:4]
for q in ex:
    q = int(q)
    a = [(x, int(math.isqrt(q - x * x))) for x in range(0, int(math.isqrt(q // 2)) + 1) if math.isqrt(q - x * x) ** 2 == q - x * x]
    c = [(int(math.isqrt(q + 2 - 2 * d * d)), d) for d in range(0, int(math.isqrt((q + 2) // 2)) + 1) if math.isqrt(q + 2 - 2 * d * d) ** 2 == q + 2 - 2 * d * d]
    print("    p=%d = a^2+b^2 with (a,b) in %s ; p+2=%d = c^2+2d^2 with (c,d) in %s" % (q, a, q + 2, c))
# composite comparison
for q in (65, 85, 51, 123):
    a = [(x, int(math.isqrt(q - x * x))) for x in range(0, int(math.isqrt(q // 2)) + 1) if math.isqrt(q - x * x) ** 2 == q - x * x]
    c = [(int(math.isqrt(q - 2 * d * d)), d) for d in range(0, int(math.isqrt(q // 2)) + 1) if q - 2 * d * d >= 0 and math.isqrt(q - 2 * d * d) ** 2 == q - 2 * d * d]
    print("    composite %d: a^2+b^2: %s ; c^2+2d^2: %s" % (q, a, c))

# (d) r_3 mod 48
M = 300_000
sq = np.zeros(M + 1, dtype=np.int64)
r = int(math.isqrt(M))
sq[0] = 1
for x in range(1, r + 1): sq[x * x] = 2
r2 = np.zeros(M + 1, dtype=np.int64)
for x in range(0, r + 1):
    w = 1 if x == 0 else 2
    r2[x * x:] += w * sq[:M + 1 - x * x]
r3 = np.zeros(M + 1, dtype=np.int64)
for x in range(0, r + 1):
    w = 1 if x == 0 else 2
    r3[x * x:] += w * r2[:M + 1 - x * x]
mu2 = np.ones(M + 1, dtype=bool)
for q in range(2, r + 1): mu2[q * q::q * q] = False
m = np.arange(M + 1)
S = mu2 & ((m % 8 == 3) | (m % 8 == 5)) & (m > 3)
critd = (r3 % 48 == 24)
print("(d) squarefree n=3,5 mod 8, 3<n<=%d: primes %d, r3=24 mod 48: %d, mismatches %d" %
      (M, int((sieve[:M + 1] & S).sum()), int((critd & S).sum()), int(((critd != sieve[:M + 1]) & S).sum())))
print("    examples r3(11)=%d r3(19)=%d r3(35)=%d r3(13)=%d r3(37)=%d r3(85)=%d" % (r3[11], r3[19], r3[35], r3[13], r3[37], r3[85]))
# (e) divisor-sum identity
chi = np.array([0, 1, 0, -1], dtype=np.int64)
ds = np.zeros(M + 1, dtype=np.int64)
for d in range(1, M + 1):
    if chi[d % 4]: ds[d::d] += chi[d % 4]
print("(e) r2(n) = 4*sum_{d|n} chi_-4(d) for all 1<=n<=%d:" % M, bool((r2[1:] == 4 * ds[1:]).all()))
