"""Round 10, test A: 'machines' that output the primes in order really exist.
 (1) Conway's PRIMEGAME: 14 fractions, start at 2, repeatedly multiply by the first fraction that gives an integer.
     The pure powers of 2 that appear are 2^2, 2^3, 2^5, 2^7, ... (exponents = primes in order).
 (2) Prime-representing constant f1 = 2.9200509773...:  f_{n+1} = floor(f_n) * (f_n - floor(f_n) + 1),  floor(f_n) = p_n.
     Truncation test: keep only D decimal digits of f1 and see how far the output stays correct, and how 'prime-rich' it is afterwards.
 (3) Robinson's identity: a + b = c  <=>  (a c + 1)(b c + 1) = c^2 (a b + 1) + 1   (c != 0): addition from multiplication and +1."""
from fractions import Fraction
import math
FR = [(17,91),(78,85),(19,51),(23,38),(29,33),(77,29),(95,23),(77,19),(1,17),(11,13),(13,11),(15,14),(15,2),(55,1)]
n = 2; steps = 0; out = []
while len(out) < 9:
    for a, b in FR:
        if n * a % b == 0:
            n = n * a // b; break
    steps += 1
    if n & (n - 1) == 0:
        out.append((n.bit_length() - 1, steps))
print("(1) PRIMEGAME: exponents of the powers of 2, with the step at which they appear:", out)

def primes_upto(N):
    s = bytearray([1]) * (N + 1); s[0:2] = b"\0\0"
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(N + 1) if s[i]]
P = primes_upto(4000)
isp = set(primes_upto(10**7))
f1 = Fraction(0); prod = 1
for p in P[:400]:
    f1 += Fraction(p - 1, prod); prod *= p
print("(2) f1 = %.15f" % float(f1))
def run(f, K):
    seq = []
    for _ in range(K):
        a = f.numerator // f.denominator
        seq.append(a); f = a * (f - a + 1)
    return seq
seq = run(f1, 60)
print("    exact constant: first 60 outputs are the first 60 primes:", seq == P[:60])
print("    digits kept | correct primes before the first error | of the next 30 outputs (all < 10^7): how many are prime | expected for random integers of that size")
for D in (5, 10, 20, 40, 80):
    ft = Fraction(int(f1 * 10 ** D), 10 ** D)
    s = run(ft, 400)
    k = next(i for i in range(len(s)) if s[i] != P[i])
    tail = [a for a in s[k:k + 30] if 2 < a < 10**7]
    hits = sum(1 for a in tail if a in isp)
    exp = sum(1 / math.log(a) for a in tail)
    theta = sum(math.log(p) for p in P[:k]) / math.log(10)
    print("    %3d | %3d (p_k = %d; log10 of the product of these primes = %.1f) | %d of %d | %.1f" % (D, k, P[k - 1], theta, hits, len(tail), exp))

bad = 0; cnt = 0
for a in range(0, 40):
    for b in range(0, 40):
        for c in range(1, 81):
            cnt += 1
            if ((a + b == c) != ((a * c + 1) * (b * c + 1) == c * c * (a * b + 1) + 1)): bad += 1
print("(3) Robinson identity checked on %d triples, failures: %d" % (cnt, bad))
