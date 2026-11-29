"""Round 15: the explicit fake world for Type I level 1/2 and Type II range [theta, 1/2].
 M3(theta) = density (in units of the density of primes) of products of three primes, each below x^theta:
     M3(theta) = integral over 1/3 <= c < theta, (1-c)/2 <= b <= c of  db dc / (b c (1-b-c)).
 Fake world: remove these numbers, put their weight on products p1*q (p1 < x^theta) so that every Type I sum is unchanged,
 and multiply the weight of primes by 1 - 2*M3(theta).   Threshold: M3(theta*) = 1/2."""
import numpy as np
from scipy import integrate, optimize
def M3(th):
    f = lambda b, c: 1.0 / (b * c * (1 - b - c))
    v, e = integrate.dblquad(f, 1 / 3, th, lambda c: (1 - c) / 2, lambda c: c, epsabs=1e-10)
    return v
for th in (0.34, 0.36, 0.38, 0.40, 0.42, 0.44, 0.45, 0.46, 0.48, 0.499):
    print("theta = %.3f: M3 = %.4f, 1 - 2 M3 = %+.4f" % (th, M3(th), 1 - 2 * M3(th)))
ths = optimize.brentq(lambda t: M3(t) - 0.5, 0.36, 0.499)
print("threshold theta* with M3 = 1/2: %.5f  (window [x^%.4f, x^0.5], width %.4f)" % (ths, ths, 0.5 - ths))
