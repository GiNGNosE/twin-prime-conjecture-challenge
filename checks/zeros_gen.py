# compute imaginary parts of the first K zeta zeros (mpmath) and cache them
import sys, time, mpmath, json
from multiprocessing import Pool
K = int(sys.argv[1])
def z(n):
    mpmath.mp.dps = 15
    return float(mpmath.zetazero(n).imag)
if __name__ == "__main__":
    t0 = time.time()
    with Pool(2) as p:
        g = p.map(z, range(1, K + 1), chunksize=10)
    json.dump(g, open("zeros.json", "w"))
    print(K, "zeros, last", g[-1], "time %.0fs" % (time.time() - t0))
