"""Check the powers-of-two family in Sections 11-12.

Python 3.10 or newer. Install gmpy2 for speed on the default sweep.
Run python check_dyadic_collatz.py or use --all 200 --critical 1000
for a quick check. The displayed logarithmic ratios are approximations.
All gcds and tests, including the large witness, use integer arithmetic.
"""
from argparse import ArgumentParser
from math import gcd, log
from fractions import Fraction
try:
    from gmpy2 import mpz, invert, gcd as big_gcd
except ImportError:
    mpz = int
    big_gcd = gcd

    def invert(a, n):
        return pow(a, -1, n)


def F(k, x, modulus):
    total = z = x
    for _ in range(k-1):
        z = z*z % modulus
        total += z
    return (1-(1-x)*total) % modulus


def exact(L, S, power):
    delta = (mpz(1) << S) - power
    if delta == 1:
        return 1, 1
    h = pow(S, -1, L)
    x = ((mpz(1) << (S*h//L))*invert(mpz(3)**h, delta)) % delta
    return int(big_gcd(delta, F(L.bit_length()-1, x, delta))), delta


def direct(L, S):
    """Independent prefix computation with no modular rank inverse."""
    N = 0
    prev = -1
    for j in range(L):
        a, rank = divmod(j*S, L)
        if rank and rank <= L//2 and rank & (rank-1) == 0:
            a -= 1
        if a <= prev:
            raise AssertionError(("nonpositive exponent", L, S, j))
        N = 3*N+(1 << a)
        prev = a
    return gcd(N, (1 << S)-3**L)


class Stats:
    def __init__(self, name):
        self.name = name
        self.count = self.canceled = self.verified = self.record = 0
        self.rows, self.ratios = [], {}

    def add(self, L, S, G, delta, verified):
        self.count += 1
        self.verified += verified
        if G == 1:
            return
        self.canceled += 1
        ratio = log(G)/log(int(delta))
        if G > self.record:
            self.rows.append((L, S, G, ratio))
            self.record = G
        for threshold in (3, 100, 1000, 10000):
            if L >= threshold and ratio > self.ratios.get(threshold, (0,))[0]:
                self.ratios[threshold] = (ratio, L, S, G)

    def show(self):
        print(self.name)
        print("pairs, G>1, direct cross-checks:", self.count, self.canceled, self.verified)
        print("records in increasing (L,S) order: L S G log(G)/log(Delta)")
        for L, S, G, r in self.rows:
            print(L, S, G, f"{r:.10g}")
        for lo, (r, L, S, G) in self.ratios.items():
            print(f"largest displayed loss for L>={lo}: {r:.12g} at {L} {S}, G={G}")


def log_bounds(n, count=60):
    """Bound log n by a rational atanh series with a geometric tail."""
    t = Fraction(n-1, n+1)
    lower = 2*sum(t**(2*i+1)/(2*i+1) for i in range(count))
    return lower, lower+2*t**(2*count+1)/((2*count+1)*(1-t*t))


def check_five():
    for k in (65, 165, 265, 365, 465):
        z, n = 2, 5
        for _ in range(14):
            roots = [x for j in range(5) if F(k, x := z+j*n, 5*n) == 0]
            if len(roots) != 1 or roots[0] % 25 != 2:
                raise AssertionError(("lifting", k, n, roots))
            z, n = roots[0], n*5
            if pow(z, (4*n)//25, n) == 1 or pow(z, (2*n)//5, n) == 1:
                raise AssertionError(("order", k, n))
    L, S = 67455227608619764399, 106914006237272757693
    l2, u2 = log_bounds(2)
    l3, u3 = log_bounds(3)
    if not (S-1 < L*l3/u2 < L*u3/l2 < S and gcd(L,S) == 1):
        raise AssertionError("slope")
    h = pow(S, -1, L)
    n = 5**14
    x = (pow(2, S*h//L, n)*pow(3, -h, n)) % n
    if (pow(2,S,5*n)-pow(3,L,5*n)) % (5*n) != n or F(L.bit_length()-1,x,n):
        raise AssertionError("witness")
    print("Prime-power checks passed. Witness x =", x, "mod", n)


def main():
    ap = ArgumentParser()
    ap.add_argument("--all", type=int, default=2000,
                    help="all coprime pairs up to this length")
    ap.add_argument("--critical", type=int, default=32768,
                    help="only S=ceil(L log_2 3), when coprime, up to this length")
    ap.add_argument("--direct", type=int, default=128,
                    help="direct cross-check up to this length")
    args = ap.parse_args()
    check_five()
    broad = Stats(f"All coprime pairs through L={args.all}")
    close = Stats(f"First positive Delta, coprime, through L={args.critical}")
    p = mpz(9)
    for L in range(3, max(args.all, args.critical)+1):
        p *= 3
        first = p.bit_length()
        for S in range(first, 2*L if L <= args.all else min(first+1, 2*L)):
            if gcd(L, S) != 1:
                continue
            G, delta = exact(L, S, p)
            verified = L <= args.direct
            if verified and direct(L, S) != G:
                raise AssertionError(("gcd", L, S, G))
            if L <= args.all:
                broad.add(L, S, G, delta, verified)
            if S == first and L <= args.critical:
                close.add(L, S, G, delta, verified)
        if L == args.all:
            broad.show()
    close.show()


if __name__ == "__main__":
    main()
