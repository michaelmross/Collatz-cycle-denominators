"""Check the identities for a prescribed placement in Section 9.

Run with Python 3.10 or later without -O
    python check_single_placement.py

The tests check identities in Section 9. They do not assume or
verify the asymptotic separation, cost or arc-length hypotheses.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd, prod


def residue(y, mod):
    return y.numerator*pow(y.denominator, -1, mod) % mod


def lifts():
    signed = profiles = placements = 0
    for L in range(3, 11):
        for S in range((3**L).bit_length(), 2*L):
            if gcd(S, L) != 1:
                continue
            h = pow(S, -1, L)
            delta = 2**S-3**L
            x = pow(2, S*h//L, delta)*pow(3, -h, delta) % delta
            B = [j*S//L for j in range(L)]

            def chi(E, z):
                assert (S*z-E) % L == 0
                return Q(2)**((S*z-E)//L)*Q(3)**(-z)

            for E in range(-2*L, 2*L+1):
                for wrap in range(-2, 3):
                    z = (h*E) % L + wrap*L
                    assert residue(chi(E, z), delta) == pow(x, E, delta)
                    signed += 1

            # Put each consecutive run of deficient times in one block.
            # Retain the original blocks through every admissible shift.
            for cuts in combinations(range(1, S), L-1):
                e = [b-a for b, a in zip(B, (0,)+cuts)]
                if min(e) < 0:
                    continue
                profiles += 1
                blocks = []
                for j in range(L):
                    if e[j]:
                        if not e[j-1]:
                            blocks.append([])
                        blocks[-1].append(j)
                for u in range(L):
                    A = [B[j]-e[(j-u*h) % L] for j in range(L)] + [S]
                    if A[0] or any(a >= b for a, b in zip(A, A[1:])):
                        continue
                    placements += 1
                    N = sum(3**(L-1-j)*2**A[j] for j in range(L))
                    V = 0
                    for block in blocks:
                        i = block[len(block)//2]
                        anchor = (i*S+u) % L
                        c = sum(2*(1-Q(2)**(-e[j])) *
                                chi((j*S+u) % L-anchor, j-i) for j in block)
                        assert c > 0
                        V += residue(c, delta)*pow(x, anchor, delta)
                    F = (1-(1-x)*V) % delta
                    assert (F*3**(L-1)-2*(1-x)*N) % delta == 0
                    assert gcd(delta, F) == gcd(delta, N)
    print("Signed lifts, profiles, admissible placements", signed, profiles, placements)


def labels(l, v, d):
    return [(j,)+p for p in product(range(d+1), repeat=l) if sum(p) <= d
            for j in range(v+1)]


def classes(points, direction):
    # Enumerate canonical representatives even for nonprimitive steps.
    a = next(i for i, y in enumerate(direction) if y)
    seen = set()
    for p in points:
        b = p[a]//direction[a]
        seen.add(tuple(y-b*z for y, z in zip(p, direction)))
    return len(seen)


def formula(d, l, v, direction):
    pos = sum(max(r, 0) for r in direction[1:])
    neg = sum(max(-r, 0) for r in direction[1:])
    b = max(pos, neg)
    edges = max(0, v+1-abs(direction[0]))*comb(d-b+l, l) if b <= d else 0
    return (v+1)*comb(d+l, l)-edges


def check_counts():
    tests = 0
    for s in range(2, 5):
        for d in range(1, 5):
            inputs = labels(s, d, d)
            outputs = labels(s-1, 2*d, d)
            for r in product(range(-2, 3), repeat=s):
                if not any(r):
                    continue
                I = classes(inputs, r+(0,))
                J = classes(outputs, r)
                assert I == formula(d, s, d, r+(0,))
                assert J == formula(d, s-1, 2*d, r)
                assert J*(d+s) <= 2*s*I
                tests += 1
    print("Pairs of input and output class counts", tests)


def check_elimination():
    # Evaluate the two identities at grid points, including X = 1.
    tests = 0
    for s in (2, 3):
        lam = [Q(3, 2), Q(7, 12)][:s-1] + [Q(1)]
        for X, *A in product(range(-2, 3), repeat=s+1):
            V = sum(a*c for a, c in zip(A, lam))
            F = 1-(1-X)*V
            r = (1-X)*A[-1]
            t = 1-(1-X)*(V-A[-1])
            assert r-t == -F
            for d in range(1, 4):
                for v, *p in labels(s, d, d):
                    b = p[-1]
                    prefix = X**v*prod(a**u for a, u in zip(A[:-1], p[:-1]))
                    B = prefix*A[-1]**b
                    R0 = prefix*(1-X)**(d-b)*t**b
                    P0 = -prefix*(1-X)**(d-b)*sum(
                        r**i*t**(b-1-i) for i in range(b))
                    P = V**d*P0+B*sum((1-F)**i for i in range(d))
                    assert (1-X)**d*B == F*P0+R0
                    assert B == F*P+V**d*R0
                    tests += 1
    print("Monomial elimination checks", tests)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    lifts()
    check_counts()
    check_elimination()
