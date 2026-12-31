"""Check the norm estimates and examples in Sections 6, 11 and 13.

Python 3.10+ and SymPy. Run: python check_collatz_determinant.py
All arithmetic except the printed logarithmic ratios is exact.
These checks exercise the identities and examples, not the limit arguments.
"""
from itertools import combinations
from math import gcd, log

from sympy import Poly, QQ, Rational, symbols

T = symbols("T")


def check(condition, *info):
    if not condition:
        raise AssertionError(info)


def data(L, S, d, primitive=False):
    """Return A, Delta, N, G from a given normalized deficit vector."""
    A = [i*S//L - d[i] for i in range(L)] + [S]
    check(A[0] == 0 and min(d) >= 0 and len(d) == L, L, S)
    check(all(y > x for x, y in zip(A, A[1:])), L, S, d)
    if primitive:
        a = [y-x for x, y in zip(A, A[1:])]
        check(all(a != a[h:] + a[:h] for h in range(1, L)
                  if L % h == 0 and S*h % L == 0), "shorter period", L, S)
    N = 0
    for x in A[:-1]:
        N = 3*N + (1 << x)
    delta = (1 << S) - 3**L
    check(delta > 0 and S < 2*L, L, S)
    return A, delta, N, gcd(delta, N)


def nearest(i, m, L):
    return (2*i*m + L)//(2*L)


def rotation_test(L, S, d, h, m, A, delta, G):
    """Construct the determinant in Section 6 as a resultant, clearing T powers."""
    def prefix(i):
        a, b = divmod(i, L)
        return A[b] + a*S
    coeff = {}
    errors = []
    for j in range(L):
        c = 2**A[j] - Rational(2)**(h*S//L+prefix(j-h))
        if c:
            v = nearest(j, m, L)
            coeff[m-v] = coeff.get(m-v, 0) + c / Rational(3)**j
            errors.append(abs(m*j-v*L))
    P = Poly.from_dict({(i,): c for i, c in coeff.items()}, T, domain=QQ)
    U = Poly(T**m - Rational(2**S, 3**L), T, domain=QQ)
    cleared_norm = U.resultant(P)
    # P = T^m F, so its norm includes the extra factor Q^m.
    norm = cleared_norm / Rational(2**S, 3**L)**m
    check(norm and int(norm.p) % G == 0, "norm", L, S, d, h, m)
    # Exponentiate the height bound in Section 6 after multiplying by L.
    bound = (2*len(errors)*2**(max(d)+2))**(m*L) * 2**(2*S*max(errors))
    check(abs(int(norm.p))**L <= bound, "height", L, S, d, h, m)
    check(delta % G == 0, "denominator")


def small():
    pairs = profiles = nontrivial = determinants = 0
    for L in range(3, 11):
        for S in range(L+1, 2*L):
            if 2**S <= 3**L or gcd(L, S) != 1:
                continue
            pairs += 1
            B = [i*S//L for i in range(L)]
            for cuts in combinations(range(1, S), L-1):
                d = [b-x for b, x in zip(B, (0,)+cuts)]
                if min(d) < 0:
                    continue
                A, delta, N, G = data(L, S, d)
                profiles += 1
                nontrivial += G > 1
                if G == 1 and profiles % 31:
                    continue
                for h, m in {(pow(S, -1, L), 1), (1+N % (L-1), L-1),
                             (L-1, L//2)}:
                    rotation_test(L, S, d, h, m, A, delta, G)
                    determinants += 1
    print(f"{pairs} coprime pairs, {profiles} normalized profiles, "
          f"{nontrivial} with cancellation, {determinants} norm checks")


def barrier():
    tests = 0
    for L in (16, 17, 31, 32, 33, 63, 64, 65, 100, 127, 256, 509):
        e = [int(0 < r <= L//2 and not r & (r-1)) for r in range(L)]
        # mu = m times the inverse of S. This permutes the nonzero residues.
        for eta in range(1, L):
            support = [r for r in range(L)
                       if e[r] != e[(r-eta) % L] + int(r < eta)]
            for mu in range(1, L):
                check(any(100*min(r*mu % L, -r*mu % L) >= L for r in support),
                      "short multiplier", L, eta, mu)
                tests += 1
    print(f"{tests} rank-shift and multiplier pairs checked")


def degree(L, S, d, m, expected, primitive=True):
    """Compute the rational polynomial gcd and verify J divides G directly."""
    D = gcd(L, S)
    ell, s = L//D, S//D
    A, delta, N, G = data(L, S, d, primitive)
    n = D*m
    coeff = {}
    for j, height in enumerate(d):
        if height:
            power = n - nearest(j, m, ell)
            value = Rational(2*(2**(A[j]+height)-2**A[j]), 3**j)
            coeff[power] = coeff.get(power, 0) + value
    F = Poly.from_dict({(i,): c for i, c in coeff.items()}, T, domain=QQ)
    U = Poly(T**n - Rational(2**S, 3**L), T, domain=QQ)
    P = F.gcd(U).monic()
    J = abs(int(P.eval(1).p))
    W = delta//(2**s - 3**ell)
    check(P.degree() == expected and P.degree() % m == 0,
          "degree", L, S, m, P.degree(), expected)
    check(G % J == W % J == 0, "gcd divisor", L, S)
    return delta, G, J


def examples():
    print("D=4, retained log fraction, and remaining canceled factor G/J")
    print("ell     k=2              k=3              k=14")
    for ell in (16, 32, 64, 128, 256, 512, 1024, 2048):
        s = (3**ell).bit_length() | 1
        L, S, j = 4*ell, 4*s, ell//2
        A, B = 2**s, 3**ell
        C = 2**((s+1)//2)*3**j
        check(C*C == 2*A*B, "square")
        vectors = [[0]*L for _ in range(3)]
        for i in (2, ell+2):
            vectors[0][i] = 1
        for i in (j, ell, ell+j):
            vectors[1][i] = 1
        vectors[2][2*ell] = vectors[2][3*ell] = 1
        for a, row in enumerate(((1,2,0,0), (0,1,1,2), (1,1,1,2), (0,1,1,2))):
            vectors[2][a*ell+j:a*ell+j+4] = row
        line = []
        for d, k, f, exact in zip(vectors, (2,3,14), (2,2,4),
                                  (A+B, A+B+C, (A+B)*(A+B+C))):
            check(sum(bool(z) for z in d) == k, "count")
            # m=2 suffices to test the exact common factor for these offsets.
            delta, G, J = degree(L, S, d, 2, f)
            check(J == exact, "factor", ell, k)
            line.append(f"{log(delta//G)/log(delta):.8f} ({G//J})")
        print(f"{ell:4}", "  ".join(x.ljust(15) for x in line))
    for D, p in ((2,2), (3,3), (4,2), (5,5), (8,2), (9,3), (25,5)):
        ell, s = 31, 50
        d = [0]*(D*ell)
        for a in range(D//p):
            d[a*ell+2] = 1
        degree(D*ell, D*s, d, 2, 2*(D//p-1))
    for ell in range(6, 101):
        d = [0]*(2*ell)
        d[2:5], d[ell+2:ell+5] = [0,1,2], [1,1,2]
        s = 2*ell-1
        G = data(2*ell, 2*s, d, True)[-1]
        check(G % (2**s-3**ell) == 0, "principal", ell)
    print("Prime-power masks and the rational limiting slope examples passed.")


if __name__ == "__main__":
    barrier()
    examples()
    small()

