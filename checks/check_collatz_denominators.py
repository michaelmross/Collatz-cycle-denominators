"""Check the extremal words and numerical inequalities in Sections 2-4.

Run with Python 3.8 or newer: python check_collatz_denominators.py 13
The optional argument is the largest length, inclusive. Runtime grows
exponentially. Every positive composition in the stated slope range is
tested with integers, including repetitions. A separate 70-digit decimal
calculation checks the bounds in Section 4.
"""

from argparse import ArgumentParser
from decimal import Decimal, localcontext
from itertools import combinations
from math import comb, gcd


def numerator(prefix):
    """Compute Delta*y_0 from (A_0,...,A_L) by Horner's rule."""
    value = 0
    for exponent in prefix[:-1]:
        value = 3 * value + (1 << exponent)
    return value


def rotations(prefix):
    """Return the distinct rotations as tuples of exponents."""
    word = tuple(b - a for a, b in zip(prefix, prefix[1:]))
    return {word[i:] + word[:i] for i in range(len(word))}


def check_pair(L, S):
    delta = (1 << S) - 3**L
    D = gcd(L, S)
    ell, s = L // D, S // D
    small_delta = (1 << s) - 3**ell
    B = [j * S // L for j in range(L + 1)]
    top = numerator(B)  # Delta*H
    if delta // gcd(top, delta) != small_delta:
        raise AssertionError(("denominator at H", L, S))

    # A unit deficit can start only after a step of size two. Moving it
    # by ell places gives a rotation, so use the last copy of each offset.
    losses = {}
    nontrivial = 0
    for j in range(1, ell):
        if B[j] - B[j - 1] != 2:
            continue
        k = L - ell + j
        losses[k] = 3 ** (L - 1 - k) * (1 << (B[k] - 1))
        A = B.copy()
        A[k] -= 1
        N = numerator(A)
        G = gcd(N, delta)
        if top - N != losses[k] or small_delta % G:
            raise AssertionError(("single deficit", L, S, j))
        if G == 1:
            continue
        nontrivial += 1
        # u*ell + v*s = 1. Negative powers use modular inverses.
        v = pow(s, -1, ell)
        u = (1 - v * s) // ell
        z = pow(2, u, G) * pow(3, v, G) % G
        r = j * s % ell
        if (pow(z, ell, G) != 2 % G or pow(z, s, G) != 3 % G
                or (z - 1 - D * pow(z, r + 1, G)) % G):
            raise AssertionError(("congruence", L, S, j, G))

    k = min(losses, key=losses.get)
    second = top - losses[k]
    runner = B.copy()
    runner[k] -= 1
    expected = {top: rotations(B), second: rotations(runner)}
    if len(expected[top]) != ell or len(expected[second]) != L:
        raise AssertionError(("least period", L, S))

    # Enumerate independently of the mechanical word. Propagate the exact
    # numerator around the cycle to compare its minimum over all rotations.
    seen = {top: set(), second: set()}
    count = 0
    for cuts in combinations(range(1, S), L - 1):
        A = (0,) + cuts + (S,)
        start = value = low = numerator(A)
        for i in range(L):
            value = (3 * value + delta) >> (A[i + 1] - A[i])
            if value < low:
                low = value
        if value != start:
            raise AssertionError(("closure", L, S, A))
        if low >= second:
            if low not in seen:
                raise AssertionError(("unexpected minimum", L, S, A, low))
            seen[low].add(tuple(b - a for a, b in zip(A, A[1:])))
        count += 1
    if count != comb(S - 1, L - 1) or seen != expected:
        raise AssertionError(("extremal necklaces", L, S))
    return count, len(losses), nontrivial


def check_table():
    """Reproduce the numerical margins independently of word enumeration."""
    rows = ((1000, 7, 534), (500, 12, 1021), (200, 26, 466),
            (100, 45, 461), (50, 78, 455), (20, 160, 583),
            (10, 280, 532), (5, 490, 499), (1, 1800, 428))
    with localcontext() as ctx:
        ctx.prec = 70
        dec = Decimal
        X = dec(10) ** 8
        lo, hi = dec(3).ln() / dec(2).ln(), (3 + 1 / X).ln() / dec(2).ln()
        if not dec(84)/53 < lo < hi < dec("1.585"):
            raise AssertionError("slope range")
        if 53*hi-84 >= dec("0.0031"):
            raise AssertionError("phase displacement")
        grid = 2 ** dec("0.0031") / (106 * (1 - 2 ** (-dec(1)/53)))
        if grid * (1 + 1/(3*X))**52 >= dec("0.728"):
            raise AssertionError("grid mean")
        print("epsilon    exponent    margin at 1e8    derivative of B_0")
        for scaled, exponent, margin in rows:
            eps = dec(scaled) / 100000
            t = dec("3.5") * eps
            m = 1 - 4 * dec("0.728") * eps * dec("2.001")
            slope = dec(exponent) / dec(3).ln()
            H = 1 + slope * X.ln()
            if (H/(3*X)).exp() >= dec("1.001"):
                raise AssertionError("shift bound")
            A = (dec("0.75") * m * X / (H+1)).ln()
            j = (1 + t / (1 - 4 * t**dec("0.75"))).ln()
            coef = dec("0.585") * j + (dec("3.000001") * dec("0.728")
                   * eps * dec("1.001") / m * (1/t).ln())
            B = j + H * coef
            print(f"{eps:.5f} {exponent:10d} {A-B:16.9f} {slope*coef:16.9f}")
            if not (A-B > dec(margin)/1000 and slope*coef < dec("0.684")
                    and 1-slope/(H+1) > dec("0.945")):
                raise AssertionError(("margin or derivative", eps))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("max_length", type=int, nargs="?", default=12)
    args = parser.parse_args()
    if args.max_length < 3:
        parser.error("max_length must be at least 3")
    check_table()
    pairs = words = defects = nontrivial = 0
    for L in range(3, args.max_length + 1):
        for S in range(L + 1, 2 * L):
            if 2**S <= 3**L:
                continue
            n, d, g = check_pair(L, S)
            pairs += 1
            words += n
            defects += d
            nontrivial += g
    print(f"Passed through L = {args.max_length} for {pairs} (L, S) pairs "
          f"and {words:,} words.")
    print(f"Checked {defects} single-deficit offsets, including "
          f"{nontrivial} with G > 1.")


if __name__ == "__main__":
    main()
