"""Check the arithmetic of rotations and translations in Sections 6-8.

Run with Python 3.10 or later, for example
    python check_collatz_logarithmic.py --limit 12

Uses only the standard library. The number of compositions grows exponentially.
The checks concern the exact identities and the no-crossing estimate. They do
not test the asymptotic thresholds or replace a proof of the matrix argument.
"""
from argparse import ArgumentParser
from math import gcd, isqrt, comb
from itertools import combinations


def check_pair(L, S):
    delta = 2**S - 3**L
    h = pow(S, -1, L)
    B = [j * S // L for j in range(L)]
    x = pow(2, B[h], delta) * pow(3, -h, delta) % delta
    powers = [pow(x, r, delta) for r in range(L)]
    halves = [pow(2, -d, delta) for d in range(L + 1)]
    assert (pow(x, L, delta) * 2 - 1) % delta == 0
    assert (pow(x, S, delta) * 3 - 1) % delta == 0
    assert gcd(1 - x, delta) == 1

    by_rank = {}
    for cuts in combinations(range(1, S), L - 1):
        prefix = (0,) + cuts
        if any(prefix[j] > B[j] for j in range(L)):
            continue
        e = tuple(B[r * h % L] - prefix[r * h % L] for r in range(L))
        N = sum(2**prefix[j] * 3**(L-1-j) for j in range(L))
        f = (1 - x) * sum(halves[d] * powers[r] for r, d in enumerate(e)) % delta
        assert (f * 3**(L-1) - (1-x) * N) % delta == 0
        assert gcd(f, delta) == gcd(N, delta)

        # Read the two powers of 2 directly at every time, including one wrap.
        last = None
        for j in range(L):
            other = B[h] + prefix[(j-h) % L] - S * (j < h)
            rank = j * S % L
            assert (prefix[j] != other) == (rank == 0 or e[rank] != e[rank-1])
            if prefix[j] != other:
                valuation = min(prefix[j], other)
                assert last is None or valuation > last
                last = valuation
        assert e not in by_rank
        by_rank[e] = f
    # All rotation orbits have size L and each has one normalized profile.
    assert len(by_rank) * L == comb(S-1, L-1)

    comparisons = no_crossing = zero_difference = 0
    for e, f in by_rank.items():
        for a in range(1, L):
            translated = e[-a:] + e[:-a]
            if translated not in by_rank:
                continue
            comparisons += 1
            p = (1-x) * sum(halves[translated[r]] * powers[r] for r in range(a)) % delta
            fv = by_rank[translated]
            assert (2 * (fv - powers[a] * f) - p) % delta == 0
            if p == 0:
                zero_difference += 1
                assert gcd(fv, delta) == gcd(f, delta)
            if not any(translated[:a]):
                no_crossing += 1
                assert gcd(f, fv, delta) <= 6**isqrt(a)
    return len(by_rank), comparisons, no_crossing, zero_difference


def main(limit):
    totals = [0] * 4
    pairs = 0
    for L in range(2, limit + 1):
        for S in range(L + 1, 2 * L):
            if 2**S <= 3**L or gcd(L, S) != 1:
                continue
            pairs += 1
            totals = [a + b for a, b in zip(totals, check_pair(L, S))]
    print("Length limit", limit)
    print("Coprime pairs", pairs)
    print("Normalized profiles", totals[0])
    print("Admissible positive shifts", totals[1])
    print("Comparisons with no crossing", totals[2])
    print("Zero comparison residues", totals[3])
    if limit == 12:
        assert totals == [98673, 90502, 35507, 0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please run without -O so that assertions are active.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=12)
    main(parser.parse_args().limit)

