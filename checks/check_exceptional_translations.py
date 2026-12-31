"""Check the reduced slopes and translation counts in Sections 8 and 14.

Run with Python 3.10 or later
    python check_exceptional_translations.py

Only the reduced-slope loop supplies a finite verification in the proof.
No external packages are required.
"""
from itertools import combinations
from math import comb, gcd, isqrt, log
from random import Random


def reduced_slopes():
    small = []
    for q in range(2, 256):
        for p in range(1, 2*q+1):
            if gcd(p, q) != 1:
                continue
            m = 2**p - 3**q
            if 0 < m < 2**q:
                small.append((p, q, m))
                assert m > 1 and all(pow(2, c, m) != 1 for c in range(1, q+1))
    assert small == [(5, 3, 5), (8, 5, 13)]
    print("Small reduced slopes (p,q,M)", small)


def setup(L, S):
    assert gcd(L, S) == 1 and S < 2*L
    delta = 2**S - 3**L
    assert delta > 0
    h = pow(S, -1, L)
    x = pow(2, S*h//L, delta) * pow(3, -h, delta) % delta
    assert (2*pow(x, L, delta)-1) % delta == 0
    assert (3*pow(x, S, delta)-1) % delta == 0
    assert gcd(x*(1-x), delta) == 1
    return delta, h, x


def profiles(limit=12):
    count = shifts = zeros = 0
    for L in range(2, limit+1):
        for S in range((3**L).bit_length(), 2*L):
            if gcd(S, L) != 1:
                continue
            delta, h, x = setup(L, S)
            powers = [pow(x, r, delta) for r in range(L)]
            B = [j*S//L for j in range(L)]
            halves = [pow(2, -j, delta) for j in range(L+1)]
            residues = {}
            for cuts in combinations(range(1, S), L-1):
                A = (0,)+cuts
                if any(a > b for a, b in zip(A, B)):
                    continue
                e = tuple(B[h*r%L]-A[h*r%L] for r in range(L))
                N = sum(2**A[j]*3**(L-1-j) for j in range(L))
                f = (1-x)*sum(powers[r]*halves[e[r]] for r in range(L)) % delta
                assert (3**(L-1)*f-(1-x)*N) % delta == 0
                assert gcd(delta, f) == gcd(delta, N)
                assert e not in residues
                residues[e] = f
            assert L*len(residues) == comb(S-1, L-1)
            count += len(residues)
            masks = list(residues)
            for i, e in enumerate(masks):
                for a in range(1, L):
                    d = e[-a:]+e[:-a]
                    if d in residues:
                        shifts += 1
                        z = (residues[d]-powers[a]*residues[e]) % delta
                        zeros += (z == 0)
                        wrap = sum(halves[d[r]]*powers[r] for r in range(a))
                        assert (2*z-(1-x)*wrap) % delta == 0
                    # Check the two comparison formulas on unrelated profiles.
                    d = masks[(i+a) % len(masks)]
                    terms = [halves[d[r]]-halves[e[(r-a)%L]+int(r < a)]
                             for r in range(L)]
                    z = (residues[d]-powers[a]*residues[e]) % delta
                    assert (z-(1-x)*sum(c*w for c, w in zip(terms, powers))) % delta == 0
                    c = [(1-halves[d[r]])-halves[int(r < a)]*(1-halves[e[(r-a)%L]])
                         for r in range(L)]
                    sparse = 1-powers[a]-2*(1-x)*sum(b*w for b,w in zip(c,powers))
                    assert (sparse-2*z) % delta == 0
    print("Profiles, admissible shifts, zero same-template differences", count, shifts, zeros)
    if limit == 12:
        assert (count, shifts, zeros) == (98673, 90502, 0)


def example(L):
    assert L > 3 and all(L % d for d in range(2, isqrt(L)+1))
    S = (3**L).bit_length()
    delta, h, x = setup(L, S)
    k = int(2*log(L))
    ranks = sorted(Random(20261230+L).sample(range(2, L//2+1, 2), k))
    # As h is a unit, m*h runs over all nonzero residues with m.
    min_cells = min(len({32*((m*r) % L)//L for r in ranks}) for m in range(1,L))
    inv2 = pow(2, -1, delta)
    P = sum(pow(x, r, delta) for r in ranks) % delta
    initial = P
    admissible = 0
    max_g = 0
    witness = None
    for u in range(L):
        shifted = {(r+u) % L for r in ranks}
        # A rise from zero height to one needs incoming increment two.
        if 0 not in shifted and all(r < S-L or (r-S) % L in shifted for r in shifted):
            admissible += 1
            g = gcd(delta, 1-(1-x)*P)
            if g > max_g:
                max_g, witness = g, u
        P = (x*P + inv2*int(L-1 in shifted)) % delta
    assert P == initial
    # Verify the maximum witness by constructing the actual numerator.
    assert witness is not None
    good = {(r+witness) % L for r in ranks}
    N = 0
    for j in range(L):
        N = 3*N + (1 << (j*S//L-int(j*S%L in good)))
    assert gcd(delta, N) == max_g
    print(L, S, k, min_cells, admissible, max_g, witness)
    print("Ranks", ranks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the arithmetic assertions.")
    reduced_slopes()
    profiles()
    print("L S k min_cells admissible max_G first_max_u")
    for length in (509, 1009, 2039, 4093, 8191):
        example(length)

