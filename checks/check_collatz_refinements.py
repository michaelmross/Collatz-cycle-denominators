"""Check the certificates and congruences in Sections 4 and 12.
Run python check_collatz_refinements.py [five_adic_witnesses.csv]
The optional file lists all 74 pairs with 5-adic valuation at least two.
Python 3.10+, standard library. Do not use -O.
"""
from collections import Counter
from decimal import Decimal as D, getcontext
from math import gcd
import csv
import sys

getcontext().prec = 60


def ln_bounds(r, scale, n):
    # log((r+1)/(r-1)) = 2 sum r^(-2i-1)/(2i+1). The omitted tail
    # costs < 1 scaled unit, and each downward division costs < 1.
    power, total = r, 0
    for i in range(n):
        total += (2*scale)//((2*i+1)*power)
        power *= r*r
    assert 2*scale*r*r < power*(2*n+1)*(r*r-1)
    return total, total+n+1


def convergents():
    scale = 10**550
    a, b = ln_bounds(2, scale, 1000)  # log 3
    c, d = ln_bounds(3, scale, 1000)  # log 2
    # Both endpoints of [a/d,b/c] must have identical partial quotients.
    l, m, u, v = a, d, b, c
    p0, p1, q0, q1 = 0, 1, 1, 0
    for i in range(469):
        h = l//m
        assert h == u//v and l > h*m
        p0, p1 = p1, h*p1+p0
        q0, q1 = q1, h*q1+q0
        l, m, u, v = v, u-h*v, m, l-h*m
        if i in (91, 468):
            low, high = (43, 48) if i == 91 else (240, 258)
            assert 2*10**low < q1 < 10**high
            assert gcd(p1, q1) == 1
            for num, den in [(a, d), (b, c)]:
                assert abs(q1*num-p1*den)*q1 < den
            print("Convergent", i, "q =", q1)


def margins():
    # Numerical evaluation of the elementary inequalities, 60 decimal digits.
    l2, l3 = D(2).ln(), D(3).ln()
    drift = D(53)*(l3/l2+1/(D(3)*10**8*l2))-84
    grid = (D(52)/(3*10**8)).exp()*D(2)**D('.0031') / (
        106*(1-D(2)**(-D(1)/53)))
    assert 0 < 53*l3/l2-84 < drift < D('.0031')
    assert grid < D('.728')
    prefactor = (D('13.3')*D('.46057')).exp()/3
    assert D('152.47013') < prefactor < D('152.47014') < 153
    assert 153 < D(10)**(240*D('.02'))
    print('Prefactor',prefactor)
    t = D('.036')
    J = sum((1+t**(D(2)**max(D(0), D(i)/53-D('.0031'))) /
             (1-4*t**D('.75')).sqrt()).ln() for i in range(32))
    assert J < D('.724')
    print("53-grid bounds", drift, grid, J)

    def margin(a, eps, t, C, z, refined=False):
        # t is the generating variable z in the paper. The threshold is 10**z.
        a, eps, t, C = map(D, (a, eps, t, C))
        w = z*D(10).ln()
        h = 1+a*w/l3
        assert (h/(3*D(10)**z)).exp() < D('1.001')
        m = 1-4*C*eps*D('2.001')
        A = w+(D('.75')*m/(h+1)).ln()
        rate = D('3.000001')*C*eps*D('1.001')*(-t.ln())/m
        if refined:
            fixed = D('.724')
            rate += fixed/53
        else:
            fixed = (1+t/(1-4*t**D('.75'))).ln()
            rate += D('.585')*fixed
        B = fixed+rate*h
        dA, dB = 1-a/(l3*(h+1)), rate*a/l3
        if refined:
            assert dA > D('.998') and dB < D('.973')
        else:
            assert dA > D('.946') and dB < D('.684')
        print("a, epsilon, z, margin, slopes", a, eps, t,
              *(f"{x:.12f}" for x in (A-B, dA, dB)))
        return A-B

    assert margin(7, '.01', '.035', '.728', 8) > D('.534')
    assert margin('14.32', '.008', '.036', '.728', 240, True) > D('4.94')


def count_margins():
    t, p = D(1)/40, D(1)/64
    factor = (1+t/(1-4*t).sqrt()).ln()
    m = 1-2*p
    for z, a, margin in [(8, D(7), D('4.73')), (240, D('14.32'), D('5.42'))]:
        w = z*D(10).ln()
        r = a/D(3).ln()
        H = 1+r*w
        slope = D('.585')*factor-p*t.ln()/m
        gap = w+(m/(H+1)).ln()-factor-H*slope
        assert gap > margin and 1-r/(H+1) > r*slope
        print("Count test", z, a, f"{gap:.12f}", f"{r*slope:.12f}")


def local_classes():
    # F_100(2+5T) mod 125. Higher degrees vanish. Track the repeated
    # squarings and the partial sum in the truncated polynomial ring.
    x, y, z = 2, 5, 0
    a = b = c = 0
    for _ in range(100):
        a, b, c = (a+x) % 125, (b+y) % 125, (c+z) % 125
        x, y, z = x*x % 125, 2*x*y % 125, (2*x*z+y*y) % 125
    assert ((1+a) % 125, (5*a+b) % 125, (5*b+c) % 125) == (100, 75, 75)
    simple = set()
    for z in [2, 3]:
        w, dw, s, ds = z, 1, 0, 0
        for k in range(1, 101):
            s, ds = (s+w) % 5, (ds+dw) % 5
            w, dw = w*w % 5, 2*w*dw % 5
            if (1+(z-1)*s) % 5 == 0 and (s+(z-1)*ds) % 5:
                if any(pow(u, 4, 25) != 1 and F(k, u, 25) == 0
                       for u in range(z, 25, 5)):
                    simple.add(k)
    assert len(simple) == 28
    assert simple == {k for k in range(1, 101) if
                      (k % 5 == 0 and k % 20 != 0 and k % 25 != 0)
                      or (k % 5 == 2 and k % 25 != 7)}
    print("Simple classes", sorted(simple))
    for e, want in [(2, 29), (3, 143), (4, 711)]:
        mod = 5**e
        seen = set()
        for u in range(mod):
            if u % 5 not in (2, 3) or pow(u, 4, 25) == 1:
                continue
            a, s = u, 0
            for k in range(1, 4*mod+1):
                s = (s+a) % mod
                a = a*a % mod
                if (1+(u-1)*s) % mod == 0:
                    seen.add(k)
        assert len(seen) == want
        print("Level, passing indices, tested indices", e, len(seen), 4*mod)


def F(k,z,m):
    s=0
    a=z
    for i in range(k):
        s+=a
        a=a*a%m
    return (1+(z-1)*s)%m


def val(L,S):
    if (S+L)%4: return 0,0
    h=pow(S,-1,L)
    k=L.bit_length()-1
    m=5
    e=0
    while True:
        x=pow(2,(h*S-1)//L,m)*pow(3,-h,m)%m
        if (pow(2,S,m)-pow(3,L,m))%m or F(k,x,m):
            return e,x%5
        m*=5
        e+=1


def scan():
    # consecutive powers, no rounded logarithms
    n=3**31
    found=[]
    count=0
    v=Counter()
    for L in range(32,65536):
        n*=3
        S=n.bit_length()
        if gcd(L,S)>1: continue
        count+=1
        t,z=val(L,S)
        v[t]+=1
        if t>=2:
            k=L.bit_length()-1
            found.append((L,S,k,t,z))
            # independent check with uncompressed numerator reduced mod 5^(t+1)
            m=5**(t+1)
            u=0
            for j in range(L):
                r=(j*S)%L
                d=(0<r<(1<<k) and not(r&(r-1)))
                term=pow(2,j*S//L-int(d),m)
                u=(3*u+term)%m
            assert gcd(u,pow(2,S,m)-pow(3,L,m),m)==5**t
    assert count == 39826 and v == Counter({0:37896, 1:1856, 2:72, 3:2})
    assert Counter(p[2] for p in found) == Counter({10:1, 12:8, 15:65})
    assert found[0] == (1363,2161,10,2,2)
    assert [p[:2] for p in found if p[3]>2] == [(35143,55701), (45743,72501)]
    print("Pairs, valuations, witnesses", count, v, len(found))
    return found


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the arithmetic assertions.")
    convergents()
    margins()
    count_margins()
    local_classes()
    results = scan()
    if len(sys.argv) > 1:
        with open(sys.argv[1], encoding="utf-8-sig", newline="") as f:
            rows = csv.reader(f)
            next(rows)
            assert results == [tuple(map(int,row)) for row in rows if row]
        print("All CSV witness rows agree.")

