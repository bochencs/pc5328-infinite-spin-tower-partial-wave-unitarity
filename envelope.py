"""Exact arithmetic for the scalar certificate in ENVELOPE.md.

Python 3.10 or later, standard library. The calculations use rational numbers.
Human-readable decimals in the sample run are for display only.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, prod
from sys import argv
from verify import validate, entry, coefficients


def doublefact(n):
    return prod(range(n, 0, -2))


@lru_cache(None)
def moment(p, l):
    if l < 0 or l > p or (p-l) % 2:
        return Q()
    return Q((2*l+1)*factorial(p), doublefact(p-l)*doublefact(p+l+1))


def old_level(poles, e, k, n):
    """Use all the given poles and n Taylor terms. k is zero-based."""
    p = validate(poles, e)
    if n < 1 or not 0 <= k < len(p):
        raise ValueError("bad precision or level")
    if any(y-x < p[0] for x, y in zip(p, p[1:])):
        raise ValueError("spacing fails, already a certificate of nonunitarity")
    h = p[k]
    s = (1+(1+2*p[0]/h)**e)/2
    if e == 1:
        u = [Q(1, 3)] + [Q(4, 3**(i+1)) for i in range(1, n)]
        M = (1+s)/(3-s)
    else:
        u = [Q(8, 9**(i+1)) for i in range(n)]
        M = 8/(9-s)
    for j, mu in enumerate(p):
        if j == k:
            continue
        a, b = (1+2*mu/h)**e, (2*mu/h-1)**e
        d = (a-b)/(a*(b-1))
        assert (j > k) == (d > 0) and 1 < s < a
        M *= 1+abs(d)*(1+(a-1)*s/(a-s))
        w = Q()
        for i, a_i in enumerate(u):
            # w is the current coefficient of y/(a-y) times the old series.
            u[i] = (1+d)*a_i - d*(a-1)*w
            w = (w+a_i)/a
    q = [sum(u[r]*moment(e*r, e*t) for r in range(t, n)) for t in range(n)]
    E = M/s**n
    W = sum((max(-x, Q()) for x in q), Q())
    return u, q, E, W


def bounds(poles, e, k, n, finished=False):
    """Rigorous lower bound and rational upper when the observed prefix allows."""
    p = validate(poles, e)
    u, q, E, W = old_level(p, e, k, n)
    lo, hi = max(Q(), W-E), None
    if finished:
        hi = W+E
    elif p[-1] >= 2*p[k]:
        B = p[k]**(e+1)/(e*p[0]*p[-1]**e)
        if 2*B < 1:
            hi = ((1+2*(W+E))/(1-2*B)-1)/2
    return lo, hi


def stage(poles, e, n):
    """Return the first failing level and lower bound, or None for this stage."""
    p = validate(poles, e)[:n]
    for k in range(len(p)):
        u, q, E, W = old_level(p, e, k, n)
        if W >= E:
            return p[k], W-E
    return None


def legendre(x, degree):
    arr = [Q(1), x]
    for l in range(1, degree):
        arr.append(((2*l+1)*x*arr[-1]-l*arr[-2])/(l+1))
    return arr


def test():
    if not __debug__:
        raise RuntimeError("run the checks with assertions enabled")
    tested = 0
    for p in [(1,), (1, 2, 3, 4, 5), (1, 5, 6), (1, 3, 4, 5),
              (100, 300, 401, 502), (2, 5, 9, 12, 16), (4, 10, 37, 85)]:
        for e in (1, 2):
            p = validate(p, e)
            for k in range(len(p)):
                const, terms = coefficients(p, k, e)
                for n in (1, 5, 12, 24):
                    u, q, E, W = old_level(p, e, k, n)
                    # Independent partial fractions, allowing for exact cancellations.
                    for r in range(n):
                        assert u[r] == (const if r == 0 else 0) + sum(
                            A/(z**(e*r+1)) for z, A in terms)
                    assert sum(q) == sum(u)
                    for num in (-13, -7, 0, 4, 12, 13):
                        x = Q(num, 13)
                        P = legendre(x, e*n)
                        polynomial = sum(a*x**(e*i) for i, a in enumerate(u))
                        assert polynomial == sum(b*P[e*i] for i, b in enumerate(q))
                        assert abs(entry(p, k, e, x)-polynomial) < E
                        tested += 1
    print("PASS", tested, "rational polynomial reconstructions and error bounds")
    for e in (1, 2):
        for n in (1, 2, 4, 8, 16):
            assert stage(range(1, n+1), e, n) is None
        p = [100, 300, 401, 502]
        lo, hi = bounds(p, e, 1, 192, finished=True)
        lower = Q(17362 if e == 1 else 46061, 100000000)
        assert lower < lo <= hi < lower+Q(1, 100000000)
        print("product", e, "four-pole negative weight at 300", float(lo), float(hi))
        ls, hs = bounds(p, e, 1, 192)
        assert ls == lo and hs is None
        # The computed lower bound applies to every extension, even when
        # the final observed pole is still too close for a useful upper bound.
        for extra in ([], [603], [603, 704], [1000], [1000, 2000]):
            ll, hh = bounds(p+extra, e, 1, 192, finished=True)
            assert hh >= lo
            print("tail", extra, "level 300", float(ll), float(hh))
        tight = bounds(p+[602], e, 1, 192, finished=True)
        loose = bounds(p+[1000], e, 1, 192, finished=True)
        assert tight[0] > loose[1] and loose[0] > hi
        lo, hi = bounds(tuple(range(1, 13)), e, 0, 32)
        assert lo == 0 and hi is not None
        assert bounds(tuple(range(1, 25)), e, 0, 32)[1] < hi
        print("PASS exact continuation ordering and rational upper bound", e, float(hi))


if __name__ == '__main__':
    if len(argv) == 1:
        test()
    else:
        # This CLI accepts a one-based level number.
        e, level, n = map(int, argv[1:4])
        lo, hi = bounds(argv[4:], e, level-1, n)
        print("lower bound", lo)
        print("upper bound", hi if hi is not None else "unavailable at this prefix")
