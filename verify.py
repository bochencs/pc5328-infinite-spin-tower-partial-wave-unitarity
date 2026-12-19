"""PC5328 finite-prefix polynomial conditions and exact finite signs.
All decisions use Python integer arithmetic. No third-party packages.
"""
from fractions import Fraction as F
from itertools import count, product
from math import gcd, prod
from functools import lru_cache
from sys import argv


def validate(poles, e):
    p = tuple(map(F, poles))
    if not (e in (1, 2) and p and 0 < p[0] and all(a < b for a, b in zip(p, p[1:]))):
        raise ValueError("positive strictly increasing locations and e in {1,2} required")
    return p


def sphere(n):
    out = []
    for h in count(1, 2):
        q = sorted(F(a, b) for b in range(1, h+1, 2)
                   for a in range(-h, h+1, 2) if gcd(a, b) == 1)
        for s, t in product(q, repeat=2):
            if max(abs(s.numerator), s.denominator, abs(t.numerator), t.denominator) != h:
                continue
            r = s*s + t*t
            out.append(tuple(u/(1+r) for u in (2*s, 2*t, 1-r)))
            if len(out) == n:
                return out


def levels(p, h, e):
    return [((1+2*b/h)**e, (2*b/h-1)**e) for b in p]


def entry(p, k, e, x):
    y = x**e
    val = (1+y)/(3-y) if e == 1 else 8/(9-y)
    for i, (a, b) in enumerate(levels(p, p[k], e)):
        if i != k:
            val *= (a-1)*(b-y)/((b-1)*(a-y))
    return val


def pivots(K):
    """LDL with exact positive pivots until first nonpositive leading minor."""
    K = [row.copy() for row in K]
    for i in range(len(K)):
        pivot = K[i][i]
        yield pivot
        if pivot <= 0:
            return
        for j in range(i+1, len(K)):
            for k in range(i+1, j+1):
                K[j][k] -= K[j][i]*K[k][i]/pivot


def stage(poles, e, n=None):
    p = validate(poles, e)
    n = len(p) if n is None else n
    p = p[:n]
    v = sphere(n)
    x = [[sum(a*b for a, b in zip(s, t)) for t in v[:i+1]] for i, s in enumerate(v)]
    for k, h in enumerate(p):
        K = [[entry(p, k, e, u) for u in row] for row in x]
        for i, value in enumerate(pivots(K), 1):
            if value <= 0:
                return (h, i, value)
    return None


def coefficients(p, k, e):
    h = p[k]
    ab = levels(p, h, e)
    d = -prod(((a-1)/(b-1) for i, (a, b) in enumerate(ab) if i != k), start=F(1)) if e == 1 else F(0)
    terms = []
    for j, (w, _) in enumerate(ab):
        z = 1 + 2*p[j]/h
        c = (1+w) if e == 1 else F(8)
        if j != k:
            c /= 3**e-w
        for i, (a, b) in enumerate(ab):
            if i != k:
                c *= (a-1)*(b-w)/(b-1)
                if i != j:
                    c /= (a-w)
        if c:
            terms.append((z, c/z**(e-1)))
    return d, terms


def cutoff(terms):
    z, a = terms[0]

    def dominance(j):
        return sum(abs(b)*((z+1)/(w+1))**(j+1) for w, b in terms[1:]) < abs(a)

    lo, hi = 0, 1
    while not dominance(hi):
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        t = (hi+lo)//2
        if dominance(t):
            hi = t
        else:
            lo = t
    return hi


def factors(n):
    d = 2
    while d*d <= n:
        while n % d == 0:
            yield d
            n //= d
        d += 1
    if n > 1:
        yield n


def zero(c, logs):
    if c:
        return False
    exponents = {}
    for q, a in logs:
        for s, n in ((1, q.numerator), (-1, q.denominator)):
            for d in factors(n):
                exponents[d] = exponents.get(d, F(0)) + s*a
    return not any(exponents.values())


@lru_cache(None)
def log_bounds(q, n):
    """Exact rational enclosure via 2 atanh((q-1)/(q+1)), with argument reduction."""
    if q > 2:
        k = q.numerator.bit_length() - q.denominator.bit_length()
        if q < 2**k:
            k -= 1
        l, u = log_bounds(F(2), n)
        a, b = log_bounds(q/2**k, n)
        return a+k*l, b+k*u
    x = (q-1)/(q+1)
    assert 0 <= x <= F(1, 3)
    l = 2*sum(x**(2*i+1)/(2*i+1) for i in range(n))
    return l, l + 2*x**(2*n+1)/((2*n+1)*(1-x*x))


def sign(c, logs):
    if zero(c, logs):
        return 0
    n = 8
    while True:
        lo = hi = c
        for q, a in logs:
            l, u = log_bounds(q, n)
            lo += min(a*l, a*u)
            hi += max(a*l, a*u)
        if lo > 0 or hi < 0:
            return 1 if lo > 0 else -1
        n *= 2


def finite(poles, e, strict=False, verbose=False):
    p = validate(poles, e)
    answer = True
    for k, h in enumerate(p):
        c, terms = coefficients(p, k, e)
        J = cutoff(terms)
        if terms[0][1] < 0:
            answer = False
            if verbose:
                print('h', h, 'negative for all relevant spins >=', J)
            continue
        # At degree j store (rational part, coefficient of log) for each Q_j.
        old = [(F(0), F(0)) for _ in terms]
        now = [(F(0), F(1, 2)) for _ in terms]
        first_fail = None
        for j in range(J):
            if j % e == 0:
                C = (c if j == 0 else 0) + sum(a*r for (_, a), (r, _) in zip(terms, now))
                L = [((z+1)/(z-1), a*l) for (z, a), (_, l) in zip(terms, now)]
                s = sign(C, L)
                if s < 0 or (strict and s == 0):
                    answer = False
                    first_fail = (j, s)
                    break
            nxt = [tuple(((2*j+1)*z*b-j*a)/(j+1) for a, b in zip(oa, nb))
                   for (z, _), oa, nb in zip(terms, old, now)]
            if j == 0:
                nxt = [(a-1, b) for a, b in nxt]
            old, now = now, nxt
        if verbose:
            print('h', h, 'J', J, 'first failure', first_fail)
    return answer



def octagon(e):
    """Independent evaluation as pairs r+s*sqrt(2) for §7."""
    p = validate((100, 300, 401, 502), e)
    h = p[1]

    def mul(x, y):
        a, b = x
        c, d = y
        return a*c+2*b*d, a*d+b*c

    def shift(x, c):
        return x[0] + c, x[1]

    def div(x, y):
        a, b = y
        q = a*a-2*b*b
        return mul(x, (a/q, -b/q))

    def at(a, b):
        # Direct physical factors at t=h(x-1)/2 and u=-h-t.
        t = (h*(a-1)/2, h*b/2)
        u = (-h-t[0], -t[1])
        ht = (h-t[0], -t[1])
        hu = (h-u[0], -u[1])
        y = div(shift(t, h), ht) if e == 1 else div((2*h*h, 0), mul(ht, hu))
        for z in p:
            if z == h:
                continue
            zt = (z-t[0], -t[1])
            if e == 1:
                val = div(shift(zt, -h), zt)
                val = mul(val, (z/(z-h), 0))
            else:
                zu = (z-u[0], -u[1])
                val = div(mul(shift(t, z), shift(u, z)), mul(zt, zu))
                val = mul(val, ((z+h)/(z-h), 0))
            y = mul(y, val)
        return y

    y = at(F(7, 8), F(1, 16))
    assert at(F(7, 8), F(-1, 16)) == (y[0], -y[1])
    eigen = at(F(1), F(0))[0]+2*at(F(7, 8), F(0))[0]+at(F(3, 4), F(0))[0]-4*y[0]
    assert eigen < (F('-0.0000008') if e == 1 else F('-0.00000870'))
    return eigen


def check():
    assert zero(0, [(F(18), 2), (F(6), -4), (F(2), 2)])
    assert sign(F(1), [(F(2), F(-1))]) == 1
    assert sign(F(-1), [(F(2), F(1))]) == -1
    tests = [
        ((1,), (True, True)),
        ((1, 2, 3, 4, 5), (True, True)),
        ((1, 5, 6), (True, False)),
        ((1, 3, 4, 5), (False, False)),
        ((1, 2, 14), (True, False)),
        ((100, 300, 401), (True, True)),
        ((100, 300, 401, 502), (False, False)),
        ((1, 6, 23, 111), (True, False)),
    ]
    count_reconstruction = 0
    for e in (1, 2):
        print('e', e, 'octagon eigenvalue', octagon(e))
        for raw, expected in tests:
            print('e', e, 'poles', raw)
            p = validate(raw, e)
            for k in range(len(p)):
                d, terms = coefficients(p, k, e)
                for i in range(-11, 12):
                    x = F(i, 11)
                    assert entry(p, k, e, x) == d + sum(
                        a*z**(e-1)/(z**e-x**e) for z, a in terms)
                    count_reconstruction += 1
            result = finite(p, e, strict=expected[e-1], verbose=True)
            assert result == expected[e-1]
            if result:
                for n in range(1, 11):
                    assert stage(p, e, n) is None
    # A coarse spacing failure is seen by a 2-point minor.
    for e in (1, 2):
        bad = stage([10, 11], e)
        assert bad is not None and bad[2] < 0
        print('e', e, 'negative pivot at h, index, value', bad)
    print('PASS', count_reconstruction, 'decomposition identities, 16 finite decisions,',
          'prefix pivots, eight-point strict counterexamples')


if __name__ == '__main__':
    if len(argv) == 1:
        check()
    else:
        mode, arg, *poles = argv[1:]
        if mode == 'stage':
            print(stage(poles, int(arg)))
        elif mode in ('finite', 'strict'):
            print(finite(poles, int(arg), strict=mode == 'strict', verbose=True))
        else:
            raise SystemExit('verify.py [stage|finite|strict] [1|2] pole1 pole2 ...')

