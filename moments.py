"""Exact simplex moments for the YM-D8 tetrahedral tensor benchmark. Python 3.10+."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import comb, factorial

P = ((1, 1, 0, 0), (0, -1, 1, 0), (-1, 1, 0, 0), (0, -1, -1, 0))
E = ((1, -1, 1, 1), (1, 1, 1, 1), (1, 1, -1, 1), (1, 0, 0, 1))
CONTROL = ((1, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 0))
CONTRAST = CONTROL[:3] + ((1, -3, 0),)
PRIMARY = ((1, 0, 0), (1, 1, 0), (0, 1, 0), (1, -1, 0))
H = {"double": PRIMARY, "pole": CONTRAST, "control": CONTROL}
I = tuple(range(4))
ORDER = 90
PAIRINGS = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def difference(u, v):
    return tuple(a-b for a, b in zip(u, v))


def trace(colors, route):
    a, b, c, d = [colors[i] for i in route]
    return dot(a, b)*dot(c, d) + dot(a, d)*dot(b, c)


def multiply(linears):
    """Ordinary polynomial product in the four x's, keyed by exponents."""
    out = {(0, 0, 0, 0): 1}
    for linear in linears:
        nxt = defaultdict(int)
        for alpha, z in out.items():
            for i, w in enumerate(linear):
                if w:
                    beta = list(alpha)
                    beta[i] += 1
                    nxt[tuple(beta)] += z*w
        out = nxt
    return out


def route_data(route):
    q = [(0, 0, 0, 0)]
    e = [E[i] for i in route]
    for j in route:
        q.append(tuple(a+b for a, b in zip(q[-1], P[j])))
    assert q.pop() == q[0]
    long = ()
    for i, j in combinations(I, 2):
        v = difference(q[i], q[j])
        length2 = dot(v, v)
        assert length2 in (2, 4)
        if length2 == 4:
            assert not long
            long = (i, j)
    d = [tuple(dot(e[i], difference(q[i], v)) for v in q) for i in I]
    assert all(d[i][i] == d[i][(i+1) % 4] == 0 for i in I)
    scalar = sum(dot(e[i], e[j])*dot(e[k], e[l]) for i, j, k, l in PAIRINGS)
    assert scalar == 8
    pair = defaultdict(int)
    for i, j in combinations(I, 2):
        poly = multiply(d[k] for k in I if k not in (i, j))
        for alpha, z in poly.items():
            pair[alpha] += dot(e[i], e[j])*z
    return long, ({(0, 0, 0, 0): 1}, pair, multiply(d))


@cache
def fac(n):
    return factorial(n)


@cache
def choose(n, k):
    return comb(n, k)


@cache
def weighted_power(paired, beta, n):
    """Sum coefficients of B^n y^beta times products of exponent factorials.
    B has singleton squares and, if paired, one squared difference at the front.
    """
    if paired and len(beta) == 2:
        a, b = beta
        return sum((-1)**k*choose(2*n, k)*fac(a+k)*fac(b+2*n-k)
                   for k in range(2*n+1))
    if len(beta) == 1:
        return fac(beta[0]+2*n)
    return sum(choose(n, k)*fac(beta[-1]+2*k)*weighted_power(paired, beta[:-1], n-k)
               for k in range(n+1))


@cache
def radial(j, a):
    """Integral from 0 to 1/2 of t^j (1-t)^a."""
    assert j >= 0
    return sum(Q((-1)**k*choose(a, k), (j+k+1)*2**(j+k+1)) for k in range(a+1))


@cache
def scaled_shift(b, m, k):
    """(m+k)! times sum of binom(k,z) (b+z)!/(m+z)!."""
    return sum(choose(k, z)*fac(b+z)*(fac(m+k)//fac(m+z)) for z in range(k+1))


@cache
def angular(kind, beta, n, i):
    """Integral over a triangle of y^beta (2A)^(n-i) (A^2+B)^i."""
    m = sum(beta)
    if kind == "long":
        # A=1+y_0, B=y_1^2+y_2^2. One common factorial denominator.
        numerator = sum(choose(i, l)*weighted_power(False, beta[1:], l)
                        * scaled_shift(beta[0], m+2*l+2, n+i-2*l)
                        for l in range(i+1))
        return Q(numerator * 2**(n-i), fac(m+n+i+2))
    if n != i:
        return 2**(n-i)*angular(kind, beta, i, i)
    # A=1, B is either a sum of squares or includes a squared difference.
    return sum(Q(choose(i, l)*weighted_power(kind == "short", beta, l), fac(m+2*l+2))
               for l in range(i+1))


@cache
def corner_powers(kind, a, beta, h):
    """Unnormalized corner moments of x^alpha times V^n and t^-h U^n."""
    m = sum(beta)
    v, u = [], []
    for n in range(ORDER+1):
        first = second = Q(0)
        for i in range(n+1):
            coeff = (-1)**i*choose(n, i)*angular(kind, beta, n, i)
            first += coeff*radial(2+m+i+n, a)
            second += coeff*radial(2+m+i-h, a)
        v.append(first)
        u.append(second)
    return v, u


@cache
def series(h, c):
    """Taylor coefficients in 1-z/c, then ordinary coefficients in z."""
    a = [Q(0) if n == 0 else Q(1, n) for n in range(ORDER+1)] if h == 0 else [
        (1 if h == 1 else n+1)/c**h for n in range(ORDER+1)]
    b = [(-1/c)**k*sum(choose(n, k)*a[n] for n in range(k, ORDER+1))
         for k in range(ORDER+1)]
    return a, b


def canonical(alpha, long):
    short = tuple(sorted(alpha[j] for j in I if j not in long))
    return tuple(sorted(alpha[j] for j in long)) + short


def sign_test():
    """Check the polynomial proof of the primary signal without Taylor series."""
    def product(a, b):
        out = defaultdict(int)
        for x, cx in a.items():
            for y, cy in b.items():
                out[tuple(i+j for i, j in zip(x, y))] += cx*cy
        return out

    def average(poly):
        return 6*sum(Q(c*fac(i)*fac(j)*fac(k)*fac(l), fac(3+i+j+k+l))
                     for (i, j, k, l), c in poly.items())

    delta = [defaultdict(int) for _ in range(3)]
    for route, sign in (((0, 1, 3, 2), 1), ((0, 2, 1, 3), -1)):
        long, polys = route_data(route)
        other = tuple(i for i in I if i not in long)
        assert len(long) == 2
        for h, poly in enumerate(polys):
            for alpha, c in poly.items():
                for u in permutations(long):
                    for v in permutations(other):
                        delta[h][tuple(alpha[i] for i in u+v)] += sign*Q(c, 4)
    assert not any(delta[0].values())
    g = {k: 8*c for k, c in multiply([(1, 1, 1, 0), (1, 1, 0, 1)]).items()}
    assert {k: -c for k, c in delta[1].items() if c} == g
    assert all(c >= 0 for c in delta[2].values())
    variance = {tuple(int(i in pair) for i in I): 4 if pair == (0, 1) else 2
                for pair in combinations(I, 2)}
    gv = product(g, variance)
    assert all(gv.get(k, 0) >= 8*c for k, c in delta[2].items())
    assert average(g) == Q(22, 5) and average(gv) == Q(16, 5)
    bound = -average(g)**2 / average(gv)
    assert bound == -Q(121, 20)
    print("Independent upper bound for the primary signal:", bound)


@cache
def approx(alpha, paired):
    """Flat integral of x^alpha times the central and corner polynomials."""
    h = sum(alpha)//2
    full = series(h, Q(1))[0]
    total = sum(c*Q(weighted_power(paired, alpha, n), fac(sum(alpha)+2*n+3))
                for n, c in enumerate(full))
    central = series(h, Q(1))[1]
    for j in I:
        beta = alpha[:j] + alpha[j+1:]
        if paired and j < 2:
            kind = "long"
        else:
            kind = "short" if paired else "regular"
        v, u = corner_powers(kind, alpha[j], beta, h)
        local = series(h, Q(5, 2) if kind == "long" else Q(2))[1]
        total += dot(local, u) - dot(central, v)
    if h == 0:
        # Add the 1/3 from the four angularly constant terms.
        # The extra -log(5/4) on each long corner is added with intervals below.
        total += Q(1, 36)
    return 6*total


def remainder(h, c, r):
    if h == 0:
        return r**(ORDER+1)/((ORDER+1)*(1-r))
    if h == 1:
        return r**(ORDER+1)/(c*(1-r))
    return r**(ORDER+1)*((ORDER+2)-(ORDER+1)*r)/(c*c*(1-r)**2)


def error(h):
    centre = remainder(h, Q(1), Q(1, 2))
    corner = max(remainder(h, c, r) for c, r in ((Q(2), Q(1, 2)), (Q(5, 2), Q(3, 5))))
    return centre/2 + 4*3*radial(2-h, 0)*corner


def logarithm():
    # log(5/4)=2 atanh(1/9)
    r = Q(1, 9)
    approx_log = 2*sum(r**(2*k+1)/(2*k+1) for k in range(16))
    return approx_log, 2*r**33/(33*(1-r*r))


def certify(route):
    long, polys = route_data(route)
    center, err = Q(0), Q(0)
    for h, scale in enumerate((Q(8, 3), Q(2, 3), Q(4, 3))):
        value = sum(z*approx(canonical(alpha, long), bool(long))
                    for alpha, z in polys[h].items() if z)
        radius = sum(abs(z) for z in polys[h].values())*error(h)
        if h == 0 and long:
            log, excess = logarithm()
            value -= log/4
            radius += excess/4
        center += scale*value
        err += scale*radius
    return center, err


def enclosure(mid, err, places=14):
    unit = 10**places
    return (unit*(mid-err))//1, -((-unit*(mid+err))//1)


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    sign_test()
    routes = [(0,) + p for p in permutations((1, 2, 3))]
    result = {}
    for route in routes:
        mid, err = certify(route)
        result[route] = mid, err
        print("".join(str(i+1) for i in route), enclosure(mid, err), "x 10^-14", flush=True)
    assert all(result[r] == result[(0,)+r[:0:-1]] for r in routes)
    # Dropping the linear shifts d_i would keep only an identical log moment
    # on each long-edge route. Its total in the double projection vanishes.
    by_type = defaultdict(int)
    for route in routes:
        long, _ = route_data(route)
        by_type[bool(long)] += trace(PRIMARY, route)
    assert by_type == {False: 0, True: 0}
    print("Negative control without shifted numerator terms: zero in double.")
    expected = {"double": (-812304256663499, -812304256663498),
                "pole": (-882655622820297, -882655622820296),
                "control": (-1588515540107043, -1588515540107042)}
    answers = {}
    for name, colors in H.items():
        weights = [trace(colors, route) for route in routes]
        mid = -sum(w*result[r][0] for w, r in zip(weights, routes))
        err = sum(abs(w)*result[r][1] for w, r in zip(weights, routes))
        print(name, "weights", weights, "finite", enclosure(mid, err), "x 10^-14",
              "log coefficient", -Q(8, 3)*sum(weights))
        assert enclosure(mid, err) == expected[name]
        assert 2*err < Q(1, 10**14)
        if name != "control":
            assert sum(weights) == 0 and mid+err < 0
        else:
            assert sum(weights) == 16
        answers[name] = mid-err, mid+err
    return answers


if __name__ == "__main__":
    verify()
