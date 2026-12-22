"""Exact angular moments, finite infrared errors and projection checks."""
from functools import lru_cache
from itertools import combinations, permutations, product
from fractions import Fraction as F
from math import comb, prod, factorial

P = ((1,1,0,0), (0,-1,1,0), (-1,1,0,0), (0,-1,-1,0))
E = ((1,-1,1,1), (1,1,1,1), (1,1,-1,1), (1,0,0,1))
H = {
    "double": ((1,0,0), (1,1,0), (0,1,0), (1,-1,0)),
    "pole": ((1,0,0), (1,0,0), (1,1,0), (1,-3,0)),
    "control": ((1,0,0), (1,0,0), (1,1,0), (1,1,0)),
}
ORDERS = tuple((0,)+o for o in permutations((1,2,3)))
PAIRS = ((0,1,2,3), (0,2,1,3), (0,3,1,2))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return (b*f-c*e, c*d-a*f, a*e-b*d)


def data(order):
    q = [(0,)*4]
    for i in order:
        q.append(add(q[-1], P[i]))
    assert q.pop() == q[0] and len(set(q)) == 4
    return q, [E[i] for i in order]


def color_trace(h, order):
    # Independent matrix implementation by action on the three basis vectors.
    value = 0
    for u in ((1,0,0), (0,1,0), (0,0,1)):
        v = u
        for i in reversed(order):
            v = cross(h[i], v)
        value += dot(u, v)
    a, b, c, d = [h[i] for i in order]
    assert value == dot(a,b)*dot(c,d) + dot(a,d)*dot(b,c)
    return value


def quartic(h):
    return sum(dot(cross(h[i],h[j]),cross(h[k],h[l])) *
               (dot(E[i],E[k])*dot(E[j],E[l])-dot(E[i],E[l])*dot(E[j],E[k]))
               for i,j,k,l in PAIRS)


def check_inputs():
    assert all(dot(p,e)==0 and dot(e,e)<=4 for p,e in zip(P,E))
    assert [dot(E[i],E[j])*dot(E[k],E[l]) for i,j,k,l in PAIRS] == [4,0,4]
    for n in range(1,4):
        for block in combinations(P,n):
            assert any(map(sum,zip(*block)))
    for o in ORDERS:
        q,_ = data(o)
        for a,b in combinations(q,2):
            assert dot(sub(a,b),sub(a,b)) in (2,4)
    traces = {name: tuple(color_trace(h,o) for o in ORDERS)
              for name,h in H.items()}
    assert traces == {"double": (0,-1,1,-1,1,0), "pole": (-1,-1,2,-1,2,-1),
                      "control": (3,3,2,3,2,3)}
    assert quartic(H["double"]) == 0 and quartic(H["pole"]) != 0
    assert sum(traces["double"]) == sum(traces["pole"]) == 0
    assert sum(traces["control"]) == 16
    print("Six directed cycles in order", ["".join(str(i+1) for i in o) for o in ORDERS])
    for name, t in traces.items():
        print(name, "traces", t, "quartic contraction", quartic(H[name]))
    return traces


def angular_series(order, j, N):
    # Expand the three regular propagators and use sphere moments.
    q,e = data(order)
    a = [sub(x,q[j]) for x in q]
    offsets = [x for x in a if any(x)]
    L = [dot(x,x) for x in offsets]
    vs = offsets + e
    gram = [[dot(x,y) for y in vs] for x in vs]

    @lru_cache(None)
    def sphere(m):
        # The kth entry counts occurrences of vs[k] in a product of dot products.
        n = sum(m)
        if n == 0:
            return F(1)
        if n % 2:
            return F(0)
        i = next(k for k,w in enumerate(m) if w)
        z = list(m)
        z[i] -= 1
        s = F(0)
        for k,w in enumerate(z):
            if w and gram[i][k]:
                z[k] -= 1
                s += w*gram[i][k]*sphere(tuple(z))
                z[k] += 1
        return s/(n+2)

    # dot(e[i],a[i]) vanishes at the two vertices adjacent to the soft line.
    pieces = []
    for use in product((0,1),repeat=4):
        c = prod(dot(e[i],a[i]) for i in range(4) if not use[i])
        if c:
            assert use[j] and use[(j-1)%4]
            pieces.append((use,sum(use)-2,c))
    coeff = [F(0)]*(N+1)
    for m0 in range(2*N+1):
        for m1 in range(2*N+1-m0):
            for m2 in range(2*N+1-m0-m1):
                m = (m0,m1,m2)
                degree = sum(m)
                terms = []
                for use,h,c in pieces:
                    if (degree+h)%2 or degree+h > 2*N:
                        continue
                    value = c*sphere(m+use)
                    if value:
                        terms.append(((degree+h)//2,value))
                if not terms:
                    continue
                # Expand the product of (L_i + r^2)^(-m_i-1) in r^2.
                limit = N-min(k for k,_ in terms)
                poly = [F((-2)**degree, prod(d**(v+1) for d,v in zip(L,m)))]
                for d,v in zip(L,m):
                    fac = [F(comb(v+t,t),(-d)**t) for t in range(limit+1)]
                    poly = [sum(poly[l]*fac[t-l] for l in range(min(t+1,len(poly))))
                            for t in range(limit+1)]
                for start,w in terms:
                    for k in range(N+1-start):
                        coeff[start+k] += w*poly[k]
    sphere.cache_clear()
    return coeff


def normalized(order,N):
    pieces = [angular_series(order,j,N) for j in range(4)]
    return [8*(k+3)*factorial(k+1)*sum(terms)
            for k,terms in enumerate(zip(*pieces))]

def error_interval(coeff, R, variation):
    """Enclose the normalized infinite-minus-finite difference."""
    N = len(coeff)-1
    t = F(R*R,4)
    small = F(1,2**int(7*t/5))
    assert F(8,3)**5 > 2**7 and R >= 16
    def incomplete(k):
        return factorial(k)*sum(t**i/factorial(i) for i in range(k+1))

    local = F(64*31104*(N+4)*factorial(N+2), R**(2*N+6))
    outside = 2048*small*(t*t+3*t+3)/R**4
    tails = F(0)
    value = F(0)
    for k,c in enumerate(coeff):
        term = c/R**(4+2*k)
        value += term
        ratio = (incomplete(k+1)+incomplete(k+2))/((k+3)*factorial(k+1))
        tails += abs(term)*small*ratio
    radius = variation*(local+outside)+tails
    return value-radius, value+radius


def decimal(x, places=19):
    sign = "-" if x < 0 else ""
    a,b = divmod(abs(x),10**places)
    return f"{sign}{a}.{b:0{places}d}"


def outward(lo,hi,places=19):
    assert lo <= hi
    return "[" + decimal(lo*10**places//1,places) + ", " + decimal(-(-hi*10**places//1),places) + "]"


def verify():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    traces = check_inputs()
    results = [normalized(o,10) for o in ORDERS]
    assert results[0] == results[5] and results[1] == results[3] and results[2] == results[4]
    assert [v[0] for v in results] == [6,-3,3,-3,3,6]
    answers = {}
    for name,weights in traces.items():
        coeff = [-sum(w*x for w,x in zip(weights,row)) for row in zip(*results)]
        print(name, "first three coefficients:", *coeff[:3])
        if name == "double":
            assert coeff[:3] == [-12,F(-32,3),F(75,2)]
        for R in (16,32):
            lo,hi = error_interval(coeff,R,sum(map(abs,weights)))
            assert lo < hi < 0
            assert hi-lo < F(1,10**12)
            print(f"  infinite minus finite at rho={R}:", outward(lo,hi))
            answers[name,R] = lo,hi
    return answers


if __name__ == "__main__":
    verify()
