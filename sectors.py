"""Enumerate both odd-end choices, momentum routing and all scale cells."""
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

source = run_path(str(Path(__file__).with_name("cutoff.py")))
P, E, H, orders = (source[k] for k in ("P", "E", "H", "ORDERS"))
add, sub, dot = (source[k] for k in ("add", "sub", "dot"))
zero = (0,)*5
k = (1,0,0,0,0)
momenta = [(0,)+p for p in P]
# Momenta are affine expressions n * loop momentum + external offset.
# 0 denotes antighost b, 1 denotes ghost c.


def minus(v):
    return sub(zero, v)


def trees(labels):
    if len(labels)==1:
        yield labels[0]
    for i in range(1,len(labels)):
        for l in trees(labels[:i]):
            for r in trees(labels[i:]):
                yield (l, r)


def leaves(t):
    return (t,) if isinstance(t,int) else leaves(t[0])+leaves(t[1])


def shuffle(a, b):
    # All strict rankings consistent with the two children.
    for slots in combinations(range(len(a)+len(b)),len(a)):
        x,y = iter(a),iter(b)
        yield tuple(next(x) if j in slots else next(y) for j in range(len(a)+len(b)))


def open_tree(t, ends):
    assert sorted(i for i,p in ends) == [0,1]
    if isinstance(t,int):
        b,c = sorted(ends)
        assert add(add(b[1],c[1]),momenta[t]) == zero
        yield (t,), {t:b[1]}, [()], 1 if ends[0][0]==0 else -1
        return
    l,r = t
    for i in (0,1):
        # One old end is left and one right. The new ends are prepended.
        a = next(z for z in ends if z[0]==1-i)
        b = next(z for z in ends if z[0]==i)
        split = 1 if ends[0]==a else -1
        line = 1 if i==1 else -1
        q = minus(a[1])
        for j in leaves(l):
            q = sub(q,momenta[j])
        for u,s,us,w in open_tree(l,((i,q),a)):
            for v,h,vs,z in open_tree(r,((1-i,minus(q)),b)):
                path = u+v if i==1 else v+u
                incoming = s | h
                join = v[0] if i==1 else u[0]
                assert incoming[join] == (minus(q) if i==1 else q)
                ranks = [a+(join,) for x in us for y in vs for a in shuffle(x,y)]
                yield path, incoming, ranks, -split*line*w*z


def verify():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    counts = Counter()
    signs = Counter()
    shapes = Counter()
    for assignment in permutations(range(4)):
        for n,t in enumerate(trees(assignment)):
            for i in (0,1):
                start = ((i,k),(1-i,minus(k)))
                for word, qs, cells, sign in open_tree(t,start):
                    sign *= 1 if i==1 else -1
                    assert sign == -1
                    shapes[n] += 1
                    pos = word.index(0)
                    route = word[pos:]+word[:pos]
                    q,e = source["data"](route)
                    for j,label in enumerate(route):
                        # Translate cyclic loop origins. Transverse products
                        # use either endpoint of the same external vertex.
                        assert sub(qs[label],qs[0]) == (0,)+q[j]
                        assert dot(e[j],q[j]) == dot(e[j],q[(j+1)%4])
                    for cell in cells:
                        key = route,cell+(word[0],)
                        counts[key] += 1
                        signs[key] += sign
    assert shapes == {n:384 for n in range(5)}
    assert len(counts)==144
    for route in orders:
        for rank in permutations(range(4)):
            assert counts[route,rank] == 16 and signs[route,rank] == -16
    print("Five trees, 1920 contractions, 2304 ranked contractions verified.")
    print("All 144 cycle/rank cells have weight -1 and correct affine momentum routing.")


if __name__ == "__main__":
    verify()
