"""Direct tests of the finite configurations and identities in the article."""
from fractions import Fraction as F
from itertools import combinations as choose, product
from math import comb
from paths import need, mass


def h6(t):
    if len(set(t)) < 3:
        return False
    cyclic = [v for v in t if v < 5]
    return sum((u-v) % 5 in (1, 4) for u, v in choose(cyclic, 2)) == 1


def bad4(labels):
    marks = sum(h6(t) for t in choose(labels, 3))
    # A triple whose labels coincide has not yet been decided.
    possible = sum(len(set(t)) == 1 for t in choose(labels, 3))
    return marks+possible > 2


def cyclic(t):
    return any(t.count(i) == 3 or (t.count(i) == 2 and (i+1) % 3 in t)
               for i in range(3))


def test_cuts():
    need(sum(cyclic(t) for t in product(range(3), repeat=3)) == 12, "cyclic probability")
    for t in product(range(3), repeat=4):
        need(any(cyclic(s) for s in choose(t, 3)), "cyclic cover")
    need(sum(h6(t) for t in product(range(6), repeat=3)) == 60, "H6 probability")
    seen = 0
    for t in product(range(6), repeat=4):
        if len(set(t)) > 1:
            need(not bad4(t), "H6 cap")
            seen += 1
    print("Cyclic assignments: 81 | first nonconstant H6 assignments:", seen)


def glued():
    for n in list(range(8, 24))+[376, 377, 100000]:
        t = [None, None, None, F(0)]
        for j in (2, 1, 0):
            t[j] = (1-(3-j)*t[j+1])/(n-6+j)
        need(all(0 <= x <= F(1, n-6) for x in t), "glued weights")
        counts = [comb(3, j)*comb(n-3, 4-j) for j in range(4)]
        Y = F(5, 2)+mass(a*x for a, x in zip(counts, t))
        E = F(5, 4)+mass(a*x*x for a, x in zip(counts, t))
        need(Y*4 == comb(n, 3)+9, "perfect packing")
        need(E/Y <= F(1, n-6)+F(5, comb(n, 3)+9), "energy")
        if n >= 377:
            need(E*370 < Y, "average condition")
        if n <= 14:
            loads = {}
            for points in (tuple(range(n)), (0, 1, 2, n, n+1)):
                for row in choose(points, 4):
                    w = t[sum(v < 3 for v in row)] if max(row) < n else F(1, 2)
                    for face in choose(row, 3):
                        loads[face] = loads.get(face, F(0))+w
            need(len(loads) == comb(n, 3)+9 and set(loads.values()) == {F(1)}, "direct loads")
    print("Glued families: 19 orders, 7 direct face sums")


def verify():
    test_cuts()
    glued()
    count = 0
    for a in range(200):
        c = F(a+1, 201)
        for k in (F(2), F(5, 2), F(3), F(4), F(8), F(103, 7)):
            x = (1-c)**2/(c*(k-c))
            g = (1-c)/(2*(k-c))
            t = 1-g+x/(4*g)
            need(t >= 1 and 0 < g < 1 and 1-k*g == t*c, "charge")
            need(4*g*(g+t-1) == x, "threshold")
            need((2/c-2-k*x)**2 == k*k*x*x+4*(k-1)*x and 2/c >= 2+k*x, "root")
            count += 1
    print("Rational threshold identities:", count)
