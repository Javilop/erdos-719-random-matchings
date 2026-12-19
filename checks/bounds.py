"""Directed bounds for the six comparisons in Section 13."""
from math import isqrt

ROWS = (
    (3, 283, 451, 3, 4),
    (4, 221, 370, 16, 27),
    (4, 502000, 760000, 20, 21),
)


def bracket(kind, k, d, length=65536, q=1 << 40):
    """Integer numerators and a shared denominator."""
    if kind not in ("local", "average") or k < 2 or d < 2 or length < 2 or q < 1:
        raise ValueError("parameters")
    a = k-1
    end = length**a
    lo, hi = 0, q
    for i in range(1, length):
        z = i**a
        p = 2*(end-z)
        w = d*z
        if kind == "local":
            top = w
            base = w+p
            m = isqrt(a*a*p*(8*(d-2)*z+p)*q*q//(8*k))
        else:
            top = 2*w
            base = 2*w+k*p
            m = isqrt((k*k*p*p+4*a*p*w)*q*q)
        den = base*q+m
        lo += q*q*top//(den+1)
        hi += (q*q*top+den-1)//den
    return lo, hi, length*q


def verify():
    for k, d1, d2, num, den in ROWS:
        for kind, d in (("local", d1), ("average", d2)):
            lo, hi, base = bracket(kind, k, d)
            if not (0 < lo < hi <= base and den*lo > num*base):
                raise ArithmeticError("target or rounding")
            print(f"{kind:7s} k={k} D={d} [{lo},{hi}]/{base} > {num}/{den}")
            # The first four comparisons are also separated at the preceding integer.
            if den in (4, 27):
                if not bracket(kind, k, d-1)[1]*den < num*base:
                    raise ArithmeticError("neighbour")
    print("Integral bounds: 6 strict lower comparisons, 4 upper comparisons")
