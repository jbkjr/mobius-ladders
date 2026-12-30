from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt

if not __debug__:
    raise RuntimeError("assertions required")


T = Q(26, 25)
EMAX = Q(421, 1000)
CAP = Q(499, 100)
C = Q(68, 125)
ROOT_STEPS = 36
SQRT_SCALE = 2**36


def first_positive_to_negative_root(polynomial, low, high):
    assert polynomial(low) > 0 and polynomial(high) < 0
    for _ in range(ROOT_STEPS):
        mid = (low + high) / 2
        if polynomial(mid) > 0:
            low = mid
        else:
            high = mid
    return low, high


def j(x):
    return x * (1 - x) * (1 + T - x)**4


J_LO, J_HI = first_positive_to_negative_root(
    lambda x: 1 + T - (7 + 2*T)*x + 6*x*x,
    Q(0), EMAX,
)
J_PEAK = J_HI * (1 - J_LO) * (1 + T - J_LO)**4


def j_upper(low, high):
    if high <= J_LO:
        return j(high)
    if low >= J_HI:
        return j(low)
    return J_PEAK


def rhs_bracket(r):
    return 5 + (4/T)*(1-r)**2/(1+r*r)


def rhs_r(r):
    return r * rhs_bracket(r)**4


R_LO, R_HI = first_positive_to_negative_root(
    lambda r: 115*(1 + 2*r*r + r**4) - 500*r + 300*r**3,
    Q(0), Q(1, 2),
)
R_PEAK = R_HI * rhs_bracket(R_LO)**4


@lru_cache(maxsize=32_768)
def rhs_r_upper(low, high):
    endpoints = max(rhs_r(low), rhs_r(high))
    if high < R_LO or low > R_HI:
        return endpoints
    return max(endpoints, R_PEAK)


def sqrt_lower(x):
    return Q(isqrt((x.numerator * SQRT_SCALE**2) // x.denominator), SQRT_SCALE)


def f_upper(e0, e1, w0, w1):
    x0, x1 = e0*w0, e1*w1
    positive = j_upper(x0, x1)
    if x0 == 0:
        return positive

    upper_branch_inner = 1 + x0 - C*x0/(1+x0)
    # At fixed e the other branch is increasing in w. At w=w0,
    # write its inner expression as z + M/z - M with z=1+e*w0.
    m = C * (Q(41, 40) - Q(5, 8)*w0**4) / w0**2
    z0, z1 = 1+x0, 1+e1*w0
    if z0*z0 >= m:
        lower_branch_inner = z0 + m/z0 - m
    elif z1*z1 <= m:
        lower_branch_inner = z1 + m/z1 - m
    else:
        lower_branch_inner = 2*sqrt_lower(m) - m
    inner = max(0, min(upper_branch_inner, lower_branch_inner))
    return positive - x0*inner**5


def weight(u, r):
    a = 1-u**4
    b = 1-(u*r)**4
    return a/(a+b) if a+b else Q(1, 2)


def bound(box):
    (e0, e1), (u0, u1), (r0, r1) = box
    v0, v1 = u0*r0, u1*r1
    a0, b0 = 1-u0**4, 1-v0**4
    if a0+b0 < 1:
        return None
    harmonic_upper = a0*b0/(a0+b0)
    base = CAP + 10*e0**4
    gu = base - f_upper(e0, e1, u0, u1)
    gv = base - f_upper(e0, e1, v0, v1)
    mix_lo = weight(u1, r0)
    mix_hi = weight(u0, r1)
    minimum = min(gu + mix_lo*(gv-gu), gu + mix_hi*(gv-gu))
    rhs = 5*e1**6*u1*u1 * rhs_r_upper(r0, r1) * harmonic_upper
    return minimum - rhs


def f_point(e, w):
    if w == 0:
        return Q(0)
    x = e*w
    h = max(w*w, Q(41, 40) - Q(5, 8)*w**4)
    return j(x) - x*max(0, 1+x-C*e*h/(w*(1+x)))**5


def residual(e, u, r, cap):
    v = u*r
    a, b = 1-u**4, 1-v**4
    assert a+b >= 1
    base = cap+10*e**4
    return b*(base-f_point(e, u)) + a*(base-f_point(e, v)) - 5*e**6*u*u*rhs_r(r)*a*b


def negative_control():
    mutant = Q(24, 5)
    for e, u, r in product(
        (Q(2, 5), Q(21, 50), EMAX),
        (Q(n, 20) for n in range(10, 19)),
        (Q(n, 20) for n in range(0, 21)),
    ):
        if u**4 + (u*r)**4 <= 1 and residual(e, u, r, mutant) < 0:
            assert residual(e, u, r, CAP) > 0
            print(f"negative control B constant {mutant}: exact violation at e={e}, u={u}, r={r}")
            return
    raise AssertionError("negative control had no violation")


def verify():
    todo = [(((Q(0), EMAX), (Q(0), Q(1)), (Q(0), Q(1))), 0)]
    accepted = discarded = max_depth = 0
    margin = None
    while todo:
        box, depth = todo.pop()
        max_depth = max(max_depth, depth)
        lower = bound(box)
        if lower is None:
            discarded += 1
            continue
        if lower >= 0:
            accepted += 1
            margin = lower if margin is None else min(margin, lower)
            continue
        if depth >= 60:
            raise AssertionError(f"unresolved rational box: {box}, lower bound {lower}")
        coordinate = max(range(3), key=lambda n: (12, 2, 2)[n] * (box[n][1] - box[n][0]))
        low, high = box[coordinate]
        mid = (low + high) / 2
        todo.append((box[:coordinate] + ((mid, high),) + box[coordinate+1:], depth+1))
        todo.append((box[:coordinate] + ((low, mid),) + box[coordinate+1:], depth+1))
    assert accepted and discarded and margin is not None
    print(f"accepted={accepted}, outside_domain={discarded}, max_depth={max_depth}")
    print(f"least accepted normalized margin >= {margin.numerator * 10**12 // margin.denominator}/10^12")


def main():
    negative_control()
    verify()
    print("exact rational subdivision verified the full feasible domain")


if __name__ == "__main__":
    main()
