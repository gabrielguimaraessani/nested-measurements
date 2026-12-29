"""Independent exact checks of the lower family, the four-dimensional equality and the dimension curve."""
from fractions import Fraction as Q
from itertools import combinations, permutations
import csv
import sys


def brackets(n):
    """Dyadic enclosure of the positive solution of the discounted sum."""
    if n == 1:
        return Q(1), Q(1)
    scale = 1 << 56
    lo, hi = scale, 2 * scale
    def poly(x):
        value = 1
        for k in range(1, n + 1):
            value = value*x - scale**k
        return value
    while hi - lo > 1:
        mid = (lo + hi)//2
        if poly(mid) < 0:
            lo = mid
        else:
            hi = mid
    assert poly(lo) < 0 <= poly(hi)
    return Q(lo, scale), Q(hi, scale)


def lower_family(n, c):
    """Use the lower endpoint in place of C_n and solve every eigenvector prefix by dynamic programming."""
    assert n >= 2
    b = [Q(0)]
    for _ in range(n - 1):
        b.insert(0, (1 + b[0])/c)
    assert b[0] < 1 and c <= 1 + b[0]
    for j in range(1, n):
        assert c*b[j-1] == 1 + b[j]
    a = [Q(1)]*n + [Q(0)]
    prev = {}
    for m in range(2*n):
        costs = {i: a[i]+b[m-i] for i in range(n+1) if 0 <= m-i < n}
        width = min(costs.values())
        if n-1 <= m <= 2*n-2:
            assert width == (1 if m == n-1 else b[m-n])
        if m == 0:
            prev = {0: Q(1)}
            continue
        prev = {i: max(w/width if width else Q(1),
                      min(prev[j] for j in (i, i-1) if j in prev))
                for i, w in costs.items()}
    value = min(prev.values())
    assert c <= value <= 1+b[0]
    return value


def check_rotation():
    spectrum = (Q(1), Q(-2), Q(-2), Q(-3, 2))
    def width(L):
        return max([Q(0), *L])-min([Q(0), *L])
    d = [min(width(t) for t in combinations(spectrum,4-m)) for m in range(4)]
    assert d == [3, 2, 2, 1]
    assert min(max(width(t[m:])/d[m] for m in range(4))
               for t in permutations(spectrum)) == Q(3, 2)
    # 9(3-2R)(3/2+R) = (R-1)(2R-1/2); both sides have degree two.
    poly = lambda R: 8*R**2-R-16
    for R in (Q(-1), Q(0), Q(1)):
        diff = 9*(3-2*R)*(Q(3, 2)+R)-(R-1)*(2*R-Q(1, 2))
        assert diff == -Q(5, 2)*poly(R)
    assert poly(Q(14780939566, 10**10)) < 0 < poly(Q(14780939567, 10**10))


if __name__ == '__main__':
    assert __debug__
    check_rotation()
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['n','d_odd','d_even','root_lower','root_upper','dyadic_example_eigenvector_optimum'])
    prev = Q(0)
    for n in range(1, 25):
        lo, hi = brackets(n)
        assert prev < lo and hi-lo <= Q(1, 1<<56)
        value = lower_family(n, lo) if n > 1 else Q(1)
        assert value <= hi
        out.writerow([n,2*n-1,2*n,lo,hi,value])
        prev = hi
