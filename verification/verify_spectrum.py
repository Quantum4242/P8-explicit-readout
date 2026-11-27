"""Exact certificate for randomly timed uniform mixing on the eight-site path.
Run with Python 3.8+. No third-party dependencies. All proof calculations use
integers or fractions. Decimal output is for display only.
"""
from fractions import Fraction as Q
from math import factorial

SCALE = 1 << 192
TWICE_TIMES = [2, 4, 5, 7, 9, 13, 15, 17, 20, 22, 24, 26, 28, 31, 32, 36, 39]


class Interval:
    """Closed rational interval. Round every endpoint outward to a dyadic grid."""
    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        self.lo = Q((lo * SCALE) // 1, SCALE)
        self.hi = Q(-((-hi * SCALE) // 1), SCALE)
        if self.lo > self.hi:
            raise ValueError("inverted interval")

    def __add__(self, b):
        return Interval(self.lo + b.lo, self.hi + b.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, b):
        return self + (-b)

    def __mul__(self, b):
        products = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return Interval(min(products), max(products))

    def __truediv__(self, b):
        if b.lo <= 0 <= b.hi:
            raise ValueError("division by interval containing zero")
        return self * Interval(1/b.hi, 1/b.lo)


ONE = Interval(1)


def root(lo, hi):
    """Bisect x^3-3x+1 on a supplied sign-changing interval."""
    f = lambda x: x**3 - 3*x + 1
    lo, hi = Q(lo), Q(hi)
    assert f(lo)*f(hi) < 0
    for _ in range(192):
        mid = (lo + hi)/2
        if f(lo)*f(mid) < 0:
            hi = mid
        else:
            lo = mid
    return Interval(lo, hi)


def cosine(angle):
    """Taylor enclosure at angle/128 followed by seven double-angle steps."""
    x = angle / Interval(128)
    assert max(abs(x.lo), abs(x.hi)) <= 1
    term = total = ONE
    for k in range(1, 21):
        term = -(term*x*x) / Interval((2*k-1)*(2*k))
        total = total + term
    # Taylor polynomial of degree 41 (zero odd coefficient); |x| <= 1.
    error = Q(1, factorial(42))
    total = total + Interval(-error, error)
    for _ in range(7):
        total = Interval(2)*total*total - ONE
    return total


def solve(matrix):
    """Interval Gauss-Jordan on an augmented matrix, enclosing the exact solve."""
    n = len(matrix)
    for k in range(n):
        # Choose the pivot with the largest certified distance from zero.
        pivot_row = max(range(k, n), key=lambda i:
                        max(matrix[i][k].lo, -matrix[i][k].hi, 0))
        matrix[k], matrix[pivot_row] = matrix[pivot_row], matrix[k]
        pivot = matrix[k][k]
        matrix[k][k:] = [v/pivot for v in matrix[k][k:]]
        for i in range(n):
            if i != k:
                factor = matrix[i][k]
                matrix[i][k:] = [u-factor*v for u, v in
                                  zip(matrix[i][k:], matrix[k][k:])]
    return [row[-1] for row in matrix]


def main():
    a, b = root(1, 2), root(0, 1)
    energies = [a+b, a, ONE, b, -b, -ONE, -a, -(a+b)]
    times = [Q(v, 2) for v in TWICE_TIMES]
    matrix = [[ONE]*(len(times)+1)]
    for r in range(8):
        for s in range(r+1, 8):
            if r+s <= 7:  # one pair from each reflection orbit
                gap = energies[r] - energies[s]
                target = Q(-1, 8) if (s-r)%2 == 0 else Q(0)
                matrix.append([cosine(gap*Interval(t)) for t in times]
                              + [Interval(target)])
    assert len(matrix) == len(times) == 17
    weights = solve(matrix)
    for t, w in zip(times, weights):
        assert w.lo > Q(27, 1000)
        assert w.hi-w.lo < Q(1, 10**15)
        print(f"{str(t):>4}  {float((w.lo+w.hi)/2):.12f}")
    print("PASS: nonsingular matrix; all 17 exact weights exceed 27/1000.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all certificate checks execute.")
    main()
