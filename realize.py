"""Exact inverse counting statistics for one bidirectional ring with a side path.

All rates, moments and polynomial coefficients are rational. Polynomials and
formal series are stored in ascending degree. An empty path means the bare
ring. The observed count increments only on the last ring edge.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import factorial, prod


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def rational(x):
    if isinstance(x, (Q, int, str)):
        return Q(x)
    raise TypeError("Use an integer, a Fraction or an exact decimal or fraction string")


def add(a, b, factor=1):
    v = [Q(0)]*max(len(a), len(b))
    for i, x in enumerate(a):
        v[i] += x
    for i, x in enumerate(b):
        v[i] += factor*x
    return v


def mul(a, b, size):
    return [sum((a[j]*b[i-j] for j in range(max(0, i-len(b)+1), min(len(a), i+1))), Q(0))
            for i in range(size)]


def series(a, b, size):
    """a/b through degree size-1."""
    if not b or not b[0]:
        raise ZeroDivisionError("series division at zero")
    c = []
    for i in range(size):
        tail = sum(b[j]*c[i-j] for j in range(1, min(len(b), i+1)))
        c.append(((a[i] if i < len(a) else Q(0))-tail)/b[0])
    return c


def compose(a, x, size):
    check(not x[0], "inner series constant")
    val = [Q(0)]*size
    for c in reversed(a[:size]):
        val = mul(val, x, size)
        val[0] += c
    return val


def revert(a, size):
    check(not a[0] and a[1], "reversion needs a simple zero")
    b = [Q(0), Q(1)/a[1]]
    for n in range(2, size):
        b.append(-compose(a, b, n+1)[n]/a[1])
    check(compose(a, b, size) == [0, 1]+[0]*(size-2), "inverse series")
    return b


def scaled(a, x):
    return [q*x**j for j, q in enumerate(a)]


def solve_pos(matrix, b):
    """Solve by exact symmetric elimination and certify positive definiteness."""
    n = len(matrix)
    system = [list(row)+[v] for row, v in zip(matrix, b)]
    for i in range(n):
        if system[i][i] <= 0:
            raise ValueError("The required moment block is not positive definite")
        for j in range(i+1, n):
            q = system[j][i]/system[i][i]
            for k in range(i, n+1):
                system[j][k] -= q*system[i][k]
    x = [Q(0)]*n
    for i in range(n-1, -1, -1):
        x[i] = (system[i][-1]-sum(system[i][j]*x[j] for j in range(i+1, n)))/system[i][i]
    return x


def hankel(mu, n, offset=0):
    return [list(mu[i+offset:i+offset+n]) for i in range(n)]


def quadrature(data):
    """Minimum number of positive nodes, returned as U/V = sum w/(1+x*t).

    With 2m+1 moments and full rank the final shifted block has one free
    entry. Its Schur complement is set to one. Other choices are possible.
    """
    mu = [rational(x) for x in data]
    if len(mu) < 2:
        raise ValueError("Need at least two moments")
    if not any(mu):
        return [], [Q(1)]
    rank = 0
    for n in range(1, (len(mu)+1)//2+1):
        try:
            solve_pos(hankel(mu, n), [Q(0)]*n)
        except ValueError:
            break
        rank = n
    if not rank:
        raise ValueError("A nonzero positive measure requires positive total mass")
    if len(mu) == 2*rank-1:
        block = hankel(mu, rank-1, 1)
        last = mu[rank:2*rank-1]
        x = solve_pos(block, last)
        mu.append(1+sum(a*b for a, b in zip(last, x)))
    solve_pos(hankel(mu, rank, 1), [Q(0)]*rank)
    c = solve_pos(hankel(mu, rank), [-x for x in mu[rank:2*rank]])+[Q(1)]
    V = [(-1)**j*c[rank-j] for j in range(rank+1)]
    signed = [(-1)**j*x for j, x in enumerate(mu)]
    residual = mul(signed, V, len(mu))
    if any(residual[rank:]):
        raise ValueError("The leading moment recurrence fails on the remaining data")
    U = residual[:rank]
    check(U[-1] > 0 and V[-1] > 0, "quadrature leading coefficients")
    check(series(U, V, len(mu)) == signed, "moment replay")
    return U, V


def path_rates(numerator, denominator):
    """Convert a strictly proper Stieltjes rational function to one path."""
    a, b = list(numerator), list(denominator)
    rates = []
    while a:
        check(len(a)+1 == len(b), "degrees in continued fraction")
        f = a[-1]/b[-1]
        d = add([f*x for x in b], [Q(0)]+a, -1)
        check(d.pop() == 0, "cancellation at infinity")
        g = d[-1]/a[-1]
        check(f > 0 and g > 0, "nonpositive path rate")
        rates.append((f, g))
        a = add([g*x for x in a], d, -1)
        check(a.pop() == 0, "second cancellation at infinity")
        b = d
    return tuple(rates)


def transfer(path):
    """Return H_1 from H_i = a_i (1+H_{i+1}) / (b_i+z(1+H_{i+1}))."""
    a, b = [], [Q(1)]
    for forward, back in reversed(path):
        t = add(a, b)
        a, b = [forward*x for x in t], add([back*x for x in b], [Q(0)]+t)
    return a, b


def determinants(u, w):
    """P and R_0 for a bare ring. Parallel channels are kept at n=2."""
    def continuant(start, end):
        old, cur = [], [Q(1)]
        for i in range(start, end):
            nxt = add([Q(0)]+cur, cur, u[i]+w[i-1])
            old, cur = cur, add(nxt, old, -u[i-1]*w[i-1])
        return cur
    n = len(u)
    P = add(continuant(0, n), continuant(1, n-1), -u[-1]*w[-1])
    P[0] -= prod(u)+prod(w)
    check(P[0] == 0 and P[1] > 0, "ring characteristic polynomial")
    return tuple(P), tuple(continuant(1, n))


@dataclass(frozen=True)
class Ring:
    forward: tuple
    reverse: tuple
    original_mean: Q
    P: tuple
    R: tuple

    @classmethod
    def from_rates(cls, forward, reverse):
        """Use unit bare current. Multiply all returned rates by original_mean to undo."""
        u, w = (tuple(map(rational, x)) for x in (forward, reverse))
        if len(u) < 2 or len(u) != len(w) or min(u+w) <= 0 or prod(u) <= prod(w):
            raise ValueError("Positive rates, positive affinity and period at least two required")
        P0, _ = determinants(u, w)
        j = (prod(u)-prod(w))/P0[1]
        u, w = (tuple(v/j for v in seq) for seq in (u, w))
        P, R = determinants(u, w)
        check(P[1] == prod(u)-prod(w), "time normalization")
        return cls(u, w, j, P, R)

    @property
    def pi(self):
        return self.R[0]/self.P[1]

    @property
    def coth(self):
        return (prod(self.forward)+prod(self.reverse))/self.P[1]

    def g(self, size):
        return [Q(0)]+[(self.coth if j % 2 == 0 else Q(1))/factorial(j) for j in range(1, size)]


def cumulants(ring, path, order):
    """Reconstruct cumulants by the Schur complement, independently of targets."""
    size = order+1
    a, b = transfer(path)
    H = series(a, b, order)
    rhs = add(ring.P, [Q(0)]+mul(ring.R, H, order))
    inv = revert([x/ring.P[1] for x in rhs], size)
    generator = compose(inv, ring.g(size), size)
    return tuple(generator[j]*factorial(j) for j in range(1, size))


def moments(ring, rho, fano, ratios):
    """The data vector is (C3/C1, C4/C2, C5/C1, ...)."""
    rho, fano = rational(rho), rational(fano)
    ratios = tuple(map(rational, ratios))
    if not (0 < rho <= 1 and fano > 0 and ratios):
        raise ValueError("Need 0 < rho <= 1, F > 0 and at least one higher ratio")
    e = 2/fano
    n = len(ratios)+2
    series_t = [Q(0), Q(1), Q(1)]
    for j, y in enumerate(ratios, 3):
        series_t.append(y*e**(j-1)*(fano if j % 2 == 0 else 1)/factorial(j))
    B = revert(series_t, n+1)
    source = compose(ring.g(n+1), [e*v for v in B], n+1)
    term = [v/e for v in source[1:]]
    term = add(term, scaled(ring.P[1:], e*rho), -rho/ring.P[1])
    normalizer = [x/ring.R[0] for x in scaled(ring.R, e*rho)]
    M = series(term, normalizer, n)
    check(M[0] == 1-rho, "stationary mass")
    return tuple((-1)**j*x for j, x in enumerate(M))


def synthesize(ring, rho, fano, ratios):
    """Return the shortest side path or raise ValueError for infeasible data."""
    rho, fano = rational(rho), rational(fano)
    y = tuple(map(rational, ratios))
    mu = moments(ring, rho, fano, y)
    U, V = quadrature(mu)
    scale = fano/(2*rho)
    path = path_rates([x/(rho*ring.pi) for x in scaled(U, scale)], scaled(V, scale))
    target = (rho, rho*fano)+tuple(rho*v*(1 if j % 2 else fano) for j, v in enumerate(y, 3))
    check(cumulants(ring, path, len(target)) == target, "cumulant replay")
    return path


def search(ring, ratios, rho=None, start=1, steps=64):
    """Find an exact rational construction by increasing F. This does not minimize F."""
    y = tuple(map(rational, ratios))
    m = (len(y)+3)//2
    rho = Q(1, m+1) if rho is None else rational(rho)
    if not y or not (0 < rho < Q(1, m)) or rational(start) <= 0:
        raise ValueError("For the guaranteed search use 0 < rho < 1/ceil(L/2) and F > 0")
    f = rational(start)
    for _ in range(steps):
        try:
            return rho, f, synthesize(ring, rho, f, y)
        except ValueError:
            f *= 2
    raise ArithmeticError("Increase the number of search steps")


if __name__ == "__main__":
    import sys
    values = sys.argv[1:] or ["0", "2/25"]
    base = Ring.from_rates([6]*3, [3]*3)
    mean, F, side = search(base, values)
    print("Mean fraction", mean, "Fano factor", F)
    for i, (a, b) in enumerate(side, 1):
        print("Side edge", i, "outward", a, "inward", b)
    print("Cumulants", " ".join(map(str, cumulants(base, side, len(values)+2))))
