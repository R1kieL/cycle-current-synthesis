"""Two fixed graphs with nearly identical finite records and different K.

Only rates from ring sites to rare leaves differ. The parameter R lengthens
their lifetimes. All formulae below use exact fractions, including the
total-variation upper bound for a stationary marked record of duration T.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import prod
from cycle import Network, Pencil, target, minimum_period, strict
from realize import check, path_rates, quadrature, rational
from generator import count

N, F0, MASS = 103, Q(1001, 103*999), Q(1, 4)
DATA = (("1/4", 0, "-9/50"), ("1/4", 0, 1))
X = (1, 2, 3, 10**8)


@dataclass(frozen=True)
class Pair:
    core: Network
    # Each triple consists of a common return rate and two alternative entry rates.
    leaves: tuple

    @property
    def order(self):
        return self.core.order+self.core.n*len(self.leaves)

    def edges(self, case):
        if case not in (0, 1):
            raise ValueError("Choose case 0 or 1")
        yield from self.core.edges()
        for j, e in enumerate(self.leaves):
            for i in range(self.core.n):
                v = self.core.order+j*self.core.n+i
                yield i, v, e[case+1], 0
                yield v, i, e[0], 0

    def bound(self, duration):
        T = rational(duration)
        if T < 0:
            raise ValueError("Use a nonnegative duration")
        start = self.core.delta*sum(abs(a-b)/beta for beta, a, b in self.leaves)/2
        rate = sum(abs(a-b) for _, a, b in self.leaves)
        return min(Q(1), start+T*rate)

    def direct(self, case):
        edges = [(self.order-1-i, self.order-1-j, r, mark) for i, j, r, mark in self.edges(case)]
        return count(self.order, edges, 4)


def models(R=1000):
    """A rational common two-step path and four long-time scales per site."""
    R = rational(R)
    if R < 1:
        raise ValueError("Use R >= 1")
    low, high = [Pencil.from_data(N, x).at(F0) for x in DATA]
    diff = high[3]-low[3]
    check(low[:3] == high[:3] and diff == Q(59, 4800), "target change")
    co = [diff/prod(x-y for y in X if y != x) for x in X]
    w0 = [(max(0, -c)+Q(1, 10**12*x**3))/R**3 for x, c in zip(X, co)]
    w1 = [w+c/R**3 for w, c in zip(w0, co)]
    check(min(w0+w1) > 0, "positive rare weights")
    z = [R*x for x in X]

    def residual(mu, weights):
        return tuple(a-sum(w*x**j for w, x in zip(weights, z))-(MASS if j == 0 else 0)
                     for j, a in enumerate(mu))
    reg = residual(low, w0)
    check(reg == residual(high, w1) and strict(reg), "identical strict regular data")
    num, den = quadrature(reg)
    path = path_rates([v/MASS for v in num], den)
    check(len(path) == 2, "two common path states")
    ring = Network(N, N*(N*F0+1)/(2*MASS), N*(N*F0-1)/(2*MASS), path, MASS)
    leaves = tuple((1/x, a/(MASS*x), b/(MASS*x)) for x, a, b in zip(z, w0, w1))
    return Pair(ring, leaves)


def verify():
    pair = models(1000)
    check(pair.order == 721 and pair.core.u/pair.core.w == 1000, "common network")
    check(pair.bound(10**12) < Q(6, 10**10), "finite-record bound")
    for i in (0, 1):
        check(minimum_period(DATA[i]) == (103, 5)[i], "contrasting minimum periods")
        check(pair.direct(i) == target(DATA[i]), "full rare graph")
    print("Two 721-state generators, exact different K, record TV bound", float(pair.bound(10**12)))


if __name__ == "__main__":
    verify()
