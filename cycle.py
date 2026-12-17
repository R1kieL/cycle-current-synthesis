"""Finite-order inverse current statistics for one cycle with arbitrary trees.

The data tuple is (F, S, K, C5/C1, C6/C2, ...), truncated at any L >= 2.
Time units give C1 = 1.  For n ring sites set f = coth(A/(2*n))/n.
With n=None the ring length is unrestricted and f = 2/A.
All decisions on rational inputs use exact fractions. No tolerance is used.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import factorial

from realize import (rational, solve_pos, hankel, quadrature, path_rates, transfer,
                     revert, compose, series, check)


def target(data):
    values = tuple(map(rational, data))
    if not values or values[0] <= 0:
        raise ValueError("Start with F > 0")
    return (Q(1), values[0])+tuple(x if j % 2 else values[0]*x
                                   for j, x in enumerate(values[1:], 3))


def ratios(c):
    if len(c) < 2 or c[0] <= 0 or c[1] <= 0:
        raise ValueError("Need positive mean and variance")
    return tuple(v/(c[0] if i == 2 or i % 2 else c[1]) for i, v in enumerate(c[1:], 2))


def base(n):
    if n is None:
        return Q(0)
    if not isinstance(n, int) or n < 2:
        raise ValueError("Ring length must be an integer of at least two, or None")
    return Q(1, n)


@dataclass(frozen=True)
class Pencil:
    """The signed moments are constant + f*slope, with f_min = 1/n or 0."""
    n: object
    constant: tuple
    slope: tuple

    @classmethod
    def from_data(cls, n, data):
        b = base(n)**2
        c = target(data)
        size = len(c)+1
        B = revert([Q(0)]+[v/factorial(j) for j, v in enumerate(c, 1)], size)
        odd = [b**(j//2)/factorial(j) if j % 2 else Q(0) for j in range(size)]
        even = [b**(j//2-1)/factorial(j) if j and not j % 2 else Q(0) for j in range(size)]

        def coeff(seq):
            return tuple((-1)**j*x for j, x in enumerate(compose(seq, B, size)[1:]))
        return cls(n, coeff(odd), coeff(even))

    def at(self, f):
        f = rational(f)
        if f < base(self.n):
            raise ValueError("f must be at least its infinite-affinity limit")
        return tuple(a+f*b for a, b in zip(self.constant, self.slope))

    def threshold(self, bits=80):
        """Bracket the first loss of strict positivity, in f, by bisection.

        A finite-n endpoint may be attained. The bracket alone does not
        decide endpoint membership. Use construct for an exact rational f.
        """
        lo = base(self.n)
        hi = 2*self.constant[1]  # The Fano factor, where mu_1 = 0.
        if not strict(self.at(lo)):
            raise ValueError("No positive finite affinity can work")
        check(hi > lo and not strict(self.at(hi)), "affinity bracket")
        for _ in range(bits):
            x = (hi+lo)/2
            if strict(self.at(x)):
                lo = x
            else:
                hi = x
        return lo, hi


def positive(block):
    try:
        solve_pos(block, [Q(0)]*len(block))
        return True
    except ValueError:
        return False


def strict(mu):
    return (positive(hankel(mu, (len(mu)+1)//2)) and
            positive(hankel(mu, len(mu)//2, 1)))


def atom(mu):
    """Maximal removable mass in the unshifted matrix for realizable data.

    Regress 1 on x, x^2, ... with the largest nonsingular leading block.
    Infeasible inputs are rejected by the subsequent exact moment replay.
    """
    p = (len(mu)+1)//2
    for j in range(p-1, 0, -1):
        b = mu[1:j+1]
        try:
            x = solve_pos(hankel(mu, j, 2), b)
        except ValueError:
            continue
        return mu[0]-sum(u*v for u, v in zip(x, b))
    return mu[0]


def split_moments(mu):
    """Return delta > 0 and a shortest path for the remaining signed series."""
    mu = tuple(map(rational, mu))
    if len(mu) < 2 or mu[0] != 1:
        raise ValueError("Need at least two moments and unit mass")
    d = atom(mu)
    if not 0 < d <= 1:
        raise ValueError("No positive zero atom is possible")
    if len(mu) % 2 == 0 and strict(mu):
        d /= 2
    U, V = quadrature((1-d,)+mu[1:])
    side = path_rates([x/d for x in U], V)
    h = series(*transfer(side), len(mu))
    h[0] += 1
    check(tuple(d*(-1)**j*x for j, x in enumerate(h)) == mu, "zero atom and path")
    return d, side


@dataclass(frozen=True)
class Network:
    n: int
    u: Q
    w: Q
    path: tuple
    delta: Q

    @property
    def order(self):
        return self.n*(len(self.path)+1)

    def edges(self):
        """Generators use (source, destination, rate, signed increment)."""
        n = self.n
        for i in range(n):
            j = (i+1) % n
            yield i, j, self.u, int(j == 0)
            yield j, i, self.w, -int(j == 0)
            prev = i
            for r, (a, b) in enumerate(self.path, 1):
                node = r*n+i
                yield prev, node, a, 0
                yield node, prev, b, 0
                prev = node


def construct(n, f, data):
    """Build a finite ring with identical side paths, or raise ValueError."""
    f = rational(f)
    if n is None or f <= base(n):
        raise ValueError("Use a finite ring and f > 1/n")
    pencil = Pencil.from_data(n, data)
    d, side = split_moments(pencil.at(f))
    return Network(n, n*(n*f+1)/(2*d), n*(n*f-1)/(2*d), side, d)


def attainable(n, f, data):
    """Fix n and/or affinity. None for either parameter leaves it free."""
    pencil = Pencil.from_data(n, data)
    if f is None:
        return strict(pencil.at(base(n)))
    f = rational(f)
    if f <= base(n):
        raise ValueError("Need f > 1/n, or f > 0 for unrestricted n")
    mu = pencil.at(f)
    if n is None:
        return strict(mu)
    try:
        split_moments(mu)
        return True
    except ValueError:
        return False


def at_affinity(n, affinity, data, steps=512):
    """Exact decision for a rational A, using strict rational enclosures for f.

    A finite cutoff fails explicitly if the enclosures do not decide a sign.
    The input here is A itself, while construct() takes f.
    """
    A = rational(affinity)
    if A <= 0:
        raise ValueError("A must be positive")
    if n is None:
        return attainable(None, 2/A, data)
    pencil = Pencil.from_data(n, data)
    x = A/n
    term, partial = Q(1), Q(1)
    for k in range(1, steps+1):
        term *= x/k
        partial += term
        if (k & (k-1)) and k < steps:
            continue
        # exp(x) is strictly greater than partial, smaller than the
        # geometric tail estimate when the next ratios are below one.
        high = (1+2/(partial-1))/n
        if strict(pencil.at(high)):
            return True
        low = Q(1, n)
        if x < k+2:
            upper_exp = partial+term*x/(k+1)/(1-x/(k+2))
            low = (1+2/(upper_exp-1))/n
        if not strict(pencil.at(low)):
            return False
    raise ArithmeticError("Increase the exponential enclosure steps")


def minimum_period(data, limit=2**30, affinity=None):
    """Smallest ring length at a free affinity, or at a specified rational A.

    The limit is a guard on the search. A larger limit may be supplied.
    """
    data = tuple(data)

    def works(n):
        return attainable(n, None, data) if affinity is None else at_affinity(n, affinity, data)

    if not works(None):
        raise ValueError("No ring length works under the specified conditions")
    if limit < 2:
        raise ValueError("The search limit must allow two sites")
    lo, hi = 1, 2
    while not works(hi):
        if hi == limit:
            raise ArithmeticError("Increase the period search limit")
        lo, hi = hi, min(2*hi, limit)
    while hi-lo > 1:
        n = (lo+hi)//2
        if works(n):
            hi = n
        else:
            lo = n
    return hi


def fourth(n, f, F, S):
    """Strict ceiling on S and conditional floor on K, for F > f.

    f=None means unrestricted affinity. The floor is attained only for
    finite n AND fixed finite affinity. Test S < ceiling separately.
    """
    g = base(n)
    if f is not None and rational(f) <= g:
        raise ValueError("Use f > 1/n for finite driving, or None for free affinity")
    f = g if f is None else rational(f)
    b, F, S = g*g, rational(F), rational(S)
    if F <= f:
        raise ValueError("The conditional floor is defined for F > f")
    d, s = F-f, S-b
    return (b+3*(F*F-f*f)/2,
            b-3*d*(F*F-b)/F+(4*d/F-2)*s+4*s*s/(3*F*d))


if __name__ == "__main__":
    import argparse
    import re
    import sys
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("values", nargs="*", help="F S K C5/C1 C6/C2 ... (integers or fraction strings)")
    parser.add_argument("--n", type=int, help="number of sites on the cycle")
    parser.add_argument("--f", help="coth(A/(2n))/n, or 2/A when --n is omitted")
    parser.add_argument("--affinity", help="A as a rational number, instead of --f")
    # argparse otherwise mistakes negative fractions and exponents for options.
    args = parser.parse_args([" "+s if re.match(r"^-(?:\d|\.\d)", s) else s for s in sys.argv[1:]])
    data = args.values or ["2", "0", "2/25"]
    n, f = args.n, args.f
    try:
        if args.affinity is not None:
            if f is not None:
                parser.error("Choose either --f or --affinity")
            ok = at_affinity(n, args.affinity, data)
            print("Attainable" if ok else "Excluded")
            if ok and n is None:
                print("Smallest number of ring sites", minimum_period(data, affinity=args.affinity))
            raise SystemExit(0)
        ok = attainable(n, f, data)
        print("Attainable" if ok else "Excluded")
        if ok and n is None and f is None:
            n = minimum_period(data)
            print("Smallest number of ring sites at a free affinity", n)
        if ok and f is None:
            l, h = Pencil.from_data(n, data).threshold(50)
            print("Threshold for f in", l, h)
            f = (l+base(n))/2
            if f == base(n):
                f = (Pencil.from_data(n, data).threshold(256)[0]+base(n))/2
                if f == base(n):
                    raise ArithmeticError("Increase threshold precision")
            for cap in (100, 1000, 10000, 1000000):
                simpler = f.limit_denominator(cap)
                if base(n) < simpler < l:
                    f = simpler
                    break
            print("Example with f =", f)
        if ok and n is not None:
            m = construct(n, f, data)
            print("Ring rates", m.u, m.w)
            for j, (a, b) in enumerate(m.path, 1):
                print("Side edge at every ring site", j, "outward", a, "inward", b)
            print("States in this construction", m.order)
            if m.order <= 400 and len(data) <= 12:
                from generator import count
                graph = ((m.order-1-i, m.order-1-j, r, s) for i, j, r, s in m.edges())
                c = count(m.order, graph, len(data)+1)
                check(c == target(data), "independent generator")
                print("Direct generator cumulants", *c)
    except ValueError as e:
        parser.error(str(e))
