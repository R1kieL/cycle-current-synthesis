"""Uncertainty of S for the six-state null in the observation paper.

A lower bound on the largest six-state K uses a rational six-state graph.
An upper bound comes from a comparison of the positive spectral measure
to its one-leaf rule. The maximum has a finite algebraic description.
"""

from dataclasses import dataclass
from fractions import Fraction as R
from math import prod

import sampling as obs
from budget import Box, interval
from cycle import ratios
from generator import count
from kinetics import dyadic, peak
from realize import check, rational

Q = obs.Q
CAP = obs.CAP
S0 = obs.S
TOL = R("1e-5")


@dataclass(frozen=True)
class Triangle:
    flux: tuple
    sites: tuple
    leaves: tuple

    @property
    def graph(self):
        if prod(self.flux) != Q or sum(self.sites) != 1:
            raise ValueError("Check affinity and normalization")
        d = [p - sum(w for w, x in row) for p, row in zip(self.sites, self.leaves, strict=True)]
        if min(d) <= 0:
            raise ValueError("Nonpositive root mass")
        links = []
        c = 3
        for i, (u, leaf) in enumerate(zip(self.flux, self.leaves, strict=True)):
            j = (i + 1) % 3
            links.extend(
                [
                    (i, j, 1 / (d[i] * (1 - u)), int(j == 0)),
                    (j, i, u / (d[j] * (1 - u)), -int(j == 0)),
                ]
            )
            for w, x in leaf:
                links.extend([(i, c, w / (d[i] * x), 0), (c, i, 1 / x, 0)])
                c += 1
        check(min(v for i, j, v, t in links) > 0, "positive edges")
        return c, links

    def y(self, i):
        prev, nxt = self.flux[(i - 1) % 3], self.flux[i]

        def C(u):
            return (1 - u) * (1 - Q / u) / (1 - Q)

        return self.sites[(i + 1) % 3] * C(nxt) + self.sites[(i - 1) % 3] * C(prev)


def baseline(shift=0):
    """Six states at the exact lower observations F=3, S=49/4+shift."""
    shift = rational(shift)
    u = R(".484486")
    p = R(".356067")
    d = R(".00029335")
    x = R("1.024765")
    ring = (u, Q / u**2, u)
    sites = (p, (1 - p) / 2, (1 - p) / 2)
    tmp = Triangle(ring, sites, ())
    y = [tmp.y(i) for i in range(3)]
    D = prod(1 - t for t in ring) / (1 - Q)
    total = R(7, 8) + sum(a * b for a, b in zip(sites, y, strict=True)) / 2
    m0 = (p - d) * x
    m1 = (total - m0) / 2
    s1 = (R(3, 4) - shift / 6 - D * prod(sites) + y[0] * m0 + (y[1] + y[2]) * m1 - x * m0) / 2
    leaf = ((m1 * m1 / s1, s1 / m1),)
    return Triangle(ring, sites, (((p - d, x),), leaf, leaf))


def add_leaf(base, T, site=2):
    """Hold F and every site probability fixed, set K to 100.

    Existing leaves keep their individual return times. Only the entry
    edge at one leaf and the outgoing rates at its parent change.
    """
    T = rational(T)
    a, x = base.leaves[site][0]
    k0 = obs.fourth(base.graph)
    D = (100 - k0) / (8 * (T + x - base.y(site) - R(25, 4)))
    if not T > x or not D > 0:
        raise ValueError("Use a larger time")
    w = D / (T * (T - x))
    low = a - w * T / x
    if low <= 0:
        raise ValueError("A larger time is required to retain the low mass")
    v = list(base.leaves)
    v[site] = ((low, x), (w, T))
    return Triangle(base.flux, base.sites, tuple(v)), D


def threshold():
    """A strict interval for 3(100-K_max)/8. No root fit enters this bound."""
    graph = baseline().graph
    ca = count(*graph, 4)
    check(ca[:3] == (1, 3, S0) and peak(graph) < CAP, "maximization witness")
    k0 = ca[3] / 3
    check(R("22.7422836") < k0 < R("22.7422837"), "explicit K")
    u = dyadic(Q, 3, 180)
    f = (1 + u) / (3 * (1 - u))
    m = R(3, 2) - f / 2
    variance = R(5, 24) + R(1, 54) - f**2 / 4
    s = m * m + variance
    h = R(225, 16) + R(1, 12) - R(775, 216) * f
    a = s / m
    d0 = variance / s
    d = (9 * f + (1 - d0) ** 2 / m) / CAP
    upper = 100 - 8 * (h - s * s / m) + 48 * a * a * (d0 - d)
    check(k0 < upper.lo < upper.hi < R("22.74404"), "six-state support bound")
    check(variance.hi * CAP * 64 / 49 < 14, "stationary mass bound")
    check(
        3 * (100 - upper.hi) / 8 > R("28.97098") and 3 * (100 - k0) / 8 < R("28.97165"),
        "threshold enclosure",
    )
    return Box(3 * (100 - upper.hi) / 8, 3 * (100 - k0) / 8)


def common_cap():
    """One positive graph works at every requested S in the small interval."""
    from rational_plan import common

    mu0 = common(obs.flux(obs.BASE), (3, S0 - TOL, 100))
    mu1 = common(obs.flux(obs.BASE), (3, S0 + TOL, 100))
    # First three alternating moments after the initial 1 are affine in S.
    m = mu0[1]
    check(m == mu1[1], "first moment")
    s = interval((mu0[2] + mu1[2]) / 2, abs(mu1[2] - mu0[2]) / 2)
    h = interval((mu0[3] + mu1[3]) / 2, abs(mu1[3] - mu0[3]) / 2)
    x = s / m
    D = 3 * (h - s * x)
    T = 10**8
    a = x - D / (m * (T - x))
    check(1 < a.lo < x.hi < 2 and D.lo > 0, "two times")
    # The high weight is positive because s-ma = D/(T-x).
    w = D / (T - x) / (T * (T - a))
    z = (m * T - s) / (a * (T - a))
    low_atom = 1 - m / x
    last_atom = 1 - z - w
    check(min(low_atom.lo, last_atom.lo, z.lo, w.lo) > 0, "full interval positivity")
    qs = obs.flux(obs.BASE)
    for i, q in enumerate(qs):
        prev = qs[(i - 1) % 3]
        cost = 3 * (1 / (1 - q) + prev / (1 - prev))
        v = (cost + m / x**2) / low_atom if i < 2 else (cost + z / a + w / T) / last_atom
        check(v.hi < CAP, "strict cap at variable S")
    check(TOL / 6 < (R(81, 100) - 3 * R(5, 24)) / CAP, "height above two")


def compare_information():
    """The same duration and upper time bound for all three comparisons."""
    from size_test import plan

    T = 10**17
    H = 10**43
    fast = plan(T, True, 5)
    check(fast.groups == 13 and fast.duration < R("2.37e42") < H, "sufficient prefix")
    _, composite = obs.compare(T)
    check(
        composite.divergence(H) < R("6.06e-5") and composite.tv_below(H, ".0056"),
        "whole-window B7",
    )
    null = baseline(R(29, T))
    alt, D = add_leaf(null, T)
    check(count(*null.graph, 3) == (1, 3, S0 + R(29, T)), "six-state shift")
    check(
        R("57.943") < 6 * D * T < R("57.944")
        and count(*alt.graph, 4) == (1, 3, S0 + R(29, T) - 6 * D, 300),
        "seven-state shift",
    )
    check(peak(alt.graph) <= peak(null.graph) < CAP, "common finite cap")
    check(
        max(1 / x for g in (null.graph, alt.graph) for i, j, x, t in g[1] if i >= 3) == T,
        "one common time bound",
    )
    info = obs.entropy(null.graph, alt.graph)
    check(
        info.divergence(H) < R("3.41e-16") and info.tv_below(H, "2e-8"), "whole-window calibration"
    )
    print("One duration, three guarantees at T = 10^17 and H = 10^43")


def audit():
    common_cap()
    compare_information()
    bounds = threshold()
    for j in (10, 11, 12, 14, 18):
        T = 10**j
        shift = R(29, T)
        base = baseline(shift)
        g0 = base.graph
        check(peak(g0) < CAP and count(*g0, 3) == (1, 3, S0 + shift), "shifted reference")
        for i in (2, 0):
            model, D = add_leaf(base, T, i)
            g = model.graph
            check(
                peak(g) <= peak(g0) and ratios(count(*g, 4)) == (3, S0 + shift - 6 * D, 100),
                "calibrated pair",
            )
            check(abs(shift - 6 * D) < shift, "two-sided half-width")
            if i == 2:
                a = obs.entropy(g0, g)
                check(
                    a.initial * T**3 < 100 and a.rate * T**4 < 10**12, "fourth power lower example"
                )
    print("Calibration coefficient strictly between", float(bounds.lo), "and", float(bounds.hi))
    print("Ten calibrated alternatives with fixed F and K, and all ceilings verified")


if __name__ == "__main__":
    audit()
