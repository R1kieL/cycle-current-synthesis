"""Exact checks for slow excursions and long passages on the rate boundary.

A solvable family has three ring sites and the same four cumulants
throughout. The limiting distribution of rescaled slow rates can vary.
"""

from fractions import Fraction as R
from math import factorial

import kinetics
from drive import observations
from generator import count
from cycle import target
from passage import moments, lifted
from sampling import stationary
from realize import check
import delay


def realization(T, distribution):
    """Realize a finite list of (rescaled rate, probability) with exact moments."""
    T = R(T)
    pairs = tuple((R(x), R(y)) for x, y in distribution)
    if any(x <= 0 or y <= 0 for x, y in pairs) or sum(y for _, y in pairs) != 1:
        raise ValueError("Need positive rates and masses summing to one")
    avg = sum(x * y for x, y in pairs)
    m = s = R(1, 2)
    h = R(3, 2)
    mean_time = T / avg
    if mean_time <= 1:
        raise ValueError("Use larger T")
    a = (mean_time * s - h) / (mean_time * m - s)
    if a <= 0 or min(T / u for u, t in pairs) <= a:
        raise ValueError("Need separated nodes")
    high = []
    for u, t in pairs:
        x = T / u
        v = t * u / avg * (s - a * m) / (x * (x - a))
        high.append((v, x))
    p = (m - sum(v * x for v, x in high)) / a
    nodes = [(p, a), *high]
    if p <= 0 or sum(v for v, x in nodes) >= 1:
        raise ValueError("Need positive retained weights")
    check([sum(v * x**i for v, x in nodes) for i in (1, 2, 3)] == [m, s, h], "exact local moments")
    graph = kinetics.make_star((R(1, 3),) * 3, [nodes] * 3)
    return graph, nodes


def resolved_examples(extended):
    distributions = [((1, 1),), ((R(1, 2), R(3, 4)), (2, R(1, 4)))]
    if extended:
        distributions.append(((R(1, 3), R(1, 2)), (1, R(1, 3)), (R(5, 2), R(1, 6))))
    data = observations(3, R(2, 3), (1, R(1, 2), R(1, 2), R(3, 2)))
    results = kinetics.root_bounds(3, R(2, 3), data)
    check(results.ring_escape == 13, "limiting rate")
    for T in (10**4, 10**6, 10**8) if extended else (10**6,):
        cap = kinetics.peak(realization(T, distributions[0])[0])
        for idx, law in enumerate(distributions):
            graph, nodes = realization(T, law)
            c = count(*graph, 8)
            check(c[:4] == target(data), "fixed lower orders")
            M = moments(c)
            if T == 10**6:
                check(M == lifted(graph, 8), "independent tilted passage moments")
            rate = kinetics.peak(graph)
            check(13 < rate <= cap and (rate == cap) == (idx == 0), "uniform comparison")
            avg = sum(u * w for u, w in law)
            check(abs(T * (rate - 13) / (30 * avg) - 1) < R(30, T), "rate cost of the mean")
            for r in range(1, 5):
                scale = sum(w / R(u) ** r for u, w in law)
                expectation = M[3 + r] / (factorial(4 + r) * T**r)
                actual = sum(w * x ** (3 + r) for w, x in nodes) / T**r
                check(abs(expectation / scale - 1) < R(60, T), "passage correction")
                check(abs(actual / scale - 1) < R(60, T), "excursion correction")
    print(len(distributions), "different slow spectra with the same four cumulants")


def audit(extended=False):
    resolved_examples(extended)
    graph = delay.refined()[0]
    pi = stationary(graph)
    enter = pi[2] * next(r for i, j, r, t in graph[1] if (i, j) == (2, 6))
    check(R("4.9248e-21") < enter < R("4.925e-21"), "entrance flux")
    check(R("1.0363e-15") < pi[6] < R("1.0364e-15"), "slow occupancy")
    check(R("2.0305e20") < 1 / enter < R("2.0306e20"), "recurrence")
    exp_lower = sum(R(1, factorial(j)) for j in range(14))
    check(14 * (4 / (exp_lower * 210433)) ** 4 < R("3.35e-20"), "finite long excursions")
    print("Refined graph: entry flux", float(enter), "stationary probability", float(pi[6]))


if __name__ == "__main__":
    audit(True)
