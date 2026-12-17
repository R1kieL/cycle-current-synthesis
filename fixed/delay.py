"""A fixed rate ceiling and the largest mean return time.

All decisions use rational numbers or outward rational enclosures.
The direct seven-state example is separate from the shorter decimals
in kinetics.seven(). Both reproduce exactly the same observations.
"""

import argparse
import csv
from fractions import Fraction as R
from io import StringIO
from math import isqrt, prod
from pathlib import Path

import kinetics as k
from budget import Box
from realize import check
from generator import count
from two import coefficients
import ladder

FILE = Path(__file__).resolve().parent / "data" / "shorter-return.csv"


def coarse(x, bits=210):
    """Short dyadic endpoints reduce costs of subsequent operations."""
    n = 1 << bits
    return Box(R((n * x.lo) // 1, n), R(-((-n * x.hi) // 1), n))


def sqrt_range(x, bits=230):
    check(x.lo > 0, "real distinct roots")
    n = 1 << bits
    return Box(R(isqrt((n * n * x.lo) // 1), n), R(1 + isqrt((n * n * x.hi) // 1), n))


def refined():
    """An exact seven-state graph beating the optimal uniform graph."""
    u = R(".48074984234663999169156955440962")
    a = R("1.02560381065649387262184936435987")
    d = R(".00086630134398628495413875309471")
    return k.common_time((u, u, k.EXAMPLE / u**2), d, a=a)


def csv_text():
    graph, _ = refined()
    out = StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["source", "destination", "increment", "rate_numerator", "rate_denominator"])
    for i, j, r, t in sorted(graph[1]):
        w.writerow([i, j, t, r.numerator, r.denominator])
    return out.getvalue()


def recover():
    text = FILE.read_text(encoding="utf-8")
    check(text == csv_text(), "refined rate table")
    edges = []
    for row in list(csv.reader(StringIO(text)))[1:]:
        i, j, t, a, b = map(int, row)
        edges.append((i, j, R(a, b), t))
    r = {(i, j): v for i, j, v, t in edges}
    check(len(edges) == len(r) == 14 and min(r.values()) > 0, "bidirectional triangle with leaves")
    check(
        prod(r[(i + 1) % 3, i] / r[i, (i + 1) % 3] for i in range(3)) == k.EXAMPLE,
        "exact affinity",
    )
    check(count(7, edges, 4) == (1, 3, R(49, 4), 300), "exact cumulants")
    peak = k.peak((7, edges))
    check(0 < 11000 - peak < R("1e-25"), "strict ceiling")
    check(R("1.70e-17") < min(r.values()) < R("1.71e-17"), "minimum rate")
    leaves = [(j, 1 / r[i, j]) for i in range(3, 7) for j in range(7) if (i, j) in r]
    check(len(leaves) == 4 and all(j < 3 for j, t in leaves), "four leaves")
    check(leaves[-1][1] == refined()[1] == max(t for j, t in leaves), "return times")
    return leaves[-1][1]


def uniform(f, m, s, h, cap):
    """Smallest root mass allowed, two Gaussian nodes, and slow weight.

    f,m,s,h are enclosures of f_3, mu_1, mu_2, mu_3.
    """
    det = coarse(m * h - s * s)
    check(det.lo > 0, "positive shifted block")
    v = coarse(cap * det + 2 * h - 2 * s * m)
    c = coarse(9 * f * det + h - 2 * s * m + m**3)
    d = coarse(2 * c / (v + sqrt_range(v**2 - 4 * h * c)))
    z = coarse((1 - d) * s - m * m)
    check(0 < d.lo < d.hi < 1 and z.lo > 0, "admissible smaller root")
    P = coarse(((1 - d) * h - m * s) / z)
    C = coarse(det / z)
    T = coarse((P + sqrt_range(P**2 - 4 * C)) / 2)
    a = coarse(C / T)
    w = coarse((s - m * a) / (T * (T - a)))
    check(1 < a.lo < a.hi < T.lo and w.lo > 0 and (1 - d - w).lo > 0, "uniform rule")
    return d, a, T, w


def audit():
    X = recover()
    q = k.EXAMPLE
    u = k.dyadic(q, 3, 260)
    f = coarse((1 + u) / (3 * (1 - u)))
    m = coarse(R(3, 2) - f / 2)
    s = coarse(R(59, 24) - R(3, 2) * f + R(1, 54))
    h = coarse(R(225, 16) + R(1, 12) - R(775, 216) * f)
    d, a, T, w = uniform(f, m, s, h, 11000)
    check(
        R("210433.82785314219463941308748") < T.lo < T.hi < R("210433.82785314219463941308749"),
        "baseline",
    )
    check(
        R("210433.82785314219463925792810") < X < R("210433.82785314219463925792811"),
        "seven-state time",
    )
    gain = coarse(T**3 * (T - X))
    check(R("1.44585") < gain.lo < gain.hi < R("1.44586"), "strict improvement")
    beta = coarse(((1 + q) / (1 - q) - f) / 2)
    gamma = coarse((1 - u) ** 3 / (27 * (1 - q)))
    e = coarse(h - s**2 / m)
    check(R("1.44584") < (beta * e).lo < (beta * e).hi < R("1.44585"), "limiting coefficient")
    # Local positive moments are bounded using the first three observed coefficients.
    a1, b1, d1 = coefficients(q, ladder.data())
    ell = R(3, 5)
    check((1 - k.dyadic(q, 2, 180)).hi < ell * (1 + k.dyadic(q, 2, 180)).lo, "ell upper bound")
    l1 = -a1 + ell / 2
    l2 = b1 + ell * l1
    l3 = -d1 + ell * l2 + ell * l1**2 / 2
    check(l1 < 2 and l2 < 2 and l3 < 14, "coarse forest moments")
    # X <= T can be assumed for the lower bound, so sigma >= T+40/T^3
    # gives A(sigma) <= 1/T+2/T^2+2/T^3+14/40 < 0.36 < ell.
    check((1 / T + 2 / T**2 + 2 / T**3 + R(14, 40)).hi < R(".36"), "small transform")
    check(k.dyadic(q, 2, 180).hi < R(1, 3), "ell > 1/2")
    j, l = 300, 4000000
    x = coarse(T + j / T**3)
    y = coarse(T + l / T**3)
    check(y.lo > x.hi > T.hi, "comparison points")
    U = coarse(d / x + (1 - d - w) / (x - a) + w * T**3 / j)
    check(0 < U.lo < U.hi < R(1, 20), "positive lower transform")
    # The observation polynomial is V(t)=t-beta*t^2+gamma*t^3.
    left = coarse(x * (U - beta * U**2 + gamma * U**3) - 1)
    right = coarse(m / (y - s / m) + e * T**3 / ((y - s / m) ** 2 * (l - 40)))
    ratio = coarse(right / left)
    check(left.lo > 0 and 0 < ratio.lo < ratio.hi < 1, "strict comparison")
    bound = coarse((ratio * l - j) / (1 - ratio))
    check(gain.hi < bound.lo < bound.hi < R("1.458"), "scaled time bound")
    minimum = coarse(T - bound / T**3)
    check(
        minimum.lo > R("210433.827853142194639256") and 0 < X - minimum.lo < R("1.4e-18"),
        "absolute return gap",
    )
    print("Uniform time minus seven-state time, scaled by the cube of the uniform time")
    print("Achieved", float(gain.middle()), "universal upper bound", float(bound.hi))
    print("Certified time gap below 1.4e-18, all comparisons rational")
    return minimum.lo, X


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the refined rate table")
    args = parser.parse_args()
    if args.write:
        FILE.parent.mkdir(exist_ok=True)
        FILE.write_text(csv_text(), encoding="utf-8", newline="\n")
    audit()
