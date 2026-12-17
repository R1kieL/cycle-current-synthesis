"""Standalone adversarial replay for the observation-time manuscript.

Only the standard library and the public CSVs are needed. There is no
import of a model, generator, moment, quadrature or interval routine.
All stored weights are exact. Floats appear only in summaries.
"""

from collections import defaultdict
import csv
from fractions import Fraction as F
from math import factorial, isqrt, prod
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
Q = F(1, 9)
CENTER = F(49, 4)
CAP = 11000


def require(statement, why):
    if not statement:
        raise ArithmeticError(why)


def read_rows(name):
    result = {}
    with (DATA / name).open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            label = row.get("example", "graph")
            graph = result.setdefault(label, {})
            key = tuple(int(row[f]) for f in ("source", "destination", "increment"))
            require(key not in graph, "duplicate edge")
            graph[key] = F(int(row["rate_numerator"]), int(row["rate_denominator"]))
    return result


def determinant(graph, omit=None):
    """Sparse Leibniz expansion of det(zI-L_theta), or untilted cofactor.

    A permutation term has an occupied-column mask, field exponent and
    polynomial degree. Appending a column counts inversions with older rows.
    """
    size = 1 + max(i for i, j, s in graph)
    mat = [[] for _ in range(size)]
    escape = [F(0)] * size
    for (i, j, sign), r in graph.items():
        escape[i] += r
        if j != omit:
            mat[i].append((j, sign if omit is None else 0, 0, -r))
    acc = {(0, 0, 0): F(1)}
    for i, row in enumerate(mat):
        if i == omit:
            continue
        row.append((i, 0, 0, escape[i]))
        if omit is None:
            row.append((i, 0, 1, 1))
        out = defaultdict(F)
        for (mask, k, p), v in acc.items():
            for j, s, d, r in row:
                if mask & (1 << j):
                    continue
                u = v * r
                if (mask >> (j + 1)).bit_count() % 2:
                    u = -u
                out[mask | (1 << j), k + s, p + d] += u
        acc = out
    return {(k, d): v for (_, k, d), v in acc.items() if v}


def stationary(graph):
    n = 1 + max(i for i, j, s in graph)
    weights = [determinant(graph, i)[0, 0] for i in range(n)]
    require(min(weights) > 0, "positive tree cofactors")
    p = [a / sum(weights) for a in weights]
    net = [0] * n
    for (i, j, _), r in graph.items():
        net[i] -= p[i] * r
        net[j] += p[i] * r
    require(not any(net), "balance of cofactor law")
    return p


def mul(a, b, n):
    return [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(n + 1)]


def series(graph, L=4):
    """Implicit current eigenvalue and the opposite, passage-time expansion."""
    D = determinant(graph)
    require({s for s, j in D} == {-1, 0, 1}, "single marked channel")
    require(sum(v for (s, j), v in D.items() if j == 0) == 0, "zero eigenvalue")
    dz = sum(v for (s, j), v in D.items() if j == 1)
    df = D[0, 0] + 2 * D[-1, 0]
    require(min(dz, df) > 0, "simple positive-current branch")
    lam = [0] * (L + 1)
    lap = [1] + [0] * L
    for n in range(1, L + 1):
        powers = [[1] + [0] * n]
        for _ in range(n):
            powers.append(mul(powers[-1], lam, n))
        # Substitute exp(sign*theta) into the determinant. Only dz multiplies
        # the new coefficient of lambda. The other calculation sets y=1/f
        # and solves f det(zI-L_{log y})=0 through the root f(0)=1.
        a = b = 0
        fp = ([1] + [0] * n, lap, mul(lap, lap, n))
        for (s, j), v in D.items():
            if j > n:
                continue
            a += v * sum(powers[j][n - i] * F(s**i, factorial(i)) for i in range(n + 1))
            b += v * fp[1 - s][n - j]
        lam[n] = -a / dz
        lap[n] = -b / df
    return (
        tuple(lam[j] * factorial(j) for j in range(1, L + 1)),
        tuple(lap[j] * (-1) ** j * factorial(j) for j in range(1, L + 1)),
    )


def check_triangle(graph, T, q=Q, S=CENTER):
    n = 1 + max(i for i, j, s in graph)
    require(n in (6, 7) and len(graph) == 2 * n and min(graph.values()) > 0, "graph dimension")
    require(
        all(
            (j, i, -s) in graph and i != j and s == int((i, j) == (2, 0)) - int((i, j) == (0, 2))
            for i, j, s in graph
        ),
        "positive reverse edge and correct increments",
    )
    require(
        prod(
            graph[(i + 1) % 3, i, -int(i == 2)] / graph[i, (i + 1) % 3, int(i == 2)]
            for i in range(3)
        )
        == q,
        "affinity",
    )
    times = []
    exits = []
    for i in range(n):
        dest = [(j, w) for (u, j, s), w in graph.items() if i == u]
        exits.append(sum(w for j, w in dest))
        if i >= 3:
            require(len(dest) == 1 and dest[0][0] < 3, "isolated leaf")
            times.append(1 / dest[0][1])
    require(max(exits) <= CAP and max(times) <= T, "physical bounds")
    p = stationary(graph)
    require(sum(p[i] * r * s for (i, j, s), r in graph.items()) == 1, "current")
    c, w = series(graph)
    require(c[:3] == (1, 3, S), "first three cumulants")
    require(w == (1, 4, F(37) - S, F(285, 2) + c[3] - 34 * (S - CENTER)), "raw passage moments")
    return c[3] / 3, max(exits), max(times)


def root_lower(x):
    """Absolute dyadic lower bound on a single square root."""
    den = 1 << 400
    return F(isqrt(x.numerator * den**2 // x.denominator), den)


def distance(A, B, duration):
    """Bound TV squared by twice the Hellinger deficit. Check KL separately."""
    require(A.keys() <= B.keys(), "nest channel supports")
    p, q = stationary(A), stationary(B)
    p.extend(F(0) for _ in range(len(q) - len(p)))

    def gap(a, b):
        return (a - b) ** 2 / (a + b + 2 * root_lower(a * b))

    init = sum(gap(a, b) for a, b in zip(p, q, strict=True))
    # The Hellinger path mass at i is bounded by the geometric mean
    # of the two stationary probabilities. Use a dyadic upper bound.
    per = sum(
        (root_lower(p[i] * q[i]) + F(1, 2**400)) * gap(A.get((i, j, s), 0), v)
        for (i, j, s), v in B.items()
    )
    kl0 = sum(a * a / b for a, b in zip(p, q, strict=True)) - 1
    kl1 = sum(p[i] * (v - A.get((i, j, s), 0)) ** 2 / v for (i, j, s), v in B.items())
    return init + duration * per, kl0, kl1


def retime(graph, T, low=None):
    """Recover two changed holding times from the *stored* local moments."""
    p = stationary(graph)
    times = [1 / graph[i, 2, 0] for i in (5, 6)]
    m, v, h = (sum(p[i] * x**d for i, x in zip((5, 6), times, strict=True)) for d in (1, 2, 3))
    if low is None:
        b = F(T)
        a = (b * v - h) / (b * m - v)
    else:
        a = low
        b = (h - a * v) / (v - a * m)
    wa = (b * m - v) / (a * (b - a))
    wb = (v - a * m) / (b * (b - a))
    root = p[2] + p[5] + p[6] - wa - wb
    require(min(wa, wb, root, a, b - a) > 0, "strict two-atom extension")
    out = {k: r for k, r in graph.items() if k[0] not in (2, 5, 6)}
    for (i, j, s), r in graph.items():
        if i == 2 and j < 3:
            out[i, j, s] = r * p[2] / root
    for j, x, w in [(5, a, wa), (6, b, wb)]:
        out[2, j, 0] = w / (x * root)
        out[j, 2, 0] = 1 / x
    return out, a


def calibrated(T, shift, attach=True):
    """Fit the three observations by successive affine interpolation.

    Avoid the analytic transfer coefficients. Evaluate full tilted
    determinants on trial graphs. Check the final answer independently.
    """
    u = F(".484486")
    p0, d0, x0 = F(".356067"), F(".00029335"), F("1.024765")
    p = (p0, (1 - p0) / 2, (1 - p0) / 2)

    def graph(m, x, w=0):
        leaves = [[(x0, p0 - d0)], [(x, m / x)], [(x, m / x - w * T / x)]]
        if w:
            leaves[2].append((F(T), w))
        d = [p[i] - sum(v for t, v in row) for i, row in enumerate(leaves)]
        require(min(d) > 0, "root mass")
        z = {}
        idx = 3
        for i, q in enumerate((u, Q / u**2, u)):
            j = (i + 1) % 3
            z[i, j, int(j == 0)] = 1 / (d[i] * (1 - q))
            z[j, i, -int(j == 0)] = q / (d[j] * (1 - q))
            for t, v in leaves[i]:
                z[i, idx, 0] = v / (d[i] * t)
                z[idx, i, 0] = 1 / t
                idx += 1
        require(min(z.values()) > 0, "positive trial rates")
        return z

    def solve(f, x, y, goal):
        a, b = f(x), f(y)
        require(a != b, "nonconstant interpolant")
        return x + (y - x) * (goal - a) / (b - a)

    m = solve(lambda r: series(graph(r, F(2)), 2)[0][-1], F(1, 4), F(2, 5), 3)
    x = solve(lambda t: series(graph(m, t), 3)[0][-1], F(2), F(3), CENTER + shift)
    base = graph(m, x)
    check_triangle(base, T, S=CENTER + shift)
    if not attach:
        return base
    w = solve(lambda a: series(graph(m, x, a), 4)[0][-1], F(0), F(1, T**3), 300)
    return base, graph(m, x, w)


def ceil_root(x, degree):
    l, r = 0, 1
    while r**degree < x:
        r *= 2
    while r - l > 1:
        t = (l + r) // 2
        if t**degree >= x:
            r = t
        else:
            l = t
    return r


def block_check(T):
    """Independent power-series exponential for the moment bounds."""

    def upper(K, D, j):
        coef = [0, 1, F(3, 2), F(59, 24)]
        coef.extend((F(75, 2) + 3 * K) * D ** (i - 4) / 24 for i in range(4, j + 1))
        a = [1] + [0] * j
        r = 0
        for i in range(1, j + 1):
            a = mul(a, coef, j)
            r += a[j] * (factorial(j) // factorial(i))
        return r

    A = upper(32, 6, 6)
    d = 8100 / upper(100, T + 2, 5)
    b = ceil_root(4 * upper(32, 6, 11) / d, 8) + 1
    n = ceil_root(24 * max(3 * b**6 / A, 3 * A * b**2 / 2500, 48 * A / d**2), 1)
    H = 2 * (13 * n + 1) + 28 * (T + 2)
    require(4 * upper(32, 6, 11) <= d * (b - 1) ** 8, "tail bound")
    require(
        b**6 / (n * A) + b**2 * A / (n * F(123, 2) ** 2) + 16 * A / (n * d * d) <= F(1, 8),
        "null error",
    )
    require(
        max(3 * b**6 / (n * A), 3 * b * b * A / (n * 2500), 12 * A / (n * d * d)) <= F(1, 8),
        "miss error",
    )
    # A binomial-tail upper bound plus a rational bound on noncompletion.
    require(F(2**13, 8**7) + F(2, 2**14) < F(1, 32), "thirteen-block vote")
    return b, n, H


def passage_laplace2(graph, z):
    """Enclose E[W^2 exp(-z W)] using a direct marked determinant.

    Its coefficients A_s(z) multiply exp(s*theta). For f=exp(-theta)
    the quadratic is 1-R*f+Q*f^2=0, R=-A_0/A_1. The smaller root
    has f(0)=1. Differentiate twice before bounding a single radical.
    """
    coeff = determinant(graph)

    def deriv(s, d):
        return sum(
            v * factorial(j) * z ** (j - d) / factorial(j - d)
            for (t, j), v in coeff.items()
            if t == s and j >= d
        )

    def terms(s):
        return [deriv(s, d) for d in range(3)]

    a, b, c = map(terms, (1, 0, -1))
    require(c == [Q * v for v in a] and a[0] < 0, "quadratic on the marked cycle")
    r = -b[0] / a[0]
    first = -(b[1] + r * a[1]) / a[0]
    second = -(b[2] + r * a[2] + 2 * first * a[1]) / a[0]
    disc = r * r - 4 * Q
    require(r > 1 + Q and disc > 0, "positive Laplace argument")
    low = root_lower(disc)
    t = 4 * Q * first * first / disc - r * second
    return sorted((second + t / v) / (2 * Q) for v in (low, low + F(1, 2**400)))


def limiting_checks():
    """The order-two endpoint, two marked sites, and mass escaping to infinity."""
    for Z in (10**4, 10**6, 10**8):
        near = 1 - F(2, Z)
        for law in (((near, F(1)),), ((F(1, Z), F(1)),), ((F(1, Z), F(1, 2)), (F(1), F(1, 2)))):
            nodes = [(Z / u, p * u / Z) for u, p in law]
            root = 1 - sum(w for x, w in nodes)
            graph = {}
            for i in (0, 1):
                # The unmarked and marked edges have the same endpoints.
                graph[i, 1 - i, i] = 3 / root
                graph[i, 1 - i, i - 1] = 1 / root
                for j, (x, w) in enumerate(nodes):
                    k = 2 + i * len(law) + j
                    graph[i, k, 0] = w / (x * root)
                    graph[k, i, 0] = 1 / x
            peak = max(sum(v for (a, b, s), v in graph.items() if a == i) for i in (0, 1))
            require(4 < peak <= 4 + F(4, Z), "valid rate ceiling")
            obs, waits = series(graph, 4)
            require(obs[:2] == (1, 3) and waits[:2] == (1, 4), "fixed order-two observations")
            if law[0][0] == near:
                require(abs(waits[3] / Z**2 - 24) < F(500, Z), "shortest-return fourth moment")
            for s in (F(1, 4), F(1), F(4)):
                limit = 2 + 2 * sum(p / (1 + s) ** 3 for u, p in law if u != F(1, Z))
                bounds = passage_laplace2(graph, s / Z)
                require(
                    max(abs(v - limit) for v in bounds) < F(200, Z), "compactified passage limit"
                )
    print("Order-two Laplace checks with zero, half and full mass at infinity")


def certify():
    limiting_checks()
    gs = read_rows("observation-pairs.csv")
    require(set(gs) == {"A6", "A7", "B6", "B7"}, "four graphs")
    T = 10**12
    got = {g: check_triangle(a, T) for g, a in gs.items()}
    ka, pa, _ = got["A6"]
    kb, pb, _ = got["B6"]
    require(F("22.74183") < ka < F("22.74184") and 10483 < pa < 10484, "A6 reference")
    require(F("22.74200") < kb < F("22.74201") and 10904 < pb < 10905, "B6 reference")
    require(got["B7"][0] == kb and got["A7"][0] == 100 and got["A7"][2] == T, "fourth ratios")
    a, x = retime(gs["A7"], T)
    require(a == gs["A7"] and retime(gs["B7"], T, x)[0] == gs["B7"], "local round trip")
    for i, j, H, init, rate, tv in (
        ("A6", "A7", 10**10, "2.79e-19", "2.92e-15", ".00270"),
        ("A7", "B7", 10**22, "1.91e-24", "6.06e-28", ".001234"),
    ):
        sq, u, v = distance(gs[i], gs[j], H)
        require(u < F(init) and v < F(rate) and sq < F(tv) ** 2, "CSV path distances")
        print(i, j, "squared TV bounded by", float(sq))

    T, H = 10**17, 10**43
    u, b = retime(gs["A7"], T)
    v, _ = retime(gs["B7"], T, b)
    require(check_triangle(u, T)[0] == 100 and check_triangle(v, T)[0] == kb, "long window pair")
    sq, i, r = distance(u, v, H)
    print("Long window, A7 to B7", float(sq))
    require(i + H * r < F("6.06e-5") and sq < F(".00390") ** 2, "composite comparison")
    a, b = calibrated(T, F(29, T))
    S = series(b)[0][2]
    require(
        abs(S - CENTER) <= F(29, T) and check_triangle(b, T, S=S)[0] == 100, "calibration pair"
    )
    sq, i, r = distance(a, b, H)
    print("Long window, shifted pair", float(sq))
    require(i + H * r < F("3.41e-16") and sq < F("1e-8") ** 2, "calibration comparison")
    cutoff, block, prefix = block_check(T)
    require(cutoff == 7108 and prefix < F("2.37e42"), "printed sufficient duration")
    print("Block check", cutoff, block, prefix)
    for name in ("capped-seven.csv", "shorter-return.csv"):
        graph = read_rows(name)["graph"]
        q = Q - F(1, 10**8)
        ratio, peak, t = check_triangle(graph, 210435, q)
        require(ratio == 100 and 10999 < peak < CAP, "shifted drive")
        if name == "shorter-return.csv":
            p = stationary(graph)
            flow = p[6] / t
            require(t > 210433 and p[6] + 10**12 * flow < F("4.926e-9"), "rare occupation")
    print("Standalone determinant, passage, cofactor, and trajectory checks passed")


if __name__ == "__main__":
    certify()
