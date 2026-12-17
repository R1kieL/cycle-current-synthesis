"""Population state counts for a single cycle with reversible finite trees.

Arguments (F,S,K) use exact rational inputs. The positive affinity is free.
No floating-point number is used to decide feasibility. A finite solver
budget can leave a bracket. Pass timeout_ms=0 to remove the per-call limit.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from time import monotonic
import sys
from pathlib import Path

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
from realize import rational, check
from cycle import attainable


def normalize(data):
    values = tuple(map(rational, data))
    if len(values) != 3 or values[0] <= 0:
        raise ValueError("Provide F > 0 and signed S,K as exact integers, strings or fractions")
    return values


def first_core(data):
    """Unrestricted period search with no fixed integer cutoff."""
    d = normalize(data)
    if not attainable(None, None, d):
        raise ValueError("Infeasible for every one-cycle network in the model")
    lo, hi = 1, 2
    while not attainable(hi, None, d):
        lo, hi = hi, 2 * hi
    while hi > lo + 1:
        mid = (lo + hi) // 2
        if attainable(mid, None, d):
            hi = mid
        else:
            lo = mid
    return hi


def inverse_powers(data):
    """j times the signed coefficient of z^j in the inverse SCGF, j=1,...,4."""
    f, s, k = normalize(data)
    return (Q(1), f, (3 * f * f - s) / 2, (15 * f**3 - 10 * f * s + f * k) / 6)


def central(data):
    """Mean, variance and third central moment of the spectral counting density."""
    f, s, k = normalize(data)
    return f / 2, f * f / 4 - s / 6, f * (3 * f * f - 4 * s + k) / 24


def residual(data, g, groups):
    """Signed Stieltjes moments after removing independent logarithmic terms.

    groups are (multiplicity, positive reciprocal eigenvalue) pairs. A zero
    value is permitted for a strict test by a continuity argument.
    """
    if not isinstance(g, int) or g < 1:
        raise ValueError("Need at least one designated site")
    groups = tuple(groups)  # Read one-shot iterators once for the four power sums.
    values = inverse_powers(data)
    a, b, c, d = [(v - sum(m * x**j for m, x in groups)) / g for j, v in enumerate(values, 1)]
    return (
        a,
        (b - a * a) / 2,
        (2 * c - 3 * a * b + a**3) / 6,
        (6 * d - 8 * a * c - 3 * b * b + 6 * a * a * b - a**4) / 24,
    )


def conditions(mu):
    p, x, y, z = mu
    return p, x, p * y - x * x, x * z - y * y


def strict_residual(data, g, groups):
    mu = residual(data, g, groups)
    return min(conditions(mu)) > 0


def patterns(k):
    """Zero padding is allowed. At three distinct positive lengths the middle is single."""
    if k == 0:
        yield ()
        return
    for m in range(k, 0, -1):
        yield (m,)
    for d in range(k, 1, -1):
        for a in range(1, d):
            yield (a, d - a)
    for d in range(k, 2, -1):
        for a in range(1, d - 1):
            yield (a, 1, d - a - 1)


def solve_formula(assertions, timeout_ms=0):
    import z3

    s = z3.SolverFor("QF_NRA")
    if timeout_ms:
        s.set(timeout=timeout_ms)
    s.add(*assertions)
    result = s.check()
    if result == z3.sat:
        return True, s.model()
    if result == z3.unsat:
        return False, None
    return None, s.reason_unknown()


def fixed_gate(data, n, g, deadline=None):
    """Exact four-order test at period n with at most g attachment sites.

    A positive decision also permits exactly g sites. The fallback is a
    finite enumeration of univariate profiles, without a solver timeout.
    """
    data = normalize(data)
    if not (isinstance(n, int) and n >= 2 and isinstance(g, int) and 1 <= g <= n):
        raise ValueError("Need n>=2 and 1<=g<=n")
    if not attainable(n, None, data):
        return False
    if g == n or (g >= 2 and attainable(g, None, data)) or strict_residual(data, g, []):
        return True
    from profiles import classify, third_gate

    _, f, q, r = inverse_powers(data)
    if excludes_gate(data, g) or not third_gate(n, g, f, q):
        return False
    from dual import support

    row = support(data, n)
    if row and row.gates > g:
        return False
    if row and row.upper <= n + g:
        return True
    from windows4 import one_leaf_root

    if one_leaf_root(data, n, g):
        return True
    return classify((f, q, r), n, g, deadline) is not None


def gate_inequalities(data, n, g, timeout_ms=0):
    """Independent three-variable gate comparison. May return None on timeout."""
    import z3

    if not (isinstance(n, int) and n >= 2 and isinstance(g, int) and 1 <= g <= n):
        raise ValueError("Need n>=2 and 1<=g<=n")
    if g == n:
        return strict_residual(data, g, [])
    x = z3.Reals("a b c")
    unknown = False
    for multiplicity in patterns(n - g):
        vals = x[: len(multiplicity)]
        groups = list(zip(multiplicity, vals, strict=True))
        mu = residual(data, g, groups)
        formulas = [vals[0] > 0] + [a < b for a, b in zip(vals, vals[1:], strict=False)]
        formulas.extend(v > 0 for v in conditions(mu))
        ok, _ = solve_formula(formulas, timeout_ms)
        if ok:
            return True
        if ok is None:
            unknown = True
    return None if unknown else False


def rise_test(data, max_count, left, right):
    """Every feasible graph must exceed max_count gates if this returns True.

    For an interval [L,U] enclosing the density mean, the second conditional
    moment estimate bounds its interior mass. The spectral count on it is at
    most g + V / (L * (mean-L)^2). For the same test one may count off-ring
    reciprocal eigenvalues at most U instead of gates.
    """
    mean, var, _ = central(data)
    L, U = map(rational, (left, right))
    if not 0 < L < mean < U or var <= 0:
        return False
    w = 1 - var / min(mean - L, U - mean) ** 2
    if w <= 0:
        return False
    cap = max_count + var / (L * (mean - L) ** 2)
    return w**3 > 12 * var * cap**2


def excludes_gate(data, g):
    m = central(data)[0]
    return any(
        rise_test(data, g, m * x, m * (2 - x)) for x in (Q(1, 2), Q(1, 3), Q(1, 5), Q(1, 8))
    )


def upper_tail_obstruction(data, off):
    """Rule out any realization with at most off states outside the cycle."""
    m, var, t = central(data)
    if off == 0:
        return bare_obstruction(data)
    for x in (Q(1, 2), Q(1, 3), Q(1, 5), Q(1, 8)):
        hi = m * (2 - x)
        if rise_test(data, off - 1, m * x, hi):
            bound = off * hi + 1 + 4 * m
            if t >= (bound - m) * var:
                return True
    return False


def bare_obstruction(data, n=None):
    """Test strict ordinary and shifted moments of the derivative of the inverse."""
    f, s, k = normalize(data)
    # Necessary projections from the two bare-ring companion papers.
    if not (Q(-1, 16) < s < 1 and 7 * k < 6 * s + 1 and s + k > Q(-8, 27)):
        return True
    if s == 0 and k >= Q(21, 500) or s >= Q(1, 9) and k > s:
        return True
    if n is not None and s < Q(-n * n + 8 * n - 8, 16 * (n - 1) ** 2):
        return True
    _, f, q, r = inverse_powers(data)
    return (
        q <= f * f
        or f * r <= q * q
        or (n is not None and (n * f <= 1 or n * (f * r - q * q) - r + 2 * f * q - f**3 <= 0))
    )


def two_state(data):
    """An exact two-channel test."""
    f, s, k = normalize(data)
    a = (1 - s) / (6 * f)
    c = f + 2 * a
    return f > Q(1, 2) and Q(1, 4) <= s < 1 and c > 1 and f * k == c - a * (8 * s + 6 * f * f)


def coefficients(data, c):
    """Coefficients of sinh(B)+c*(cosh(B)-1), after 0 and 1."""
    f, s, k = normalize(data)
    a = (c - f) / 2
    b = (1 - s - 6 * f * a) / 6
    d = (c - f * k - a * (8 * s + 6 * f * f) - 36 * f * b) / 24
    return a, b, d


def three_bare(data):
    """Bare three-site discriminant test. The driving is fixed by the ratios."""
    f, s, k = normalize(data)
    if bare_obstruction(data, 3):
        return False
    a0, b0, d0 = coefficients(data, Q(0))
    slope = coefficients(data, Q(1))[-1] - d0
    check(slope > 0, "fourth coefficient")
    c = -d0 / slope
    a, b, d = coefficients(data, c)
    if c <= 1 or a <= 0 or b <= 0:
        return False
    # The discriminant of b*z^3+a*z^2+z+c +/- sqrt(c^2-1).
    p = a * a - 4 * b + (-4 * a**3 + 18 * a * b) * c - 27 * b * b * (2 * c * c - 1)
    q = -4 * a**3 + 18 * a * b - 54 * b * b * c
    return p >= 0 and p * p >= q * q * (c * c - 1)


def either(results):
    maybe = False
    for answer in results:
        if answer is True:
            return True
        if answer is None:
            maybe = True
    return None if maybe else False


def parallel_one_leaf(data, timeout_ms=0):
    """Realizability with at most three states on a two-channel ring."""
    import z3

    if not attainable(2, None, data):
        return False
    if two_state(data):
        return True
    c, y = z3.Reals("drive y")
    a, b, d = coefficients(data, c)
    # x=-d/b, t=b*(x-y). Guard all denominators explicitly.
    t = -d - b * y
    u = a * t + b * b
    v = y * t - u
    tests = [
        c > 1,
        y > 0,
        y < 1,
        b * d < 0,
        t > 0,
        u > 0,
        v > 0,
        (b * b - a * d) * b > 0,
        v - c * y * y * t >= 0,
        v * v - 2 * c * v * y * y * t + y**4 * t * t >= 0,
    ]
    return solve_formula(tests, timeout_ms)[0]


def times(x, y):
    return [sum(x[i] * y[j - i] for i in range(j + 1)) for j in range(5)]


def plus(x, y):
    return [a + b for a, b in zip(x, y, strict=True)]


def scale(x, s):
    return [v * s for v in x]


def normalized_trace(p, q, h, x):
    """Truncated coefficients through degree four of the transfer trace."""
    zero = [0] * 5
    one = [1, 0, 0, 0, 0]
    a, b, c, d = one, zero, zero, one
    for pi, qi, hi, xi in zip(p, q, h, x, strict=True):
        D = [0, pi, -hi * xi, hi * xi**2, -hi * xi**3]
        l = plus(c, times(D, a))
        r = plus(d, times(D, b))
        a, b, c, d = (
            plus(a, scale(l, 1 - qi)),
            plus(b, scale(r, 1 - qi)),
            scale(l, qi),
            scale(r, qi),
        )
    return plus(a, d)


def polynomial_system(n, g, data, deadline=None):
    """Return an exact real-algebraic system for a bare cycle or one leaf per gate.

    The entries of the transfer product are auxiliary variables. This avoids
    expanding exponentially many monomials. A Boolean gate can be implemented
    as a disjunction of polynomial tests.
    """
    import z3

    if n < 2 or not 0 <= g <= n:
        raise ValueError("Bad period or gate count")
    p, q, h, x = ([z3.Real(f"{k}_{i}") for i in range(n)] for k in ("p", "q", "h", "x"))
    eq = [sum(p) == 1]
    flags = []
    z = [0] * 5
    o = [1, 0, 0, 0, 0]
    a, b, c, d = o, z, z, o
    Qprod = 1
    for i in range(n):
        if deadline is not None and monotonic() >= deadline:
            raise TimeoutError("Polynomial construction budget")
        eq.extend([p[i] > 0, q[i] > 0, q[i] < 1])
        if g == 0:
            eq.extend([h[i] == 0, x[i] == 1])
        elif g == n or i == 0:
            eq.extend([h[i] > 0, h[i] < p[i], x[i] > 0])
        else:
            on = z3.Real(f"gate_{i}")
            flags.append(on)
            eq.append(
                z3.Or(
                    z3.And(on == 0, h[i] == 0, x[i] == 1),
                    z3.And(on == 1, h[i] > 0, h[i] < p[i], x[i] > 0),
                )
            )
        D = [0, p[i], -h[i] * x[i], h[i] * x[i] ** 2, -h[i] * x[i] ** 3]
        left = plus(c, times(D, a))
        right = plus(d, times(D, b))
        next_block = (
            plus(a, scale(left, 1 - q[i])),
            plus(b, scale(right, 1 - q[i])),
            scale(left, q[i]),
            scale(right, q[i]),
        )
        new = []
        for label, seq in zip("abcd", next_block, strict=True):
            entry = []
            for j, e in enumerate(seq):
                t = z3.Real(f"{label}_{i}_{j}")
                eq.append(t == e)
                entry.append(t)
            new.append(entry)
        a, b, c, d = new
        u = z3.Real(f"prod_{i}")
        eq.append(u == Qprod * q[i])
        Qprod = u
    if flags:
        eq.append(sum(flags) == g - 1)
    for j, (e1, e0) in enumerate(
        zip(coefficients(data, Q(1)), coefficients(data, Q(0)), strict=True), 2
    ):
        eq.append(a[j] + d[j] == (1 - Qprod) * e0 + (1 + Qprod) * (e1 - e0))
    return eq, (p, q, h, x)


def exact_size(n, g, data, timeout_ms=0):
    """Existence on n sites with exactly g one-leaf attachments."""
    data = normalize(data)
    if not attainable(n, None, data):
        return False
    if g == 0:
        if bare_obstruction(data, n):
            return False
        if n == 2:
            return two_state(data)
        if n == 3:
            return three_bare(data)
        if n == 4:
            return test_bare_four(data, timeout_ms)
    else:
        if upper_tail_obstruction(data, g) or excludes_gate(data, g):
            return False
        from windows4 import one_leaf_root

        if g == n and repeated_floor(n, data):
            return True
        if g < n and one_leaf_root(data, n, g):
            return True
        from leafbound import spectral_exclusion

        if spectral_exclusion(n, g, data):
            return False
        if n == 2 and g == 1 and not two_state(data):
            return parallel_one_leaf(data, timeout_ms)
    limit = monotonic() + timeout_ms / 1000 if timeout_ms else None
    try:
        eq, _ = polynomial_system(n, g, data, limit)
    except TimeoutError:
        return None
    return solve_formula(eq, timeout_ms)[0]


@dataclass(frozen=True)
class Bounds:
    lower: int
    upper: int
    reason: str
    gate_cost: int | None = None

    @property
    def exact(self):
        return self.lower == self.upper


def costs(data, timeout_ms=2000, search_seconds=12):
    """Exact decisions if the endpoints coincide. Timeout is per solver call.

    Do not interpret a timeout as exclusion. Use timeout_ms=0 to disable
    that limit. The number of variables in the final tests grows with n.
    """
    data = normalize(data)
    deadline = monotonic() + search_seconds if search_seconds and timeout_ms else None
    n0 = first_core(data)

    def singleton(k, why, proxy=None):
        return Bounds(k, k, why, proxy)

    if data[1] == data[2] == Q(1, n0 * n0):
        return singleton(n0, "homogeneous bare cycle")
    from threshold import reciprocal_cost

    candidate = reciprocal_cost(data)
    if candidate is not None:
        return singleton(candidate, "reciprocal family at two attachment sites", n0 + 2)
    if data[0].numerator == 1 and data[0] < 1 and data[1] == data[0] ** 2 and data[2] >= data[1]:
        # Here only (n0, two leaves) can improve on n0+3.
        z = exact_size(n0, 2, data, timeout_ms)
        if z is None:
            return Bounds(n0 + 2, n0 + 3, "finite-rate two-leaf test unresolved", n0 + 2)
        return singleton(n0 + 2 + int(not z), "two-leaf terminal decision", n0 + 2)
    if n0 == 2 and two_state(data):
        return singleton(2, "bare two-site ring")
    if n0 <= 3 and three_bare(data):
        return singleton(3, "bare three-site ring")
    if n0 == 2 and parallel_one_leaf(data, timeout_ms):
        return singleton(3, "two-site ring with one leaf")
    # The strict rise bound yields a uniform lower bound on the gates.
    low = 0
    high = n0
    while high > low:
        i = (low + high) // 2
        if excludes_gate(data, i):
            low = i + 1
        else:
            high = i
    min_g = low
    if n0 == min_g:
        if upper_tail_obstruction(data, n0):
            return singleton(2 * n0 + 1, "bounded pole locations", 2 * n0)
        if repeated_floor(n0, data):
            return singleton(2 * n0, "attained parabolic floor at finite affinity", 2 * n0)
    from windows4 import cover, one_leaf_root
    from dual import dual_total

    dual = dual_total(data, n0)
    if dual:
        return singleton(dual[0], "cubic support and matching leaf construction")
    if min_g <= 1 and one_leaf_root(data, n0, 1):
        if not min_g and n0 >= 4 and not bare_obstruction(data, n0):
            p = exact_size(n0, 0, data, timeout_ms)
            if p:
                return singleton(n0, "bare ring")
            if p is None:
                return Bounds(n0, n0 + 1, "bare cycle unresolved")
        return singleton(n0 + 1, "single-leaf transversal crossing")
    outer = cover(data, n0) if n0 < 64 else None
    if outer and outer[0] == outer[1]:
        return singleton(outer[0], "two-interval lower bound and leaf construction")
    # Find the least n+g with g>=1 by testing increasing diagonals.
    for proxy in range(n0 + max(1, min_g), 2 * n0 + 1):
        pairs = []
        for g in range(min(proxy // 2, proxy - n0), max(1, min_g) - 1, -1):
            n = proxy - g
            if deadline is not None and monotonic() >= deadline:
                lo = max(n0 + min_g, proxy - 1)
                hi = proxy + 1 if pairs else 2 * n0 + 1
                return Bounds(lo, hi, "search budget reached", proxy if pairs else None)
            try:
                if fixed_gate(data, n, g, deadline):
                    pairs.append((n, g))
            except TimeoutError:
                lo = max(n0 + min_g, proxy - 1)
                hi = proxy + 1 if pairs else 2 * n0 + 1
                return Bounds(lo, hi, "search budget reached", proxy if pairs else None)
        if pairs:
            break
    else:
        raise ArithmeticError("The all-site strict test must succeed at n0")
    low = max(n0 + min_g, proxy - 1)
    if low < proxy:
        pure = exact_size(proxy - 1, 0, data, timeout_ms)
        if pure:
            return singleton(proxy - 1, "bare cycle below the gate budget", proxy)
        if pure is False:
            low = proxy
    if min_g == 0:
        pairs.append((proxy, 0))
    decision = either(exact_size(n, g, data, timeout_ms) for n, g in pairs)
    if decision:
        return Bounds(low, proxy, "model at gate budget", proxy)
    if decision is False and low == proxy:
        return singleton(proxy + 1, "one additional leaf necessary", proxy)
    return Bounds(low, proxy + 1, "finite-rate test unresolved", proxy)


def repeated_floor(n, data):
    """At a finite affinity the floor may bind before the S ceiling."""
    f, s, k = normalize(data)
    b = Q(1, n * n)
    cap = 4 * central(data)[1] + 2 * b / 3
    if cap >= f * f:
        return s != b or k < b
    # cap = f_*^2 at the upper third-ratio threshold. At this point
    # the central third moment at the fourth-ratio floor is
    # f_* (f_*^2 - b)/8. A strict comparison ensures an earlier crossing.
    t = central(data)[2]
    return t < 0 or 64 * t * t < cap * (cap - b) ** 2


def bare_discriminant(n, data):
    """Hermite matrices for both end levels of the bare discriminant.

    This uses the periodic Jacobi inverse (see the accompanying note). The
    coefficient polynomials of each minor are reduced modulo gap^2=c^2-1.
    """
    import sympy as sp

    c, h = sp.symbols("c h")
    extras = sp.symbols("v5:" + str(n + 1))
    a, b, d = coefficients(data, c)
    asc = [c + h, 1, a, b, d, *extras]
    assert len(asc) == n + 1
    lead = asc[-1]
    # Power sums of the roots of lead^(n-1) p(t/lead), which is monic.
    coef = [1] + [asc[n - j] * lead ** (j - 1) for j in range(1, n + 1)]
    P = [n]
    for j in range(1, 2 * n - 1):
        value = -sum(coef[i] * P[j - i] for i in range(1, min(j, n + 1)))
        if j <= n:
            value -= j * coef[j]
        P.append(sp.expand(value))
    mat = sp.Matrix(n, n, lambda i, j: P[i + j])
    return asc, mat


def test_bare_four(data, timeout_ms=0):
    """Univariate real inequalities for the two quartic level polynomials."""
    import z3
    import sympy as sp

    c, h = sp.symbols("c h")
    var = z3.Real("c")

    def lift(expr):
        q = sp.Poly(expr, c, domain=sp.QQ)
        den, a = q.clear_denoms(convert=True)
        result = 0
        for v in a.all_coeffs():
            result = result * var + int(v)
        return result

    coeff, hmat = bare_discriminant(4, data)
    # For a quartic the top 3x3 block test plus discriminant is not
    # sufficient on the singular locus. Use every characteristic coefficient.
    out = [var > 1] + [lift(q) > 0 for q in coeff[2:]]
    for i, p in enumerate(hmat.charpoly().all_coeffs()[1:], 1):
        hpoly = sp.Poly((-1) ** i * p, h)
        x, y = 0, 0
        for (k,), v in hpoly.terms():
            if k % 2:
                y += v * (c * c - 1) ** (k // 2)
            else:
                x += v * (c * c - 1) ** (k // 2)
        out.extend([lift(x) >= 0, lift(x * x - (c * c - 1) * y * y) >= 0])
    return solve_formula(out, timeout_ms)[0]


def main():
    import argparse

    opts = argparse.ArgumentParser(description=__doc__)
    opts.add_argument(
        "data", nargs=3, metavar="RATIO", help="F S K in order, decimal or fraction strings"
    )
    opts.add_argument(
        "--timeout-ms",
        type=int,
        default=2000,
        help="per solver call and terminal build, 0 disables time limits",
    )
    opts.add_argument(
        "--seconds", type=int, default=12, help="soft budget on the gate search, 0 disables"
    )
    opts.add_argument(
        "--periods",
        action="store_true",
        help="try to certify every optimal period by separated intervals",
    )
    opts.add_argument(
        "--smt",
        nargs=2,
        type=int,
        metavar=("N", "G"),
        help="print a terminal n-site, g-leaf polynomial system to stdout",
    )
    import re

    args = opts.parse_args([" " + x if re.match(r"^-(?:\d|\.\d)", x) else x for x in sys.argv[1:]])
    if min(args.timeout_ms, args.seconds) < 0:
        opts.error("Budgets must be nonnegative")
    try:
        d = normalize(args.data)
        if args.smt:
            import z3

            eq, _ = polynomial_system(*args.smt, d)
            z = z3.SolverFor("QF_NRA")
            z.add(*eq)
            print(z.to_smt2())
            return
        if not attainable(None, None, d):
            print("Excluded at every size")
            return
        n = first_core(d)
        print("Smallest ring length", n, flush=True)
        ans = costs(d, args.timeout_ms, args.seconds)
        if ans.exact:
            print("Minimum total", ans.lower)
        else:
            print("Unresolved. Minimum total lies in", ans.lower, "through", ans.upper)
        print("Decision method", ans.reason)
        if ans.gate_cost is not None:
            print("Minimum n + designated sites", ans.gate_cost)
        if ans.reason.startswith("cubic support"):
            from dual import dual_total

            for row in dual_total(d, n)[1]:
                print(
                    "Support at",
                    row.n,
                    "sites, height ~",
                    float(row.height2.middle()) ** 0.5,
                    "slope magnitude ~",
                    float(row.slope2.middle()) ** 0.5,
                )
        if args.periods:
            from periods import all_periods

            r = all_periods(d)
            if r:
                check(ans.lower <= r.total <= ans.upper, "independent cost bounds")
                print("All optimal ring lengths", r.first, "through", r.last, "inclusive")
            else:
                print("No certificate for the full set of optimal ring lengths")
        if not ans.exact:
            raise SystemExit(2)
    except (ValueError, TypeError) as exc:
        opts.error(str(exc))


if __name__ == "__main__":
    main()
