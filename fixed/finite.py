"""Exact state counts and finite real-algebraic tests at Q=exp(-A).

Use integer, fraction or decimal strings. Bounds survive a solver timeout.
The soft clock covers the terminal search, not the analytic decisions.
"""

import argparse
from dataclasses import dataclass
from time import monotonic

import z3 as z
from drive import R, bias, shortest, worst, rational_radical
from realize import rational, check
from rank_law import represent
import two
import ladder
import skellam
import gaps


def system(n, off, q, data, deadline=None):
    """A graph on n ring sites and AT MOST off others, through any order L.

    Each site may have several leaves. Distinct positive return times are
    sorted at a site. Merging coincident times does not change the jet.
    The second output exposes the variables for substitution checks.
    """
    q = bias(q)
    data = tuple(map(rational, data))
    mu = skellam.single(q, data)
    L = len(mu)
    if not isinstance(n, int) or n < 2 or not isinstance(off, int) or off < 0:
        raise ValueError("Need integer n >= 2 and off >= 0")

    def budget():
        if deadline is not None and monotonic() >= deadline:
            raise TimeoutError("Construction budget reached")

    budget()
    k = min(off, L // 2)
    body = []
    p = []
    b = []
    mult = []
    prod = 1
    leaves = []
    zero = [0] * (L + 1)
    unit = [1] + [0] * L
    a11, a12, a21, a22 = unit, zero, zero, unit

    def append(a, c, D):
        next_a = []
        next_c = []
        for j in range(L + 1):
            budget()
            v = c[j] + sum(D[i] * a[j - i] for i in range(1, j + 1))
            next_a.append(a[j] + (1 - b[-1]) * v)
            next_c.append(b[-1] * v)
        return next_a, next_c

    def lift(row, name, index):
        out = [z.Real(f"{name}_{index}_{j}") for j in range(len(row))]
        body.extend(e == v for e, v in zip(out, row, strict=True))
        return out

    for i in range(n):
        budget()
        u, r = z.Reals(f"p_{i} q_{i}")
        body.extend((u > 0, r > 0, r < 1))
        p.append(u)
        b.append(r)
        new = z.Real(f"rho_{i}")
        body.append(new == prod * r)
        prod = new
        local = []
        for j in range(k):
            budget()
            h, x, y = z.Reals(f"h_{i}_{j} x_{i}_{j} on_{i}_{j}")
            body.append(z.Or(z.And(h == 0, x == 0, y == 0), z.And(h > 0, x > 0, y == 1)))
            if j:
                body.append(z.Or(x == 0, x < local[-1][1]))
            mult.append(y)
            local.append((h, x))
        leaves.append(local)
        body.append(sum(h for h, _ in local) < u)
        D = [0, u]
        for j in range(2, L + 1):
            budget()
            D.append(sum(h * (-x) ** (j - 1) for h, x in local))
        D = lift(D, "D", i)
        left = append(a11, a21, D)
        right = append(a12, a22, D)
        a11, a21 = lift(left[0], "a", i), lift(left[1], "c", i)
        a12, a22 = lift(right[0], "b", i), lift(right[1], "d", i)
    body.extend((sum(p) == 1, prod == q))
    if mult:
        body.append(sum(mult) <= off)
    for j, value in enumerate(mu, 1):
        body.append(a11[j] + a22[j] == (1 - q) * (-1) ** (j - 1) * value)
    return body, (p, b, leaves)


def solver(n, off, q, data, deadline=None):
    clauses, _ = system(n, off, q, data, deadline)
    result = z.SolverFor("QF_NRA")
    result.add(*clauses)
    return result


def terminal(n, off, q, data, deadline=None):
    """Return True, False or None (unknown)."""
    data = tuple(data)
    if deadline is not None and monotonic() >= deadline:
        return None
    solved = gaps.decide(n, off, q, data)
    if solved is not None:
        return solved
    try:
        engine = solver(n, off, q, data, deadline)
    except TimeoutError:
        return None
    if deadline is not None:
        left = deadline - monotonic()
        if left <= 0:
            return None
        engine.set(timeout=max(1, min(2**31 - 1, int(1000 * left))))
    status = engine.check()
    if status == z.sat:
        return True
    if status == z.unsat:
        return False
    return None


@dataclass(frozen=True)
class Bounds:
    period: int
    lower: int
    upper: int
    reason: str

    @property
    def exact(self):
        return self.lower == self.upper


def analytic(q, data):
    """Analytic decisions and an initial certified interval."""
    q = bias(q)
    data = tuple(map(rational, data))
    if not data or data[0] <= 0:
        raise ValueError("Start with F > 0")
    L = len(data) + 1

    def exact(n, v, method):
        return Bounds(n, v, v, method)

    if q == R(1, 49) and 5 <= L <= 8:
        # Optional specialized certificates. The cover uses the exact
        # prefix, with no matching tolerance or replacement of other data.
        from invisible import list_at

        if data == list_at(1, L):
            from detection import fifth
            from sixth_order import triangle, longer
            from pinning import recognize

            if L == 5:
                fifth()
                longer(5)
                return exact(3, 6, "fifth-order cover and positive completion")
            triangle()
            longer()
            proof = recognize(q, list_at(1, 9), 3)
            check(proof is not None, "valid completion of the shorter list")
            return exact(3, proof.total, "sixth-order cover and positive completion")
    if L in (3, 4) and data[0] == 3 and (L == 3 or data[-1] == 100):
        v = R(9, 4) - data[1] / 6
        if R(1, 5) <= v <= R(1, 4):
            row = ladder.staircase(q, v)
            if row is None:
                return None
            return exact(row.ring, row.third if L == 3 else row.fourth, "drive staircase")

    if L <= 4:
        val = two.cost(q, data)
        if val is not None:
            return exact(2, val, "two-site classification")
    one = represent(skellam.single(q, data))
    if one:
        return exact(2, L + 2 - one.rank, "single-site rank")
    if L > 4 and data[0] > 1 and all(t == 1 for t in data[1:]):
        ref = (data[0] - 1) / (data[0] + 1)
        val = skellam.minimum(ref, q, L)
        if val is not None:
            return exact(2, val, "Skellam comparison")
    n = shortest(q, data)
    if n is None:
        return None
    if L == 2:
        return exact(n, n, "bare period at order two")
    u = rational_radical(q, n)
    if u is not None and data[0] == (1 + u) / (n * (1 - u)):
        return exact(n, n, "homogeneous noise equality")
    if n <= 3 and L >= 5:
        from pinning import recognize

        solution = recognize(q, data, n)
        if solution:
            return exact(n, solution.total, "double-edge interpolation")
    # A first bare obstruction and the one-attachment threshold.
    a, b = two.coefficients(q, data[:2])
    add = 0
    if a <= 0 or b < 0 or b == 0 and n >= 3:
        add = 1
    if (
        a <= 0
        and b <= a * a
        or a > 0
        and two.truth(a < two.ell(q) / 4)
        and two.two_gates(a, b, two.ell(q))
    ):
        add = 2
    if L >= 4:
        d = two.coefficients(q, data[:3])[2]
        if d < 0 or d == 0 and n >= 4:
            add = max(add, 1)
    if L >= 3 and data[0] > 1 and all(t == 1 for t in data[1:]):
        ref = (data[0] - 1) / (data[0] + 1)
        if q > ref:
            add = max(add, 2 * ((L + 1) // 2 - 1))
    # No exact bare polynomial can have a nonzero term past its degree.
    row = skellam.single(q, data)
    if any((-1) ** i * x < 0 for i, x in enumerate(row)):
        add = max(add, 1)
    # Local variance on the right tail of the spectral counting density.
    f, s = data[:2]
    v = f * f / 4 - s / 6
    if a < 0 and v > 0 and two.truth(f / 2 >= two.ell(q) + two.root(3 * v)):
        # When V>T_1 the rank law gives one attachment through S.
        # Otherwise the shortest prefix period already counts gates.
        gates = 1 if b > a * a else shortest(q, data[:2])
        check(gates is not None, "feasible three-term prefix")
        add = max(add, gates)
        if L == 3:
            return exact(n, n + gates, "right-tail variance")
    upper = worst(n, L)
    lower = n + add
    check(lower <= upper, "initial bounds")
    return Bounds(n, lower, upper, "period and attachment bounds")


def minimum(q, data, timeout_ms=3000):
    """Use exact special cases, then search totals and periods in order.

    The clock is soft. It is checked between individual algebraic operations
    and is passed to each solver. Zero disables it. A solver reporting
    unknown never moves the lower bound.
    """
    q = bias(q)
    data = tuple(map(rational, data))
    if not isinstance(timeout_ms, int) or timeout_ms < 0:
        raise ValueError("Use a nonnegative integer timeout")
    result = analytic(q, data)
    if result is None or result.exact:
        return result
    deadline = monotonic() + timeout_ms / 1000 if timeout_ms else None
    n0 = result.period
    lower = result.lower
    for total in range(lower, result.upper):
        for n in range(n0, total + 1):
            if deadline is not None and monotonic() >= deadline:
                return Bounds(n0, total, result.upper, "terminal budget")
            feasible = terminal(n, total - n, q, data, deadline)
            if feasible is None:
                return Bounds(n0, total, result.upper, "terminal test unresolved")
            if feasible:
                return Bounds(n0, total, total, "finite-rate decision")
    return Bounds(n0, result.upper, result.upper, "all smaller totals excluded")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("Q", help="exp(-A), a rational in (0,1)")
    parser.add_argument("obs", nargs="+", help="F S K C5/C1 C6/C2 ...")
    parser.add_argument("--timeout-ms", type=int, default=3000)
    parser.add_argument("--smt", nargs=2, metavar=("PERIOD", "MAX_OFF"), type=int)
    args = parser.parse_args()
    try:
        if args.smt is not None:
            print(solver(*args.smt, args.Q, args.obs).to_smt2())
            return 0
        ans = minimum(args.Q, args.obs, args.timeout_ms)
    except (ValueError, TypeError, ZeroDivisionError) as err:
        parser.error(str(err))
    if ans is None:
        print("Infeasible at every period")
        return 0
    print("Shortest ring", ans.period)
    if ans.exact:
        print("Minimum total", ans.lower)
    else:
        print("Unresolved. Proved interval", ans.lower, ans.upper)
    print("Reason", ans.reason)
    return 0 if ans.exact else 2


if __name__ == "__main__":
    raise SystemExit(main())
