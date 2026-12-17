"""Conservative, explicit tests for the separated six versus seven experiment.

Use Q=1/9, C1=1, F=3, S=49/4, K=100 under the alternative. The null
either has at most six actual states, or admits a six-state explanation
of its first four cumulants. Every candidate must satisfy the stated
return-time bound. These formulae favor simple proofs over small constants.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction as R
from math import ceil, comb, factorial
from sympy import integer_nthroot

import sampling
from passage import moments
from realize import check, rational
from generator import count


def moment_bounds(K, span, L):
    """Upper bounds on E[W^j], j<=L, from M0 to M3 and a spectral endpoint."""
    K, span = map(rational, (K, span))
    M = [R(1), R(3, 2), R(59, 24), (R(75, 2) + 3 * K) / 24]
    if M[-1] < 0 or span <= 0 or not isinstance(L, int) or L < 1:
        raise ValueError("Need positive span, valid fourth bound and positive order")
    raw = [R(1)]
    for j in range(1, L + 1):
        total = R(0)
        for i in range(1, j + 1):
            u = M[i - 1] if i <= 4 else M[3] * span ** (i - 4)
            total += comb(j - 1, i - 1) * factorial(i) * u * raw[j - i]
        raw.append(total)
    return raw


@dataclass(frozen=True)
class Plan:
    T: R
    minimal: bool
    bits: int
    groups: int
    block: int
    duration: R
    cutoff: int = 0
    third_gap: R = R(0)
    sixth_bound: R = R(0)

    def decide(self, avg3, avg4, avg6):
        """True votes for K=100. Averages are raw or truncated as specified."""
        if not self.minimal:
            return avg4 > 340
        return avg6 > 2 * self.sixth_bound or avg4 > 300 or avg3 < R(99, 4) - self.third_gap / 2


def ceiling_eighth_root(value):
    """Least integer h with h^8 >= value, including exact powers."""
    value = rational(value)
    if value < 0:
        raise ValueError("Use a nonnegative argument")
    root, exact = integer_nthroot(ceil(value), 8)
    return int(root) + int(not exact)


def plan(T, minimal=False, bits=5):
    """Construct an exact sufficient duration for error probability <= 2^(-bits).

    The larger class allows a nonminimal null. The smaller class requires
    an actual six-state null, with the same lower observations.
    """
    T = rational(T)
    if T < 1 or not isinstance(bits, int) or bits < 1:
        raise ValueError("Use T >= 1 and a positive integer bit count")
    U = T + 2
    g = 2 * bits + 3
    if minimal:
        fast = moment_bounds(32, 6, 11)
        A = fast[6]
        gap = 8100 / moment_bounds(100, U, 5)[5]
        b = 1 + ceiling_eighth_root(4 * fast[11] / gap)
        n = ceil(24 * max(3 * b**6 / A, 3 * A * b * b / 2500, 48 * A / gap**2))
    else:
        n = ceil(8 * moment_bounds(100, U, 8)[8] / 10000)
        b, gap, A = 0, R(0), R(0)
    H = 2 * (n * g + 1) + 2 * U * (g + 1)
    return Plan(T, minimal, bits, g, n, H, b, gap, A)


@dataclass(frozen=True)
class Result:
    alternative: bool
    complete: bool
    votes: int
    completed_groups: int


def classify(record, design):
    """Decide using a complete signed stationary record of design.duration.

    If too few record levels are reached, return the null and mark the
    shortage. The probability bound already charges this event as an error.
    Use the full stated duration even if a partial record has no more jumps.
    """
    last = None
    now = R(0)
    value = record_level = index = groups = votes = 0
    a = b = c = R(0)
    for t, increment in record:
        t = rational(t)
        if not now < t <= design.duration or increment not in (-1, 1):
            raise ValueError("Invalid event ordering, time or sign")
        now = t
        value += increment
        if value > record_level:
            record_level = value
            if last is not None and groups < design.groups:
                w = t - last
                if not design.minimal or w <= design.cutoff:
                    b += w**4
                    if design.minimal:
                        a += w**3
                        c += w**6
                index += 1
                if index == design.block:
                    votes += int(design.decide(a / index, b / index, c / index))
                    groups += 1
                    index = 0
                    a = b = c = R(0)
            last = t
    done = groups == design.groups
    return Result(done and 2 * votes > groups, done, votes, groups)


def audit():
    from dataclasses import replace

    for k in (1, 2, 37, 2**50):
        tiny = R(1, 10**50)
        for x, expected in ((k**8 - tiny, k), (k**8, k), (k**8 + tiny, k + 1)):
            check(ceiling_eighth_root(x) == expected, "eighth root on either side and at equality")
    for T in (10**8, 10**10, 10**12, 10**15):
        large = plan(T)
        small = plan(T, True)
        U = T + 2
        full = moment_bounds(100, U, 8)
        upper = moment_bounds(32, 6, 11)
        check(
            upper[3] == full[3] == R(99, 4) and upper[4] == R(477, 2) and full[4] == R(885, 2),
            "third and fourth thresholds",
        )
        for name, graph in sampling.examples(T).items():
            h = upper if name[1] == "6" else full
            check(
                all(
                    y <= bound for y, bound in zip(moments(count(*graph, 8)), h[1:9], strict=True)
                ),
                "model below moment ceilings",
            )
        check(large.block * 10000 >= 8 * full[8] and 32 < large.block, "ordinary fourth mean")
        A, b, d = small.sixth_bound, small.cutoff, small.third_gap
        check(
            (b - 2) ** 8 * d < 4 * upper[11] <= (b - 1) ** 8 * d and d * full[5] == 8100,
            "printed cutoff and discarded tail bounds",
        )
        check(
            24 * max(3 * b**6 / A, 3 * A * b * b / 2500, 48 * A / d**2) <= small.block,
            "truncated tests",
        )
        for P in (large, small):
            check(
                P.duration >= 2 * (P.groups * P.block + 1) + 2 * U * (P.groups + 1),
                "initial passage",
            )
            check(classify([], P) == Result(False, False, 0, 0), "missing samples")
    # Deliberately short artificial blocks test the counting logic alone.
    demo = replace(large, groups=3, block=2)
    record = [(1, 1), (2, -1), (3, 1), (6, 1), (11, 1), (12, 1), (13, 1), (18, 1), (23, 1)]
    check(classify(record, demo) == Result(True, True, 2, 3), "majority of independent blocks")
    check(classify(record[:-1], demo) == Result(False, False, 1, 2), "incomplete majority")
    check(small.decide(0, 0, 0) and not small.decide(25, 230, 10), "truncated third statistic")
    check(
        small.decide(25, 230, 3 * A) and small.decide(25, 400, 10), "fourth and sixth statistics"
    )
    print("Two record tests, moment and probability bounds, and the incomplete case")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("T", nargs="?", default="1000000000000")
    parser.add_argument("--bits", type=int, default=5)
    args = parser.parse_args()
    for minimal in (True, False):
        try:
            design = plan(args.T, minimal, args.bits)
        except ValueError as exc:
            parser.error(str(exc))
        print("Actual six-state null" if minimal else "Six-state explanation")
        print("Passages per block", design.block, "groups", design.groups)
        print("Sufficient duration", design.duration)
