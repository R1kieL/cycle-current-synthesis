"""Three small experiments for What Can One Current Reveal?

Run python -I -S -B reading/demo.py size, topology or time from the root.
All decisions are rational. No installed packages or network are needed.
"""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "fixed" / "data"
sys.path[:0] = [str(ROOT / "fixed"), str(ROOT / "minimum"), str(ROOT)]


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def costs():
    """Recheck the separated solutions in Section 6 of the minimum paper.

    At the chosen period, Theorem 5 gives a strict lower bound n+R
    and an attaining construction with max(2, floor(R)+1) leaves.
    Enclose the needed root by bisection, with no root finder.
    """
    from budget import Box, shape, floor_sqrt
    from cycle import minimum_period
    from windows4 import moments

    obs = ("1/4", "1/100", "-3/20")
    first = minimum_period(obs)
    require(first == 42, "shortest feasible period")
    values = moments(obs)
    totals = {}
    for n in range(first, 59):
        step = F(1, n)
        left, right = F(45, 100), F(53, 100)
        require(shape(step, left, values)[0] > 0 > shape(step, right, values)[0], "root bracket")
        for _ in range(80):
            mid = (left + right) / 2
            if shape(step, mid, values)[0] > 0:
                left = mid
            else:
                right = mid
        w = Box(left, right)
        residual, a, center, var = shape(step, w, values)
        require(residual.lo <= 0 <= residual.hi, "moment equation")
        gap = center.lo - a.hi
        require(gap > 0 and gap**2 > 27 * var.hi >= 27 * var.lo > 0, "separation")
        square = (1 - w) ** 2 / (12 * var)
        r = floor_sqrt(square.lo) + 1
        require(
            2 <= r <= n and (r - 1) ** 2 < square.lo <= square.hi < r**2,
            "integer lower bound and matching construction",
        )
        totals[n] = n + r
    require(
        totals[42] == 71
        and totals[46] == 58
        and all(cost > 58 for n, cost in totals.items() if n != 46),
        "unique optimal length",
    )
    return totals


def size():
    totals = costs()
    print("Ring sites    Extra states    Minimum total")
    for n, cost in totals.items():
        print(f"{n:10} {cost - n:15} {cost:16}", " <- smallest" if cost == 58 else "")
    print("Any longer ring already has more than 58 states before adding branches.")


def kernels(edges, point):
    """Four transforms for the next signed event, starting at either terminal."""
    from generator import solve

    n = 1 + max(max(i, j) for i, j, _, _ in edges)
    # The silent generator keeps the escape rate of each marked transition.
    m = [[F(point) if i == j else F(0) for j in range(n)] for i in range(n)]
    rhs = [[F(0)] * n for _ in range(2)]
    for i, j, rate, sign in edges:
        rate = F(rate)
        require(
            rate > 0 and sign == int((i, j) == (0, 1)) - int((i, j) == (1, 0)), "marked channel"
        )
        m[i][i] += rate
        if sign:
            rhs[i][i] += rate
        else:
            m[i][j] -= rate
    col = [solve(m, r) for r in rhs]
    return tuple(tuple(c[i] for c in col) for i in range(2))


def compare_records():
    """Use interpolation only to decide equality, never to fit an unknown rate."""
    pair = json.loads((DATA / "marked-pair.json").read_text(encoding="utf-8"))
    left, right = pair["six"], pair["seven"]
    require([len({i for i, j, r, s in e}) for e in (left, right)] == [6, 7], "state counts")
    # Each resolvent entry has numerator degree <= n-1 and denominator
    # degree <= n. The cross-product difference has degree <= 6+7-1.
    # At 13 distinct points exact equality forces the zero polynomial.
    for point in range(13):
        a, b = kernels(left, point), kernels(right, point)
        require(a == b, f"waiting laws differ at z={point}")
        if point == 0:
            require(all(sum(row) == 1 and min(row) > 0 for row in a), "event probabilities")
    return pair


def topology():
    compare_records()
    print("6 states, two cycles  |  7 states, one cycle")
    print("All four transforms agree at 13 exact arguments.")
    print("Their cross-products differ by polynomials of degree at most 12.")
    print("This certifies equal waiting laws. The minimum sizes need the proof in the paper.")


def comparison():
    """Read the stored graphs and change the slow times for the second horizon."""
    import sampling_replay as replay

    graphs = replay.read_rows("observation-pairs.csv")
    T, H = 10**17, 10**43
    fast = replay.block_check(T)
    require(fast[2] < H, "sufficient prefix")
    a, x = replay.retime(graphs["A7"], T)
    b, _ = replay.retime(graphs["B7"], T, x)
    require(replay.check_triangle(a, T)[0] == 100, "alternative")
    require(
        replay.check_triangle(b, T)[0] == replay.check_triangle(graphs["B6"], T)[0],
        "six-state explanation",
    )
    u, v = replay.calibrated(T, F(29, T))
    third = replay.series(v)[0][2]
    require(
        abs(third - replay.CENTER) <= F(29, T) and replay.check_triangle(v, T, S=third)[0] == 100,
        "calibration interval",
    )
    for first, second, threshold in ((a, b, F(".00390")), (u, v, F("1e-8"))):
        sq, _, _ = replay.distance(first, second, H)
        require(sq < threshold**2, "full-path variation bound")
    return fast


def slow_leaf():
    import sampling_replay as replay

    refined = replay.read_rows("shorter-return.csv")["graph"]
    peak = replay.check_triangle(refined, 210434, replay.Q - F(1, 10**8))[1]
    prob = replay.stationary(refined)[6]
    mean = 1 / refined[6, 2, 0]
    flux = prob / mean
    bound = prob + 10**12 * flux
    require(
        peak < 11000
        and 210433 < mean < 210434
        and 1 / flux > F("2.03e20")
        and bound < F("4.926e-9"),
        "stationary rare visit",
    )
    return mean, flux, bound


def time():
    fast = comparison()
    print("Q = 1/9, T = 10^17, H = 10^43. Section 7.1 of the observation paper.")
    print("Actual six, exact S       correct >= 96.875% on either hypothesis")
    print("A six-state explanation   correct <  50.195% on one equal-prior pair")
    print("Actual six, S +/- 29/T    correct <  50.0000005% on another equal-prior pair")
    print("Sufficient duration for the first test:", fast[2])
    mean, _, bound = slow_leaf()
    print("Separate example at Q = 1/9 - 10^-8, H = 10^12.")
    print(
        f"Mean return {float(mean):.3f}, visit probability bounded by {float(bound):.6g} (rounded)."
    )


def main():
    runs = {"size": size, "topology": topology, "time": time}
    marker = ROOT / "fixed/STUDY"
    if marker.is_file():
        topic = marker.read_text(encoding="utf-8").strip()
        runs = {topic: runs[topic]}
    parser = argparse.ArgumentParser(
        description=__doc__ if len(runs) > 1 else "Run the included experiment."
    )
    parser.add_argument("topic", choices=runs)
    runs[parser.parse_args().topic]()


if __name__ == "__main__":
    main()
