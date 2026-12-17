"""Rebuild the vector diagrams without modifying the v0.1 figures."""

from math import cos, sin, radians, sqrt
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
import graphics as g
from counts import normalize
from dual import support
from orders import worst


def topology():
    c = g.canvas("topology", "A four-cumulant replacement at fixed ring length", 177)
    for offset, dense in ((92, True), (368, False)):
        g.label(
            c,
            offset,
            160,
            "Two branch sites" if dense else "At most three extra states",
            g.INK,
            10,
            g.BOLD,
            "center",
        )
        points = [
            (offset + 43 * cos(radians(i)), 71 + 43 * sin(radians(i)))
            for i in (234, 162, 90, 18, -54)
        ]
        g.line(c, points, g.INK, 1.5)
        g.arrow(c, points[-1], points[0], g.PINK, 6.5, 1.5)
        for j, pt in enumerate(points):
            g.dot(c, pt, g.SEA if j in (1, 3) else g.INK, 6)
        for j in (1, 3):
            p = points[j]
            sign = j - 2
            v = (p[0] + sign * 22, p[1] + 10)
            u = (v[0] + sign * 17, v[1] + 12)
            k = (v[0] + sign * 18, v[1] - 15)
            selected = [(p, v)]
            if dense or j == 3:
                selected.append((v, u))
            if dense:
                selected.append((v, k))
                if j == 1:
                    selected.append((u, (u[0], u[1] + 19)))
            for a, b in selected:
                g.line(c, [a, b], g.GOLD, 1.25)
                g.dot(c, b, g.GOLD, 4.5)
        g.label(
            c,
            offset,
            12,
            "5 on cycle, 7 outside" if dense else "5 on cycle, 3 outside",
            g.MUTED,
            8.6,
            g.REG,
            "center",
        )
    g.arrow(c, (185, 79), (274, 79), g.SEA, 1, 1.65)
    g.label(c, 230, 95, "Match orders 1 to 4", g.SEA, 8.7, g.BOLD, "center")
    g.label(c, 230, 61, "Affinity free", g.MUTED, 8.5, g.REG, "center")
    c.save()


def tangent():
    data = normalize(("1/4", "1/100", "-3/20"))
    c = g.canvas("cost", "Two supporting lines certify 58 states", 215)
    limits = (41.5, 54.5, 56.95, 72.2)
    xy = g.mapping(25, 36, 185, 149, limits)
    g.axes(
        c,
        xy,
        limits,
        [42, 45, 48, 51, 54],
        [58, 61, 64, 67, 70],
        "a    Minimum total at each period",
        "Ring length",
        "",
    )
    vals = {n: support(data, n) for n in range(42, 55)}
    g.line(c, [xy(41.5, 58), xy(54.5, 58)], g.GOLD, 1, (3, 2))
    for j, v in vals.items():
        g.dot(c, xy(j, v.upper), g.PINK if j == 46 else g.SEA, 3 if j == 46 else 2.3)
    g.label(c, *xy(43.0, 70.25), "71 at length 42", g.SEA, 8.5, g.BOLD)
    g.label(c, *xy(46, 61.1), "46 + 12", g.PINK, 8.8, g.BOLD, "center")
    g.line(c, [xy(46, 60.55), xy(46, 58.65)], g.PINK, 0.9)
    g.line(c, [(226, 12), (226, 200)], g.GRID, 0.65)
    lim = (43.75, 49.25, 57.55, 58.55)
    z = g.mapping(263, 36, 192, 149, lim)
    g.axes(
        c,
        z,
        lim,
        range(44, 50),
        [57.6, 57.8, 58, 58.2, 58.4],
        "b    Magnified lower bounds",
        "Ring length",
        "",
        fy=".1f",
    )
    g.line(c, [z(lim[0], 58), z(lim[1], 58)], g.MUTED, 1, (2, 3))
    for j, col in [(46, g.BLUE), (47, g.GOLD)]:
        row = vals[j]
        r = sqrt(row.height2.middle())
        slope = 1 - sqrt(row.slope2.middle())

        def height(n, j=j, r=r, slope=slope):
            return j + r + slope * (n - j)

        g.clip(c, z, lim)
        g.line(c, [z(i, height(i)) for i in (lim[0], lim[1])], col, 1.5)
        g.line(c, [z(i, height(i)) for i in ((lim[0], 46) if j == 46 else (47, lim[1]))], col, 2.5)
        g.dot(c, z(j, height(j)), col, 3, True)
        c.restoreState()
    g.label(c, *z(44, 58.27), "Use through 46", g.BLUE, 8.4, g.BOLD)
    g.label(c, *z(47, 58.42), "Use from 47", g.GOLD, 8.4, g.BOLD)
    g.label(c, *z(49.05, 57.92), "58", g.MUTED, 8.3, g.BOLD, "right")
    c.save()


def order():
    c = g.canvas("orders", "Maximum of the minimum state count over feasible lists", 195)
    lim = (1.48, 10.52, 0, 17)
    xy = g.mapping(22, 34, 202, 135, lim)
    g.axes(
        c,
        xy,
        lim,
        range(2, 11),
        [3, 6, 9, 12, 15],
        "a    Shortest admissible ring has 3 sites",
        "Highest observed order",
        "",
    )
    for j in range(2, 11):
        x, _ = xy(j, 0)
        for lo, hi, col in [
            (0, 3, g.INK),
            (3, worst(3, j) - int(j > 2 and j % 2 == 0), g.SEA),
            (worst(3, j) - 1, worst(3, j), g.GOLD),
        ]:
            if col == g.GOLD and (j == 2 or j % 2):
                continue
            if hi <= lo:
                continue
            _, a = xy(j, lo)
            _, b = xy(j, hi)
            g.line(c, [(x - 6, a), (x - 6, b), (x + 6, b), (x + 6, a)], col, 0, fill=col)
        g.label(c, x, xy(j, worst(3, j))[1] + 3, str(worst(3, j)), g.INK, 8.1, g.BOLD, "center")
    g.line(c, [(237, 13), (237, 182)], g.GRID, 0.7)
    g.label(c, 253, 177, "b    Two separated time scales", g.INK, 9.3, g.BOLD)
    lim = (0, 2.56, 0, 3.5)
    xy = g.mapping(264, 49, 184, 97, lim)
    g.axes(c, xy, lim, [0, 1, 2], [1, 2, 3], "", "Scaled reciprocal eigenvalue", "")
    for i in (1, 2):
        pts = [xy(i - 0.08, 0), xy(i - 0.08, 3), xy(i + 0.08, 3), xy(i + 0.08, 0)]
        g.line(c, pts, g.SEA, 0, fill=g.FAINT)
        g.line(c, pts, g.SEA, 1.5)
        g.label(c, *xy(i, 3.15), "Height 3", g.SEA, 8.3, g.BOLD, "center")
    g.label(c, 356, 8, "Schematic widths", g.MUTED, 8, g.REG, "center")
    c.save()


def threshold():
    from threshold import endpoint, limiting_constant

    c = g.canvas("threshold", "The fourth observation can force one more hidden state", 184)
    limits = (0, 0.518, 0.57, 2.10)
    xy = g.mapping(26, 36, 185, 118, limits)
    g.axes(
        c,
        xy,
        limits,
        [0, 0.1, 0.2, 0.3, 0.4, 0.5],
        [0.6, 1.0, 1.4, 1.8],
        "a    Forward coefficient",
        "Reciprocal index 1/m",
        "",
        fy=".1f",
    )
    value = float(limiting_constant().middle())
    g.line(c, [xy(0, value), xy(0.518, value)], g.GOLD, 1.3, (4, 3))
    g.label(c, *xy(0.497, 1.847), "Limit 1.970288", g.GOLD, 8.7, g.BOLD, "right")
    for m in [2, 3, 4, 5, 6, 7, 8, 10, 12, 16, 20, 25, 40, 80, 160]:
        d = float(endpoint(m).middle())
        a, b = xy(1 / m, d)
        g.dot(c, (a, b), g.SEA, 2.6)
        if m in (2, 3, 10):
            g.label(c, a - 6, b - 6, f"m = {m}", g.SEA, 8.5, g.BOLD, "right")
    g.line(c, [(229, 8), (229, 169)], g.GRID, 0.65)
    lim = (0, 1.6, 0, 2.0)
    z = g.mapping(279, 36, 174, 118, lim)
    g.axes(
        c,
        z,
        lim,
        [0, 0.5, 1, 1.5],
        [],
        "b    Total size from m = 3",
        "Relative to the threshold",
        "",
    )
    g.line(c, [z(1, 0), z(1, 1.87)], g.MUTED, 0.8, (2, 2))
    for height, low, high, caption, tint in [
        (0.5, 0, 1, "m + 3", g.SEA),
        (1.5, 1, 1.58, "m + 4", g.PINK),
    ]:
        g.label(c, *z(-0.06, height - 0.05), caption, tint, 9, g.BOLD, "right")
        g.line(c, [z(low, height), z(high, height)], tint, 2.5)
        g.dot(c, z(low, height), tint, 3.5)
    g.dot(c, z(1, 0.5), g.SEA, 3.5, True)
    g.label(c, *z(0.93, 1.38), "Third hidden state", g.PINK, 8.7, g.BOLD, "right")
    g.label(c, *z(0.93, 1.20), "required at equality", g.PINK, 8.3, g.REG, "right")
    c.save()


def short_levels():
    from short_ring import bisect_zero, root_polynomial, constants, cubic
    from fractions import Fraction as Q

    r = bisect_zero(root_polynomial, Q(".1697091"), Q(".1697092"), 90).middle()
    c0, D = constants(r)
    t = float(c0) + sqrt(float(c0 * c0 - 1))
    r = float(r)
    c = g.canvas("levels", "Two critical levels and the five-state interval", 190)
    limits = (0.37, 1.365, -0.076, 0.082)
    xy = g.mapping(31, 36, 181, 124, limits)
    g.axes(
        c,
        xy,
        limits,
        [0.4, 0.6, 0.8, 1, 1.2],
        [-0.06, -0.03, 0, 0.03, 0.06],
        "a    Two critical cubics",
        "Scaled reciprocal Z",
        "",
        fy=".2f",
    )
    g.line(c, [xy(0.37, 0), xy(1.365, 0)], g.MUTED, 0.7)
    for plus, col in [(True, g.BLUE), (False, g.GOLD)]:
        g.clip(c, xy, limits)
        pts = [xy(z, cubic(z, t, r, plus)) for z in [0.37 + 0.001 * j for j in range(996)]]
        g.line(c, pts, col, 1.55, () if plus else (4, 2))
        g.dot(c, xy(0.5625551565 if plus else 0.8810068493, 0), col, 2.6)
        c.restoreState()
    g.label(c, *xy(0.55, 0.014), "0.563", g.BLUE, 8.4, g.BOLD, "center")
    g.label(c, *xy(0.885, -0.021), "0.881", g.GOLD, 8.4, g.BOLD, "center")
    g.label(c, *xy(1.055, 0.045), "Minus", g.GOLD, 8.4, g.BOLD, "right")
    g.label(c, *xy(1.21, -0.071), "Plus", g.BLUE, 8.4, g.BOLD)
    g.line(c, [(228, 8), (228, 172)], g.GRID, 0.65)
    lim = (0.334, 0.344, 0, 2.0)
    z = g.mapping(250, 36, 197, 124, lim)
    g.axes(
        c,
        z,
        lim,
        [0.334, 0.336, 0.338, 0.34, 0.342, 0.344],
        [],
        "b    Five-state realizations",
        "Fourth ratio K",
        "",
        fx=".3f",
    )
    g.line(c, [z(0.34, 0), z(0.34, 1.9)], g.MUTED, 0.75, (2, 3))
    for j, value, title, col in [
        (1.45, 0.25 + 3 * (3 - 2 * sqrt(2)) ** 2, "Forward only", g.GOLD),
        (0.55, float(6 * D + Q(1, 4)), "Positive reverse rates", g.SEA),
    ]:
        g.label(c, *z(0.33428, j + 0.13), title, col, 8.8, g.BOLD)
        g.line(c, [z(0.334, j), z(value, j)], col, 2.1)
        g.dot(c, z(value, j), col, 3.2, True)
        g.label(c, *z(value, j - 0.25), f"{value:.5f}", col, 8.3, g.REG, "center")
    g.dot(c, z(0.34, 0.55), g.PINK, 3.3)
    g.label(c, *z(0.34024, 1.76), "K = 0.34", g.PINK, 8.5, g.BOLD)
    c.save()


def draw():
    prev = g.DIR
    g.DIR = Path(__file__).resolve().parent / "paper" / "figures"
    try:
        topology()
        tangent()
        order()
        threshold()
        short_levels()
    finally:
        g.DIR = prev


if __name__ == "__main__":
    draw()
