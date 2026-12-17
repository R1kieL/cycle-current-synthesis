"""Vector artwork for the three studies.

Floating-point numbers here are plotting coordinates only.
"""

from math import log10, log, sqrt
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
import graphics as g
from graphics import (
    INK,
    MUTED,
    GRID,
    BLUE,
    SEA,
    GOLD,
    PINK,
    BOLD,
    REG,
    line,
    vertex,
    dot,
    label,
)
from ladder import boundary

W = 464


def center(c, x, y, s, color=INK, size=9.2, face=REG):
    label(c, x, y, s, color, size, face, "center")


def graphs():
    c = g.canvas("graphs", "The same marked transition record with six and seven states", 174)
    for i, root in enumerate((111, 353)):
        center(
            c,
            root,
            160,
            ("a    Two cycles, six states", "b    One cycle, seven states")[i],
            INK,
            10.6,
            BOLD,
        )
        center(c, root, 138, "observed channel", GOLD, 9, BOLD)
        if not i:
            nodes = [(44, 127), (178, 127), (111, 91), (205, 85), (111, 51), (111, 15)]
            edges = [(0, 2), (1, 2), (1, 3), (0, 4), (1, 4), (4, 5)]
        else:
            nodes = [(299, 127), (407, 127), (353, 87), (262, 85), (444, 85), (353, 51), (353, 15)]
            edges = [(0, 2), (1, 2), (0, 3), (1, 4), (2, 5), (5, 6)]
        for a, b in edges:
            line(c, [nodes[a], nodes[b]], MUTED, 1.55)
        line(c, nodes[:2], GOLD, 2.5)
        for j, pt in enumerate(nodes):
            vertex(c, pt, j, INK if j < 2 else SEA, 9)
    line(c, [(232, 14), (232, 165)], GRID, 0.7)
    c.save()


def price():
    c = g.canvas("price", "A common direction and the maximum excess number of states", 167)
    label(c, 9, 153, "a    Permitted contact ratios", INK, 10.5, BOLD)
    label(c, 247, 153, "b    Maximum excess on a triangle", INK, 10.5, BOLD)
    line(c, [(232, 8), (232, 162)], GRID, 0.65)
    X = lambda x: 60 + x * 50
    for x, t in ((0.5, "0.5"), (1, "1"), (1.5, "1.5"), (2, "2"), (2.5, "2.5"), (3, "3")):
        line(c, [(X(x), 29), (X(x), 136)], GRID, 0.55)
        center(c, X(x), 16, t, MUTED, 8.6)
    for j, (l, r) in enumerate(((0.5, 2), (0.75, 3), (1, 1))):
        y = 120 - 33 * j
        label(c, 11, y - 3, ("Pole 1", "Pole 2", "Pin")[j], INK, 9.4, BOLD)
        if r > l:
            line(c, [(X(l), y), (X(r), y)], SEA, 2.2)
            for t in (l, r):
                dot(c, (X(t), y), SEA, 2.8)
        else:
            dot(c, (X(l), y), GOLD, 4.2)
    line(c, [(X(1), 32), (X(1), 135)], GOLD, 1.1, (3, 3))
    label(c, 118, 51, "common ratio", GOLD, 8.7, BOLD)
    xy = lambda a, b: (264 + (a - 3) * 14.9, 33 + 15.5 * b)
    for y in range(0, 7, 2):
        line(c, [xy(3, y), xy(15, y)], GRID, 0.6)
        label(c, 256, xy(3, y)[1] - 2.8, str(y), MUTED, 8.5, REG, "right")
    for i in range(3, 16):
        y = (i - 3) // 2
        x1, y1 = xy(i, y)
        if i % 2:
            center(c, x1, 19, str(i), MUTED, 8.4)
        line(c, [(x1, 33), (x1, y1)], BLUE, 1.3)
        dot(c, (x1, y1), BLUE, 2.8)
    center(c, 353, 4, "Minimum with unrestricted topology", INK, 8.5)
    c.save()


def path_example():
    c = g.canvas("meeting", "A single admissible leaf position in a five-site ring", 155)
    label(c, 8, 140, "a    Allowed weight at the first pole", INK, 10.1, BOLD)
    label(c, 232, 140, "b    A minimum single-cycle realization", INK, 10.1, BOLD)
    line(c, [(217, 10), (217, 149)], GRID, 0.6)
    xx = lambda x: 34 + (x - 22) * 75
    yy = lambda y: 76 + y * 18
    for val in (-2, 0, 2):
        line(c, [(xx(22), yy(val)), (xx(24), yy(val))], GRID if val else MUTED, 0.6)
        label(c, 27, yy(val) - 3, str(val), MUTED, 8.7, REG, "right")
    for x in (22, 23, 24):
        line(c, [(xx(x), yy(-2)), (xx(x), yy(2))], GRID, 0.7)
        center(c, xx(x), 24, str(x), INK, 9)
    center(c, 109, 7, "Left spectral weight", MUTED, 8.6)
    line(c, [(xx(22), yy(2)), (xx(24), yy(-2))], BLUE, 2)
    for i in (22, 24):
        dot(c, (xx(i), yy(46 - 2 * i)), BLUE, 2.3)
    dot(c, (xx(23), yy(0)), GOLD, 3.6)
    label(c, 119, 100, "zero at 23", GOLD, 9.1, BOLD)
    line(c, [(116, 99), (109, 94), (109, 83)], GOLD, 0.8)
    path = [(255, 108), (281, 69), (347, 69), (413, 69), (439, 108)]
    line(c, path, MUTED, 1.6)
    line(c, [path[0], path[-1]], GOLD, 2.45)
    center(c, 347, 116, "observed channel", GOLD, 8.9, BOLD)
    for i, end in ((0, (236, 69)), (1, (281, 24)), (4, (458, 69))):
        line(c, [path[i], end], MUTED, 1.4)
        dot(c, end, SEA if i == 1 else BLUE, 5)
    for j, v in enumerate(path):
        dot(c, v, INK if j in (0, 4) else SEA, 6.2)
    for j in range(1, 4):
        center(c, path[j][0] + (2 - j) * 10, 81, "j = " + str(j - 1), SEA, 8.9, BOLD)
    label(c, 294, 21, "internal leaf", SEA, 9, BOLD)
    c.save()


def critical():
    c = g.canvas("double", "Two spectral levels pin four diagonal values", 184)
    left, right = 33, 450
    f = lambda x: (2812 * x**6 - 28077 * x**4 + 27252 * x * x - 3472) / (
        9 * x * (2329 * x * x - 220)
    )
    xy = lambda x, y: (left + (right - left) * (x + 4) / 8, 98 + 36 * y)
    for y in (-1, 0, 1):
        line(c, [xy(-4, y), xy(4, y)], MUTED if not y else GRID, 0.65)
        label(c, 24, xy(0, y)[1] - 3, {1: "+1", 0: "0", -1: "-1"}[y], INK, 9, REG, "right")
    for x in (-4, -3, -2, -1, 0, 1, 2, 3, 4):
        x1, _ = xy(x, 0)
        center(c, x1, 20, str(x), MUTED, 8.6)
    center(c, (left + right) / 2, 4, "Spectral coordinate x", INK, 9)
    for x in (-sqrt(220 / 2329), 0, sqrt(220 / 2329)):
        line(c, [xy(x, -1.95), xy(x, 1.94)], GOLD, 0.85, (3, 3))
    for s in (-1, 1):
        pts = []
        for j in range(1700):
            x = s * (0.311 + j * (4 - 0.311) / 1699)
            y = f(x)
            if -1.92 <= y <= 1.92:
                pts.append(xy(x, y))
        line(c, pts, BLUE, 1.65)
    for x, y in ((-2, 1), (-0.5, -1), (0.5, 1), (2, -1)):
        px, py = xy(x, y)
        dot(c, (px, py), PINK, 3.1)
        center(
            c,
            px + (-6 if x == -0.5 else 6 if x == 0.5 else 0),
            py + (10 if y > 0 else -16),
            ("+" if x > 0 else "") + f"{x:g}",
            PINK,
            9.1,
            BOLD,
        )
    center(c, xy(0, 0)[0], 174, "Three poles", GOLD, 9.1, BOLD)
    c.save()


def ladder():
    c = g.canvas("ladder", "The smallest admissible network grows in steps at a finite drive", 187)
    end = sqrt(24 / 5)
    cuts = [-log10(-log(float(boundary(n)[0])) - end) for n in range(1, 16)]

    def xy(x, y):
        return 32 + 405 * x / 5.68, 33 + y * 3.85

    for k in (0, 5, 10, 15, 20, 25, 30):
        line(c, [xy(0, k), xy(5.68, k)], GRID, 0.65)
        label(c, 25, xy(0, k)[1] - 3, str(k), MUTED, 8.7, REG, "right")
    for j in range(6):
        center(
            c, xy(j, 0)[0], 19, ("1", "0.1", "0.01", "0.001", "0.0001", "0.00001")[j], MUTED, 8.6
        )
    for idx, color in ((0, SEA), (1, BLUE)):
        last = 0
        prev = 0
        for n, x in enumerate(cuts, 1):
            y = max(n, 2) if not idx else (4 if n == 1 else 2 * n + 1)
            if prev:
                line(c, [xy(last, prev), xy(last, y)], color, 0.95, (1.5, 2))
            line(c, [xy(last, y), xy(min(5.68, x), y)], color, 1.9)
            if prev and (idx or n > 2):
                dot(c, xy(last, prev), color, 2.15, True)
                dot(c, xy(last, y), color, 2.15)
            if x >= 5.68:
                break
            prev, last = y, x
    label(c, 37, 168, "Minimum total", BLUE, 10, BOLD)
    label(c, 130, 168, "Minimum ring length", SEA, 10, BOLD)
    label(c, 432, 168, "Weaker drive", MUTED, 9, BOLD, "right")
    left, top = xy(cuts[1], 7)
    line(c, [(left, top + 5), (left, 105), (left - 24, 105)], GOLD, 1.1)
    label(c, left - 28, 102, "A = log 9", GOLD, 9.5, BOLD, "right")
    center(
        c,
        235,
        3,
        "Affinity above the feasibility limit (log scale, decreasing to the right)",
        INK,
        8.7,
    )
    c.save()


def skellam():
    c = g.canvas(
        "shift", "Minimum networks at order eight on either side of the reference affinity", 180
    )
    for j, (title, n0, n1) in enumerate(
        [("a   Stronger", 4, 0), ("b   Matched", 3, 4), ("c   Weaker", 3, 3)]
    ):
        x = 77 + 155 * j
        center(c, x, 164, title, INK, 10.3, BOLD)
        a, b = x - 30, x + 30
        for s in (-1, 1):
            from reportlab.lib.colors import HexColor

            c.setStrokeColor(HexColor(GOLD if s == 1 else MUTED))
            c.setLineWidth(1.6)
            c.bezier(a, 133, a + 6, 133 + s * 25, b - 6, 133 + s * 25, b, 133)
        for cx, k in ((a, n0), (b, n1)):
            if k:
                line(c, [(cx, 133), (cx, 133 - k * 25)], MUTED, 1.45)
            dot(c, (cx, 133), INK, 6)
            for m in range(1, k + 1):
                dot(c, (cx, 133 - m * 25), SEA, 5.2)
        center(c, x, 7, f"{2 + n0 + n1} states", BLUE, 10, BOLD)
        if j:
            line(c, [(x - 77, 8), (x - 77, 172)], GRID, 0.6)
    c.save()


def speed():
    import kinetics as k

    q = "0.11181708"
    values = {n: float(k.bound(q, n).middle()) / 1e9 for n in range(20, 43)}
    c = g.canvas("speed", "Required peak escape rates with the same four observations", 177)
    label(c, 8, 161, "a   Fixed observations, varying ring length", INK, 10.4, BOLD)
    label(c, 294, 161, "b   Near the minimum", INK, 10.4, BOLD)
    line(c, [(278, 9), (278, 168)], GRID, 0.65)

    def plot(x0, x1, lo, hi, y0, y1, ticks, labels):
        def xy(n, r):
            return (x0 + (x1 - x0) * (n - lo) / (hi - lo), 34 + 95 * (r - y0) / (y1 - y0))

        for y in ticks:
            line(c, [xy(lo, y), xy(hi, y)], GRID, 0.55)
            label(c, x0 - 6, xy(lo, y)[1] - 2.8, str(y), MUTED, 8.7, REG, "right")
        for x in labels:
            center(c, xy(x, 0)[0], 19, str(x), MUTED, 8.8)
        for i in range(lo, hi + 1):
            pos = xy(i, values[i])
            if i != lo:
                line(c, [xy(i - 1, values[i - 1]), pos], BLUE, 1.35)
            dot(c, pos, GOLD if i == 26 else BLUE, 3 if i == 26 else 2)
        center(c, (x0 + x1) / 2, 4, "Ring sites", INK, 9)
        return xy

    label(c, 31, 142, "Peak escape infimum, in billions", MUTED, 9)
    label(c, 320, 142, "Same units", MUTED, 9)
    left = plot(31, 260, 20, 42, 5, 30, [5, 10, 15, 20, 25, 30], [20, 24, 28, 32, 36, 40, 42])
    right = plot(320, 450, 24, 28, 7.1, 7.4, [7.1, 7.2, 7.3, 7.4], [24, 25, 26, 27, 28])
    label(c, 47, 118, "Shortest ring", BLUE, 9, BOLD)
    line(c, [(44, 121), (35, 128)], BLUE, 0.8)
    x, y = left(26, values[26])
    line(c, [(x, y + 4), (x, 82), (x + 6, 82)], GOLD, 0.8)
    label(c, x + 10, 79, "Lowest peak", GOLD, 9, BOLD)
    x, y = right(26, values[26])
    line(c, [(x, y + 5), (x, 84)], GOLD, 0.85)
    center(c, x, 90, "26 sites", GOLD, 9.4, BOLD)
    c.save()


def rate_cap():
    from reportlab.lib.colors import HexColor

    c = g.canvas(
        "cap", "Raising the minimum from five states to seven with a finite exit ceiling", 177
    )
    center(c, 111, 162, "a   Five states, no rate ceiling", INK, 10.6, BOLD)
    center(c, 349, 162, "b   Seven states, ceiling 11,000", INK, 10.6, BOLD)
    line(c, [(231, 8), (231, 169)], GRID, 0.7)
    left = [(76, 102), (148, 102), (39, 60), (144, 53), (190, 67)]
    right = [(310, 121), (390, 121), (350, 76), (267, 90), (434, 90), (308, 42), (394, 42)]
    for s in (1, -1):
        c.setStrokeColor(HexColor(GOLD if s == 1 else MUTED))
        c.setLineWidth(1.9)
        c.bezier(76, 102, 78, 102 + s * 39, 146, 102 + s * 39, 148, 102)
    for p, edges in [
        (left, [(0, 2), (1, 3), (1, 4)]),
        (right, [(0, 2), (1, 2), (0, 3), (1, 4), (2, 5), (2, 6)]),
    ]:
        for i, j in edges:
            line(c, [p[i], p[j]], MUTED, 1.6)
    line(c, right[:2], MUTED, 1.6)
    line(c, [right[2], right[0]], GOLD, 2.1)
    for i, p in enumerate(left):
        dot(c, p, INK if i < 2 else SEA, 6.5)
    for i, p in enumerate(right):
        vertex(c, p, i, INK if i < 3 else (PINK if i == 6 else SEA), 8.5)
    center(c, 111, 26, "Peak escape rate", MUTED, 9)
    center(c, 111, 9, "Above 296,296,305", BLUE, 10, BOLD)
    center(c, 349, 9, "Peak escape rate below 11,000", BLUE, 10, BOLD)
    label(c, 402, 55, "Slow leaf", PINK, 8.8, BOLD)
    c.save()


def observation():
    import sampling as sp

    c = g.canvas("duration", "Finite lower bounds on the length of a record", 178)

    def xy(x, y):
        return 40 + (x - 8) * 49.5, 28 + 2.8 * y

    label(c, 7, 163, "Log base 10 of record duration", MUTED, 9.4, BOLD)
    for h in range(0, 41, 10):
        line(c, [xy(8, h), xy(16, h)], GRID, 0.65)
        label(c, 32, xy(8, h)[1] - 3, str(h), MUTED, 8.8, REG, "right")
    for j in range(8, 17):
        center(c, xy(j, 0)[0], 15, str(j), MUTED, 8.8)
    center(c, 234, 1.9, "Log base 10 of the return-time bound", INK, 9.1)
    first, second = [], []
    for j in range(8, 17):
        a, b = sp.compare(10**j)
        for points, bound in ((first, a), (second, b)):
            time = (sp.R(".02") - bound.initial) / bound.rate
            points.append(xy(j, log10(float(time))))
    for pts, color in [(first, SEA), (second, BLUE)]:
        line(c, pts, color, 1.9)
        for pt in pts:
            dot(c, pt, color, 2.5)
    label(c, 52, 128, "Six-state explanation", BLUE, 10.1, BOLD)
    label(c, 52, 116, "Quartic growth", BLUE, 9.2)
    line(c, [(132, 119), (169, 119), (233, 100)], BLUE, 0.85)
    label(c, 300, 59, "Six actual states", SEA, 10.1, BOLD)
    label(c, 300, 44, "Quadratic growth", SEA, 9.2)
    line(c, [(381, 67), (386, 70), (386, 78)], SEA, 0.85)
    c.save()


def passage_plot():
    c = g.canvas("passages", "First crossings of successive positive integers", 149)

    def pt(t, j):
        return 33 + 42 * t, 26 + 25 * j

    label(c, 7, 135, "Signed total", INK, 9.4, BOLD)
    for j in range(4):
        line(c, [pt(0, j), pt(9.7, j)], GRID, 0.6)
        label(c, 25, pt(0, j)[1] - 3, str(j), MUTED, 9, REG, "right")
    for t in range(10):
        center(c, pt(t, 0)[0], 12, str(t), MUTED, 8.8)
    label(c, 450, 12, "Time", INK, 9.1, REG, "right")
    path = [pt(0, 0)]
    for t, j in ((1, 1), (2, 0), (3, 1), (5, 2), (8, 3)):
        path.extend([(pt(t, j)[0], path[-1][1]), pt(t, j)])
    path.append(pt(9.7, 3))
    line(c, path, INK, 1.75)
    for t, j in [(1, 1), (5, 2), (8, 3)]:
        x, y = pt(t, j)
        line(c, [(x, y), (x, 116)], BLUE, 0.9, (3, 3))
        dot(c, (x, y), BLUE, 3.55)
    for l, r, v, color in [
        (0, 1, "Omit", MUTED),
        (1, 5, "First wait = 4", BLUE),
        (5, 8, "Second wait = 3", BLUE),
    ]:
        a, b = pt(l, 0)[0], pt(r, 0)[0]
        line(c, [(a + 2, 116), (b - 2, 116)], color, 1.15)
        for x in (a, b):
            line(c, [(x, 113), (x, 119)], color, 0.9)
        center(c, (a + b) / 2, 123, v, color, 9.2, BOLD)
    dot(c, pt(3, 1), GOLD, 3.3)
    label(c, 169, 66, "Return to 1", GOLD, 9.3, BOLD)
    line(c, [(165, 64), (160, 56)], GOLD, 0.88)
    c.save()


def rare_plot():
    from math import exp

    c = g.canvas("rare", "Long waits near the minimum rate", 184)
    label(c, 6, 168, "a   Long waits per scaled time", INK, 10.1, BOLD)
    label(c, 251, 168, "b   No wait longer than Z", INK, 10.1, BOLD)
    line(c, [(233, 9), (233, 178)], GRID, 0.7)
    xy = lambda x, y: (34 + 36 * (x - 1), 34 + 25 * (y + 3))
    for v in (-3, -2, -1, 0, 1):
        line(c, [xy(1, v), xy(6, v)], GRID, 0.6)
        label(c, 27, xy(1, v)[1] - 3, str(v), MUTED, 8.4, REG, "right")
    for x in range(1, 7):
        center(c, xy(x, -3)[0], 20, str(x), MUTED, 8.4)
    center(c, 124, 4, "Wait threshold in units of Z", INK, 8.8)
    label(c, 35, 147, "Log base 10 of normalized rate", MUTED, 8.3)

    def upper(x):
        if x <= 3:
            return 3 * log10(3 / (exp(1) * x))
        if x >= 4:
            return 4 * log10(4 / (exp(1) * x))
        return -x * log10(exp(1))

    line(c, [xy(1 + i / 60, upper(1 + i / 60)) for i in range(301)], BLUE, 2.1)
    line(c, [xy(1, -log10(exp(1))), xy(6, -6 * log10(exp(1)))], GOLD, 1.55, (3, 2))
    label(c, 77, 116, "Sharp upper bound", BLUE, 8.7, BOLD)
    line(c, [(72, 117), (52, 110), (44, 100)], BLUE, 0.75)
    label(c, 40, 49, "Shortest returns", GOLD, 8.7, BOLD)
    line(c, [(84, 59), (84, 76)], GOLD, 0.75)
    xy = lambda x, y: (273 + x * 17.5, 34 + 100 * y)
    for h in (0, 0.25, 0.5, 0.75, 1):
        line(c, [xy(0, h), xy(10, h)], GRID, 0.6)
        label(c, 267, xy(0, h)[1] - 3, f"{h:g}", MUTED, 8.4, REG, "right")
    for x in range(0, 11, 2):
        center(c, xy(x, 0)[0], 20, str(x), MUTED, 8.4)
    line(c, [xy(i / 25, exp(-i / (25 * exp(1)))) for i in range(251)], SEA, 2.0)
    label(c, 274, 147, "Limiting probability", MUTED, 8.3)
    center(c, 361, 4, "Scaled duration times excess", INK, 8.8)
    dot(c, xy(exp(1), exp(-1)), SEA, 3)
    label(c, 333, 87, "One expected", SEA, 8.7, BOLD)
    label(c, 333, 76, "long wait", SEA, 8.7, BOLD)
    c.save()


def draw(study=None):
    from studies import selected

    tasks = {
        "size": (ladder, skellam, speed, rate_cap),
        "topology": (graphs, price, path_example, critical),
        "time": (observation, passage_plot, rare_plot),
    }
    topic = selected(study)
    old = g.DIR
    g.DIR = Path(__file__).resolve().parent / "paper" / "figures"
    total = 0
    try:
        for name, group in tasks.items():
            if topic is None or topic == name:
                for render in group:
                    render()
                    total += 1
    finally:
        g.DIR = old
    return total


if __name__ == "__main__":
    draw()
