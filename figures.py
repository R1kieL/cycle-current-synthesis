"""Vector figures for the realizability and inference results."""
from math import log, log10, sqrt
from fractions import Fraction as Q
from graphics import (canvas, axes, clip, line, dot, mapping, label, arrow, vertex, twins,
                      INK, SEA, MUTED, BLUE, GOLD, PINK, FAINT, CREAM, GRID, REG, BOLD)
from cycle import fourth


def cycle_with_paths(c, vertices, chains, radius=5.5, signs=True):
    for i in range(len(vertices)-1):
        line(c, [vertices[i], vertices[i+1]], MUTED, 1.6)
    if signs:
        arrow(c, vertices[-1], vertices[0], PINK, radius+1, 1.6)
    else:
        line(c, [vertices[0], vertices[-1]], PINK, 1.6)
    for v, branch in zip(vertices, chains):
        if branch:
            line(c, [v]+branch, GOLD, 1.3)
            for p in branch:
                dot(c, p, GOLD, .79*radius)
    for p in vertices:
        dot(c, p, INK, radius)


def region():
    c = canvas("floor", "Fixed period and affinity at a given noise level", 229)
    limits = (-4.5, 5.6, -7, 11)
    xy = mapping(27, 34, 220, 171, limits)
    ceiling = float(fourth(3, 1, 2, 0)[0])

    def curve(s):
        return float(fourth(3, 1, 2, Q(str(s)))[1])

    grid = [limits[0]+(ceiling-limits[0])*i/350 for i in range(351)]
    edge = [xy(x, curve(x)) for x in grid]
    clip(c, xy, limits)
    line(c, edge+[xy(ceiling, limits[3]), xy(limits[0], limits[3])], FAINT, 0, fill=FAINT)
    c.restoreState()
    axes(c, xy, limits, [-4, -2, 0, 2, 4], [-6, -3, 0, 3, 6, 9],
         "a    Three ring sites,  F = 2,  A = 3 log 2")
    line(c, edge, SEA, 1.9)
    line(c, [xy(ceiling, curve(ceiling)), xy(ceiling, 11)], GOLD, 1.2, (3, 2))
    dot(c, edge[-1], GOLD, 3, True)
    dot(c, xy(0, .08), BLUE, 3)
    label(c, *xy(.36, .55), "(0, 0.08)", BLUE, 8.5, BOLD)
    label(c, *xy(.12, 6.05), "Attainable", SEA, 10, BOLD, "center")
    label(c, *xy(1.64, -5.9), "Included", SEA, 8.5, BOLD)
    label(c, *xy(4.32, 9.24), "S < 83/18", GOLD, 8.3, BOLD, "right")
    line(c, [(259, 12), (259, 216)], GRID, .65)
    label(c, 273, 213, "b    Two possible structures", INK, 9.3, BOLD)
    for y, m, text, sub in ((122, 2, "Interior", "Two modes per site"),
                            (22, 1, "Lower edge", "One mode per site")):
        v = [(297, y+20), (322, y+54), (347, y+20)]
        chains = [[(297-10*i, y+20-7*i) for i in range(1, m+1)],
                  [(322, y+54+12*i) for i in range(1, m+1)],
                  [(347+10*i, y+20-7*i) for i in range(1, m+1)]]
        cycle_with_paths(c, v, chains, 5)
        label(c, 375, y+42, text, BLUE if m == 2 else SEA, 9.6, BOLD)
        label(c, 375, y+27, sub, MUTED, 8.2)
        label(c, 375, y+15, str(3+3*m)+" states shown", MUTED, 8.2)
    c.save()


def matching():
    c = canvas("reduction", "Matching finitely many cumulants at fixed core length and affinity", 152)
    label(c, 94, 137, "a    Heterogeneous rates and trees", INK, 9.6, BOLD, "center")
    label(c, 362, 137, "b    Identical local responses", INK, 9.6, BOLD, "center")
    v = [(55, 40), (55, 94), (135, 94), (135, 40)]
    cycle_with_paths(c, v, [[], [(34, 110), (12, 110)], [], [(153, 25), (175, 25)]])
    line(c, [(34, 110), (23, 88)], GOLD, 1.3)
    dot(c, (23, 88), GOLD, 4.35)
    for i, p in enumerate(v):
        vertex(c, p, i, INK, 7)
    v2 = [(x+266, y) for x, y in v]
    cycle_with_paths(c, v2, [[(301, 32), (281, 24)], [(301, 102), (281, 110)],
                             [(421, 102), (441, 110)], [(421, 32), (441, 24)]])
    for i, p in enumerate(v2):
        vertex(c, p, i, INK, 7)
    for x in (95, 361):
        label(c, x, 23, "net count", PINK, 8, BOLD, "center")
    label(c, 229, 97, "Preserve", SEA, 9.2, BOLD, "center")
    label(c, 229, 82, "first L cumulants", SEA, 9.2, BOLD, "center")
    arrow(c, (181, 67), (277, 67), SEA, 3, 1.55)
    label(c, 229, 47, "Same cycle length", MUTED, 8.5, REG, "center")
    label(c, 229, 35, "and affinity", MUTED, 8.5, REG, "center")
    c.save()


def inference():
    c = canvas("inference", "Inferring the number of sites at variable and fixed affinities", 210)
    lim = (96.5, 109.5, -5.7, 5.7)
    xy = mapping(27, 34, 187, 150, lim)
    axes(c, xy, lim, (97, 100, 103, 106, 109), (-5, -2.5, 0, 2.5, 5),
         "a    K gap in units of 0.0001", "Number of sites on the cycle", "")
    line(c, [xy(lim[0], 0), xy(lim[1], 0)], INK, .8)
    for n in range(97, 110):
        q = float(fourth(n, None, "1/4", 0)[1]+Q(9, 50))*1e4
        pt = xy(n, q)
        col = GOLD if q > 0 else SEA
        line(c, [xy(n, 0), pt], col, 1)
        dot(c, pt, col, 2.1)
    label(c, *xy(101.55, 2.2), "n = 102", GOLD, 8.4, BOLD)
    label(c, *xy(103.2, .29), "n = 103", SEA, 8.4, BOLD)
    label(c, *xy(97.2, -4.3), "Feasible below zero", SEA, 8.5, BOLD)
    line(c, [(228, 11), (228, 199)], GRID, .65)
    right = (100, 500, 190, 680)
    rz = mapping(260, 34, 197, 150, right)
    axes(c, rz, right, (100, 200, 300, 400, 500), (200, 300, 400, 500, 600),
         "b    Least affinity at each ring length", "Number of sites on the cycle", "A")
    line(c, [rz(100, 200), rz(500, 200)], GOLD, 1.25, (3, 2))

    def value(n):
        b = 1/n**2
        a, h = .75+4*b, 3*b+.18
        d = (h+sqrt(h*h+4*a*16*b*b/3))/(2*a)
        q = n*(.25-d)
        return n*log((q+1)/(q-1))
    pts = [rz(n, value(n)) for n in range(103, 501)]
    line(c, pts, SEA, 1.55)
    for n in (103, 121, 146, 281):
        dot(c, rz(n, value(n)), SEA, 2.2)
    label(c, *rz(122, 631), "103 sites", SEA, 8.5, BOLD)
    label(c, *rz(122, 590), "A near 651.76", SEA, 8.3, REG)
    label(c, *rz(315, 251), "Infimum 200", GOLD, 8.5, BOLD)
    label(c, *rz(240, 445), "Feasible above the curve", INK, 8.5, BOLD)
    c.save()


def equivalent():
    c = canvas("twins", "A single cycle and two parallel cycles with the same marked process", 136)
    twins(c, 4)
    c.save()


def states():
    from budget import gates, root, shape, data
    c = canvas("states", "A two-interval comparison and the cost of extra ring sites", 212)
    label(c, 24, 195, "a    Comparison density at 111 ring sites", INK, 9.3, BOLD)
    u, w = root(25, 111)
    _, a, t, v = shape(u, w.middle(), data(25))
    width = sqrt(12*float(v))
    b, h = float(t)-width/2, float(t)+width/2
    r = (1-float(w.middle()))/width
    a = float(a)
    # The disconnected windows have identical vertical scales.
    l1, l2 = (0, .011, 0, 120), (.21, .29, 0, 120)
    m1, m2 = mapping(24, 39, 74, 132, l1), mapping(116, 39, 91, 132, l2)
    line(c, [m1(0, 0), m1(0, 111), m1(a, 111), m1(a, 0)], SEA, .7, fill=FAINT)
    line(c, [m2(b, 0), m2(b, r), m2(h, r), m2(h, 0)], GOLD, .7, fill=CREAM)
    axes(c, m1, l1, (0, .01), (0, 40, 80, 120), "", "", "")
    line(c, [m2(.21, 0), m2(.29, 0)], MUTED, .65)
    for y in (40, 80, 120):
        line(c, [m2(.21, y), m2(.29, y)], GRID, .4)
    for x in (.22, .25, .28):
        xx, yy = m2(x, 0)
        line(c, [(xx, yy), (xx, yy-2.8)], MUTED, .65)
        label(c, xx, yy-11, str(x), MUTED, 7.8, REG, "center")
    for x in (103, 108):
        line(c, [(x-1, 36), (x+2, 42)], MUTED, .85)
    label(c, 40, 144, "111", SEA, 9.1, BOLD, "center")
    label(c, 161, 70, "19.82", GOLD, 9.1, BOLD, "center")
    label(c, 161, 116, "At least 20", GOLD, 8.9, BOLD, "center")
    label(c, 161, 104, "attachment sites", GOLD, 8.9, BOLD, "center")
    label(c, 115, 13, "Reciprocal eigenvalue", INK, 8.6, REG, "center")
    line(c, [(225, 10), (225, 196)], GRID, .65)
    lim = (102, 124, 127, 177)
    xy = mapping(258, 39, 193, 140, lim)
    axes(c, xy, lim, (103, 107, 111, 115, 119, 123), (131, 140, 150, 160, 170),
         "b    Fewest states in the entire graph", "Number of sites on the cycle", "")
    pts = [xy(n, n+gates(25, n)[0]) for n in range(103, 125)]
    line(c, pts, SEA, 1.35)
    for n, pt in enumerate(pts, 103):
        dot(c, pt, PINK if n in (110, 111, 112) else SEA, 2.3 if 110 <= n <= 112 else 1.7)
    label(c, *xy(104.1, 171.7), "103 + 70", SEA, 8.5, BOLD)
    label(c, *xy(110.6, 147), "Three optima", PINK, 8.8, BOLD)
    label(c, *xy(110.6, 143), "131 states", PINK, 8.8, BOLD)
    line(c, [xy(111, 141), xy(111, 133)], PINK, .75, (2, 1.5))
    c.save()


def draw():
    for f in (region, matching, inference, states, equivalent):
        f()
    print("Redrew the five vector figures.")


if __name__ == "__main__":
    draw()
