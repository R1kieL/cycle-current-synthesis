"""A winding ornament drawn as two interleaved families of closed curves.

The six outer and seven inner markers refer to the two network sizes.
The central trace repeats the five events used on the next page.
The curves themselves are decorative, not inferred paths.
"""

from math import sin, cos, pi
from press import WINE, GILT, PEARL, mix, polar


def filament(page, cx, cy, radius, offset, phase, color, width):
    """A polar curve and its analytic tangent, joined by cubic Hermite arcs."""
    step = 2 * pi / 132

    def point(t):
        a = 3 * t + 2 * offset + phase
        b = 3 * t - 1.3 * offset + phase
        r = radius * (0.65 + 0.24 * cos(a))
        angle = t + 0.28 * sin(b) + pi / 6
        speed = (1 + 0.84 * cos(b)) * r
        slope = radius * (-0.72 * sin(a))
        u, v = cos(angle), sin(angle)
        x, y = cx + r * u, page.h - cy + r * v
        return x, y, step / 3 * (slope * u - speed * v), step / 3 * (slope * v + speed * u)

    c = page.c
    line = c.beginPath()
    x, y, dx, dy = point(0)
    line.moveTo(x, y)
    for i in range(1, 133):
        a, b, da, db = point(i * step)
        line.curveTo(x + dx, y + dy, a - da, b - db, a, b)
        x, y, dx, dy = a, b, da, db
    line.close()
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.drawPath(line)


def intaglio(page, cx, cy, radius):
    """Build the medallion at final size. Stroke widths are in PDF points."""
    p = page
    for i in range(39):
        k = i / 38 - 0.5
        filament(p, cx, cy, radius, k, pi, mix("#97523C", "#F5C998", 0.5 + 0.5 * sin(k * 6)), 0.42)
        filament(p, cx, cy, radius, k, 0, mix("#B87550", "#FFE6B1", 0.5 + 0.5 * cos(k * 6)), 0.43)
    for r, color, width in [
        (0.307, "#BC8159", 0.52),
        (0.328, "#AF7556", 0.34),
        (0.927, "#B67B4D", 0.36),
        (0.966, "#E1AA70", 0.62),
        (1.008, "#A76C47", 0.36),
    ]:
        p.dot(cx, cy, radius * r, edge=color, pen=width)
    # Radial divisions. Interrupted at the six large dots.
    for i in range(180):
        a = pi / 2 + i * pi / 90
        if i % 30 in (0, 1, 29):
            continue
        length = 4.4 if i % 5 == 0 else 1.65
        p.segment(
            *polar(cx, cy, 0.966 * radius + 1.6, a),
            *polar(cx, cy, 0.966 * radius + 1.6 + length, a),
            GILT,
            0.46 if i % 5 == 0 else 0.35,
        )
    for n, r, phase in ((6, 0.966, pi / 2), (7, 0.307, pi / 2)):
        for i in range(n):
            x, y = polar(cx, cy, r * radius, phase + 2 * pi * i / n)
            if n == 6:
                p.dot(x, y, 5.2, WINE, GILT, 0.73)
                p.dot(x, y, 2.7, PEARL)
            else:
                p.dot(x, y, 2.6, WINE, GILT, 0.52)
                p.dot(x, y, 1.35, GILT)
    for a in (0, pi):
        x, y = polar(cx, cy, 1.008 * radius, a)
        p.segment(x, y, x + cos(a) * 33, y, "#CA8758", 0.58)
        p.diamond(x + cos(a) * 33, y, 2.2, GILT)
    p.trace(cx - 34, cy, 68, 9, GILT, 1.05)
