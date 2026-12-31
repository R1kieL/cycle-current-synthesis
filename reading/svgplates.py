"""Render the same line drawings in the print and web editions."""

from guide import Guide, example_motor, capped_pair, topology, intaglio, demo


def pair(x, y):
    return f"{x:.2f} {y:.2f}"


class Plate(Guide):
    """A small SVG surface for the vector primitives in reading/."""

    def __init__(self, view):
        self.c = self
        self.h = 780
        self.view = view
        self.buf = []

    def render(self):
        return (
            f'<svg viewBox="{self.view}" aria-hidden="true" fill="none" stroke-linejoin="round" stroke-linecap="round">'
            + "".join(self.buf)
            + "</svg>"
        )

    def dot(self, x, y, r, fill=None, edge=None, pen=1):
        self.buf.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" fill="{fill or "none"}" stroke="{edge or "none"}" stroke-width="{pen:.2f}"/>'
        )

    def segment(self, x, y, x1, y1, col, pen):
        self.buf.append(
            f'<path d="M{pair(x, y)}L{pair(x1, y1)}" stroke="{col}" stroke-width="{pen:.2f}"/>'
        )

    def pathline(self, pts, col="none", pen=1, dash=None, fill=None):
        assert dash is None
        path = "M" + "L".join(pair(x, y) for x, y in pts) + ("Z" if fill else "")
        self.buf.append(
            f'<path d="{path}" fill="{fill or "none"}" stroke="{col}" stroke-width="{pen:.2f}"/>'
        )

    def beginPath(self):
        self.path = ""
        return self

    def setStrokeColor(self, col):
        self.col = col

    def setLineWidth(self, pen):
        self.pen = pen

    def moveTo(self, x, y):
        self.path = "M" + pair(x, self.h - y)

    def curveTo(self, a, b, c, d, x, y):
        self.path += (
            "C" + pair(a, self.h - b) + " " + pair(c, self.h - d) + " " + pair(x, self.h - y)
        )

    def close(self):
        self.path += "Z"

    def drawPath(self, path):
        self.buf.append(
            f'<path d="{path.path}" stroke="{self.col}" stroke-width="{self.pen:.2f}"/>'
        )

    def bezier(self, x0, y0, *coords):
        self.beginPath()
        self.moveTo(x0, y0)
        self.curveTo(*coords)
        self.drawPath(self)

    # The HTML edition uses live, scalable text.
    def text(self, *args, **kwargs):
        pass

    small = text


def artwork():
    cover = Plate("-225 -196 450 392")
    intaglio(cover, 0, 0, 184)
    signal = Plate("0 0 58 26")
    signal.trace(2, 13, 54, 9, "currentColor", 1.45)
    motor = Plate("34 246 182 126")
    example_motor(motor)
    twins = Plate("18 191 520 182")
    networks = demo.compare_records()
    for name, x in (("six", 148), ("seven", 408)):
        topology(twins, networks, x, 260, name, 1.0)
    speeds = Plate("18 255 520 144")
    capped_pair(speeds)
    return {
        n: p.render()
        for n, p in zip(
            ("cover", "pulse", "motor", "twins", "cap"),
            (cover, signal, motor, twins, speeds),
            strict=True,
        )
    }
