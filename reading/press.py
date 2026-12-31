"""Typesetting and vector primitives for the illustrated winding-current guide.

Coordinates are points from the top left. Text coordinates mark the baseline.
All artwork is generated with ReportLab. No system fonts are needed in English.
"""

from functools import lru_cache
from itertools import groupby
from math import atan2, cos, sin
from pathlib import Path
import re

from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.pdfdoc import PDFString
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

HERE = Path(__file__).resolve().parent
W, H = 556, 780
L, R, MID = 46, 510, 278
SPAN = R - L

PAPER = "#FCFBF7"
INK = "#211F1F"
TEXT = "#2A2827"
NOTE = "#555251"
LINE = "#C4B9A8"
PALE = "#E6E0D6"
RED = "#81283D"
BLUE = "#364F58"
BRASS = "#886337"
GILT = "#EBC58A"
PEARL = "#FFF7E7"
WINE = "#39141F"

BODY = "Book"
ROMAN = "Display"
ITALIC = "DisplayItalic"
SANS = "Label"
MEDIUM = "Semibold"


def fonts():
    files = {
        BODY: "SourceSerif4-Regular",
        ROMAN: "SourceSerif4Display-Regular",
        ITALIC: "SourceSerif4Display-It",
        SANS: "SourceSans3-Regular",
        MEDIUM: "SourceSans3-Semibold",
    }
    for name, stem in files.items():
        if name not in pdfmetrics.getRegisteredFontNames():
            pdfmetrics.registerFont(TTFont(name, str(HERE / "type" / (stem + ".ttf"))))


@lru_cache(maxsize=4096)
def advance(face, char):
    widths = pdfmetrics.getFont(face).face.charWidths
    if ord(char) not in widths:
        raise ValueError(f"Missing glyph {char!r} in {face}")
    return widths[ord(char)] / 1000


def polar(x, y, r, angle):
    return x + r * cos(angle), y - r * sin(angle)


def mix(first, last, t):
    return "#" + "".join(
        f"{round(int(first[i : i + 2], 16) * (1 - t) + int(last[i : i + 2], 16) * t):02X}"
        for i in (1, 3, 5)
    )


class Page:
    """A small common grid for the reading guide and the web illustration."""

    def __init__(self, out, width=W, height=H, faces=None):
        fonts()
        self.w, self.h = width, height
        self.path = Path(out)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.c = Canvas(
            str(out),
            pagesize=(width, height),
            invariant=1,
            pageCompression=1,
            lang="zh-Hans" if faces else "en",
            initialFontName=BODY,
            initialFontSize=12,
        )
        self.c.setAuthor("")
        self.c.setCreator("R1kieL / cycle-current-synthesis")
        self.faces = faces or {}
        self.zh = bool(faces)
        self.index = 0
        self.set_caps()

    def set_caps(self):
        self.c.setLineJoin(1)
        self.c.setLineCap(1)

    def box(self, x, y, w, h, col):
        self.c.setFillColor(col)
        self.c.rect(x, self.h - y - h, w, h, fill=1, stroke=0)

    def dot(self, x, y, r, fill=None, edge=None, pen=1):
        if fill:
            self.c.setFillColor(fill)
        if edge:
            self.c.setLineWidth(pen)
            self.c.setStrokeColor(edge)
        self.c.circle(x, self.h - y, r, fill=int(bool(fill)), stroke=int(bool(edge)))

    def pathline(self, pts, col=INK, pen=1, dash=None, fill=None):
        pts = iter(pts)
        x, y = next(pts)
        path = self.c.beginPath()
        path.moveTo(x, self.h - y)
        for x, y in pts:
            path.lineTo(x, self.h - y)
        if fill:
            path.close()
            self.c.setFillColor(fill)
        if pen:
            self.c.setLineWidth(pen)
            self.c.setStrokeColor(col)
        if dash:
            self.c.setDash(dash)
        self.c.drawPath(path, fill=int(bool(fill)), stroke=int(bool(pen)))
        if dash:
            self.c.setDash()

    def segment(self, x, y, x1, y1, col=INK, pen=1):
        self.c.setStrokeColor(col)
        self.c.setLineWidth(pen)
        self.c.line(x, self.h - y, x1, self.h - y1)

    def rule(self, y, x=L, right=R, col=LINE, pen=0.55):
        self.segment(x, y, right, y, col, pen)

    def diamond(self, x, y, r, col):
        self.pathline([(x - r, y), (x, y - r), (x + r, y), (x, y + r)], pen=0, fill=col)

    def link(self, x, y, w, h, dest, label):
        rect = (x, self.h - y - h, x + w, self.h - y)
        if isinstance(dest, int):
            self.c.linkRect(label, f"leaf{dest}", rect, relative=0, thickness=0)
        else:
            self.c.linkURL(dest, rect, relative=0, thickness=0, Contents=PDFString(label))

    def arrow(self, x, y, col=RED, sz=5.3, up=True):
        """Small diagonal arrows mark external references."""
        dy = sz if up else 0
        self.segment(x - sz * 1.15, y + dy * 0.55, x, y - dy * 0.6, col, 0.84)
        if up:
            self.pathline(
                [(x - sz, y - dy * 0.6), (x, y - dy * 0.6), (x, y - dy * 0.6 + sz)], col, 0.84
            )
        else:
            self.pathline(
                [(x - 0.65 * sz, y - 0.65 * sz), (x, y), (x - 0.65 * sz, y + 0.65 * sz)], col, 0.84
            )

    def glyph_face(self, c, face):
        if ord(c) >= 0x2E80 or c in "“”‘’《》":
            return self.faces.get(face, face)
        return face

    def runs(self, string, sz, face, gap):
        """Keep scripts and math in native text runs. A caret raises a power."""
        for item in re.split(r"(\^[−-]?\d+)", string):
            if not item:
                continue
            script = item[0] == "^"
            if script:
                item = item[1:].replace("-", "−")
            for f, chars in groupby(item, lambda c: self.glyph_face(c, face)):
                text = "".join(chars)
                size = 0.66 * sz if script else sz
                width = sum(advance(f, ch) for ch in text) * size + len(text) * gap
                yield text, f, size, (0.395 * sz if script else 0), width

    def width(self, s, size, face=BODY, gap=0):
        return sum(r[4] for r in self.runs(s, size, face, gap)) - gap

    def text(self, x, y, s, sz=13, face=BODY, col=INK, align="left", gap=0, limit=None):
        length = self.width(s, sz, face, gap)
        x -= {"left": 0, "mid": length / 2, "right": length}[align]
        if (limit and length > limit + 0.01) or x < 2 or x + length > self.w - 2:
            raise ValueError(
                f"Page {self.index}, {s!r} at {x:.1f} width {length:.2f}, limit {limit}."
            )
        obj = self.c.beginText(x, self.h - y)
        obj.setFillColor(col)
        if gap:
            obj.setCharSpace(gap)
        for chars, f, n, rise, _ in self.runs(s, sz, face, gap):
            obj.setFont(f, n)
            obj.setRise(rise)
            obj.textOut(chars)
        obj.setRise(0)
        if gap:
            obj.setCharSpace(0)
        self.c.drawText(obj)
        return length

    def small(self, x, y, s, col=NOTE, align="left", limit=None, sz=10.5, gap=1.25):
        return self.text(x, y, s, sz + (0.35 if self.zh else 0), MEDIUM, col, align, gap, limit)

    def wrap(self, s, measure, size, face):
        """Choose paragraph breaks together, keeping units and number groups intact."""
        if self.zh:
            words = re.findall(r"[A-Z][₀-₉]? [=<>] [0-9/,]+|[a-zA-Z0-9₀-₉.,+−^%=/-]+|.", s)
        else:
            words = re.findall(r"(?:[^ ]+ [=<>] )?[^ ]+ *", s)
        count = len(words)
        lengths = [self.width(word, size, face) for word in words]
        space = self.width(" ", size, face)
        cost = [float("inf")] * count + [0]
        breaks = [0] * count
        for start in range(count - 1, -1, -1):
            used = 0
            for end in range(start + 1, count + 1):
                word = words[end - 1]
                used += lengths[end - 1]
                width = used - (len(word) - len(word.rstrip(" "))) * space
                if width > measure + 0.01:
                    break
                if end < count and (
                    words[end][0] in "。，、！？：）》”’ =+×−≤>" or word[-1] in "“‘（《=+×≤"
                ):
                    continue
                slack = (measure - width) / measure
                badness = 0.12 + slack**2 + cost[end]
                if end == count:
                    badness = 0.12 + 0.09 * slack**2 + max(0, slack - 0.72) ** 2 * 3.5
                if badness < cost[start]:
                    cost[start] = badness
                    breaks[start] = end
        i = 0
        while i < count:
            j = breaks[i]
            if j <= i:
                raise ValueError(f"Can't set {s!r} at {measure} pt.")
            yield "".join(words[i:j]).rstrip(" ")
            i = j

    def paragraph(self, x, y, s, width, end, sz=13.7, lead=19.5, face=BODY, col=TEXT):
        lines = list(self.wrap(s, width, sz, face))
        last = y + (len(lines) - 1) * lead
        if last > end + 0.01:
            raise ValueError(
                f"Page {self.index} needs baseline {last:.1f} by {end}, lines {lines}"
            )
        for i, line in enumerate(lines):
            self.text(x, y + i * lead, line, sz, face, col, limit=width + 0.02)
        return last

    def trace(self, x, y, w, h, col=RED, pen=1.3):
        """Five signed events at 1, 2, 3, 5 and 8."""
        self.segment(x, y, x + w, y, col, pen * 0.7)
        for t, s in EVENTS:
            a = x + t * w / 9
            self.segment(a, y, a, y - h * s, col, pen)
            self.dot(a, y - h * s, pen * 1.35, col)


EVENTS = ((1, 1), (2, -1), (3, 1), (5, 1), (8, 1))


def arrowhead(p, x, y, u, v, unit):
    """A single direction on the observed channel."""
    r = unit
    p.pathline(
        [
            (x + 4.8 * r * u, y + 4.8 * r * v),
            (x - 3.5 * r * u + 3.7 * r * v, y - 3.5 * r * v - 3.7 * r * u),
            (x - 3.5 * r * u - 3.7 * r * v, y - 3.5 * r * v + 3.7 * r * u),
        ],
        pen=0,
        fill=RED,
    )


def marked_edge(p, a, b, unit=1):
    """Two directions on one line keep the channel count unambiguous."""
    x, y = a
    h, k = b
    angle = atan2(k - y, h - x)
    u, v = cos(angle), sin(angle)
    p.segment(x, y, h, k, RED, 2.65 * unit)
    for direction in (-1, 1):
        t = 0.5 + 0.201 * direction
        arrowhead(p, x + t * (h - x), y + t * (k - y), u * direction, v * direction, unit)


def vertex(p, x, y, state, u=1):
    """Marked endpoints, ordinary sites, and the highlighted slow branch."""
    if state == "slow":
        for r in (12, 15):
            p.dot(x, y, r * u, edge="#BD9759", pen=0.5 * u)
        p.dot(x, y, 8.5 * u, PAPER, BRASS, 1.2 * u)
        p.diamond(x, y, 5.3 * u, BRASS)
    elif state == "terminal":
        p.dot(x, y, 8 * u, PAPER, RED, 1.15 * u)
        p.dot(x, y, 5.8 * u, RED)
        p.dot(x, y, 1.65 * u, PAPER)
    else:
        p.dot(x, y, 5.6 * u, PAPER, BLUE, 1.45 * u)
        p.dot(x, y, 2.4 * u, BLUE)


def diagram(p, pts, edges, mark=(0, 1), slow=None, unit=1, double=False):
    """Render a diagram from indexed node positions and a list of undirected edges."""
    for i, j in edges:
        if {i, j} == set(mark):
            continue
        p.segment(*pts[i], *pts[j], BLUE, 1.45 * unit)
    if double:
        (x, y), (z, v) = pts[:2]
        for sign, color in ((1, RED), (-1, BLUE)):
            height = p.h - y
            p.c.setStrokeColor(color)
            p.c.setLineWidth((2.6 if sign > 0 else 1.45) * unit)
            p.c.bezier(
                x,
                height,
                x + 6 * unit,
                height + sign * 53 * unit,
                z - 6 * unit,
                height + sign * 53 * unit,
                z,
                p.h - v,
            )
        # Tangents of the marked arc. The two endpoints are level.
        for d in (-1, 1):
            t = 0.5 + 0.18 * d
            u = 1 - t
            a = x + (z - x) * t * t * (3 - 2 * t) + 18 * unit * u * t * (1 - 2 * t)
            b = y - 159 * unit * t * u
            dx = 6 * (z - x) * t * u + 18 * unit * (1 - 6 * t * u)
            dy = -159 * unit * (1 - 2 * t)
            angle = atan2(dy, dx)
            arrowhead(p, a, b, d * cos(angle), d * sin(angle), unit)
    else:
        marked_edge(p, pts[mark[0]], pts[mark[1]], unit)
    for i, (x, y) in enumerate(pts):
        kind = "terminal" if i in mark else "slow" if i == slow else "site"
        vertex(p, x, y, kind, unit)


def topology(p, pair, x, y, name, unit=1):
    """Keep the visible transition in the same position for both models."""
    offsets = {
        "six": [(-55, 0), (55, 0), (0, -49), (95, 44), (0, 51), (0, 92)],
        "seven": [(-55, 0), (55, 0), (0, 30), (-88, -49), (88, -49), (-26, 65), (9, 94)],
    }
    pts = [(x + unit * u, y + unit * v) for u, v in offsets[name]]
    edges = [(i, j) for i, j, _, _ in pair[name] if i < j]
    diagram(p, pts, edges, unit=unit)
