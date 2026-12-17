"""Build the eight-page reader's guide with deterministic vector artwork.

Run from any directory with Python 3.12 and the root requirements installed.
The three numerical examples are recomputed from the public project files.
"""

import json
import math
from pathlib import Path
import re

import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

import demo

HERE = Path(__file__).resolve().parent
REPO = "https://github.com/R1kieL/cycle-current-synthesis"
TAG = REPO + "/blob/v0.3.1/"
PAPERS = [
    "output/pdf/synthesis.pdf",
    "minimum/output/pdf/minimum.pdf",
    "fixed/output/pdf/fixed.pdf",
    "fixed/output/pdf/invisible.pdf",
    "fixed/output/pdf/sampling.pdf",
]
W, H = 560, 752
L, R = 40, 520
INK = "#0F303D"
BODY = "#213E48"
GRAY = "#46626B"
PAPER = "#FAF9F4"
RULE = "#BACBCB"
SEA = "#006C65"
MINT = "#9BE3CB"
MIST = "#E2EFEB"
ORANGE = "#B44318"
PEACH = "#FFAF71"
WARM = "#F9E7D7"
WHITE = "#FFFFFF"
RED = "#A12F50"
BLUE = "#24568D"
REG = "Vera"
BOLD = "VeraBold"
HEAD = "Times-Bold"


def fonts():
    directory = Path(reportlab.__file__).parent / "fonts"
    for key, f in [(REG, "Vera.ttf"), (BOLD, "VeraBd.ttf")]:
        pdfmetrics.registerFont(TTFont(key, str(directory / f)))


class Guide:
    """Layout uses a top-left origin. The y argument of text is a baseline."""

    def __init__(self, words, out, faces=None):
        fonts()
        out.parent.mkdir(parents=True, exist_ok=True)
        self.c = Canvas(str(out), pagesize=(W, H), invariant=1, pageCompression=1)
        self.c.setTitle(words["title"])
        self.c.setSubject(words["sub"])
        self.c.setAuthor("")
        self.c.setCreator("R1kieL / cycle-current-synthesis")
        self.d = words
        self.faces = faces or {}
        self.cjk = bool(faces)
        self.family = [
            self.cover,
            self.measurement,
            self.cost,
            self.topology,
            self.cap,
            self.rare,
            self.time,
            self.index,
        ]

    def rect(self, x, y, w, h, col):
        self.c.setFillColor(HexColor(col))
        self.c.rect(x, H - y - h, w, h, stroke=0, fill=1)

    def dot(self, x, y, r, col):
        self.c.setFillColor(HexColor(col))
        self.c.circle(x, H - y, r, fill=1, stroke=0)

    def line(self, points, color=RULE, weight=1, dotted=False):
        c = self.c
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(weight)
        c.setDash([2, 4] if dotted else [])
        path = c.beginPath()
        path.moveTo(points[0][0], H - points[0][1])
        for x, y in points[1:]:
            path.lineTo(x, H - y)
        c.drawPath(path)
        c.setDash()

    def rule(self, y, x=L, right=R, col=RULE):
        self.line([(x, y), (right, y)], col, 0.7)

    def arrow(self, x, y, col, r=4):
        self.line([(x - r * 2, y), (x, y)], col, 1.3)
        self.line([(x - r, y - r), (x, y), (x - r, y + r)], col, 1.3)

    def area(self, x, y, w, h, target):
        box = (x, H - y - h, x + w, H - y)
        if isinstance(target, int):
            self.c.linkRect("", f"p{target}", box, relative=0, thickness=0)
        else:
            self.c.linkURL(target, box, relative=0, thickness=0)

    def font(self, s, face):
        if self.cjk and (face == HEAD or any(ord(c) > 255 for c in s)):
            return self.faces[face]
        return face

    @staticmethod
    def runs(s, sz):
        for r in re.split(r"(\^-?\d+)", s):
            if r.startswith("^"):
                yield r[1:], 0.65 * sz, 0.39 * sz
            elif r:
                yield r, sz, 0

    def width(self, s, sz, face=REG):
        face = self.font(s, face)
        return sum(pdfmetrics.stringWidth(r, face, n) for r, n, _ in self.runs(s, sz))

    def text(self, x, y, s, sz=11, face=REG, col=BODY, align="left", limit=None):
        w = self.width(s, sz, face)
        x -= {"left": 0, "mid": w / 2, "right": w}[align]
        if (limit and w > limit + 0.1) or x < 4 or x + w > W - 4:
            raise ValueError(f"p{self.page} line {s!r} width {w:.1f} at {x:.1f}, allowed {limit}")
        c = self.c
        f = self.font(s, face)
        c.setFillColor(HexColor(col))
        for run, n, offset in self.runs(s, sz):
            if f != HEAD:
                chars = pdfmetrics.getFont(f).face.charWidths
                unknown = [ch for ch in run if ord(ch) not in chars]
                if unknown:
                    raise ValueError(f"Missing glyphs {unknown} in {f}")
            c.setFont(f, n)
            c.drawString(x, H - y + offset, run)
            x += pdfmetrics.stringWidth(run, f, n)
        return w

    def lines(self, s, w, sz, face):
        if self.cjk:
            tokens = re.findall(r"[A-Za-z0-9.,/^%+=×<>-]+|.", s)
        else:
            tokens = re.findall(r"\S+\s*", s)
        line = ""
        for token in tokens:
            if line and self.width((line + token).rstrip(), sz, face) > w:
                if self.cjk and token[0] in "、，。；：）！？》”":
                    yield line[:-1].rstrip()
                    line = line[-1] + token
                else:
                    yield line.rstrip()
                    line = token.lstrip()
            else:
                line += token
        if line:
            yield line.rstrip()

    def body(self, y, s, stop, sz=11.8, step=17.5, x=L, w=480, col=BODY, face=REG):
        if self.cjk:
            sz += 0.8
            step += 1.2
        start = y
        for line in self.lines(s, w, sz, face):
            self.text(x, y, line, sz, face, col, limit=w + 2)
            y += step
        if y - step > stop + 0.01:
            print(f"p{self.page} at {start} needs {y - step:.1f}, available {stop}")
            self.overruns += 1
        return y - step

    def heading(self, y, key):
        self.text(L, y, self.d[key], 16 if self.cjk else 15, BOLD, INK, limit=480)

    def note(self, y, key, end=682):
        self.rule(y)
        self.body(y + 22, self.d[key], end, 10.4, 15, col=GRAY)

    def tag(self, y, key):
        self.rect(L, y, 480, 32, MIST)
        self.text(W / 2, y + 20.5, self.d[key], 10.5, BOLD, SEA, "mid", 462)

    def mark(self, x, y, col, detail):
        self.line([(x, y + 5), (x + 7, y - 5), (x + 14, y + 5), (x, y + 5)], col, 1.5)
        for u, v in ((0, 5), (7, -5), (14, 5)):
            self.dot(x + u, y + v, 2.4, detail if u == 7 else col)

    def frame(self, p):
        d = self.d
        self.rect(0, 0, W, H, PAPER)
        self.mark(L + 2, 30, SEA, ORANGE)
        self.text(L + 30, 34, d["sections"][p - 1], 9.4, BOLD, SEA)
        self.text(R, 34, d["head"], 9.1, BOLD, GRAY, "right")
        self.rule(49)
        self.text(L, 93, d["titles"][p - 1], 28 if self.cjk else 30, HEAD, INK, limit=480)
        if p < 8:
            self.body(124, d["leads"][p - 1], 181, 12.2, 17.9)
        self.rule(699)
        if p < 8:
            doc = [None, 4, 1, 3, 2, 4, 4][p - 1]
            source = d["sources"][p - 1]
            self.text(L, 724, source, 9.6, BOLD, SEA, limit=300)
            self.area(L, 704, 287, 28, TAG + PAPERS[doc])
            self.text(438, 724, d["nav"], 9.2, BOLD, SEA, "right")
            self.arrow(453, 720, SEA, 3.6)
            self.area(352, 704, 114, 28, 8)
        else:
            self.text(L, 724, d["mapStart"], 9.6, BOLD, SEA)
            self.area(L, 704, 180, 28, 1)
        self.text(R, 724, f"0{p} / 08", 9.5, BOLD, INK, "right")

    def draw(self):
        self.overruns = 0
        for p, draw in enumerate(self.family, 1):
            self.page = p
            self.c.bookmarkPage(f"p{p}")
            self.c.addOutlineEntry(self.d["titles"][p - 1], f"p{p}")
            self.c.setLineCap(1)
            self.c.setLineJoin(1)
            if p > 1:
                self.frame(p)
            draw()
            self.c.showPage()
        self.c.save()
        if self.overruns:
            raise ValueError(f"{self.overruns} blocks need spacing adjustments")

    def cover(self):
        d = self.d
        self.rect(0, 0, W, H, INK)
        self.mark(L + 2, 34, MINT, PEACH)
        self.text(L + 29, 38, d["head"], 9.8, BOLD, MINT)
        self.text(R, 38, d["edition"], 9.6, BOLD, WHITE, "right")
        self.rule(58, col="#456875")
        self.text(L, 126, d["cover"][0], 51 if self.cjk else 53, HEAD, WHITE)
        self.text(L, 179, d["cover"][1], 51 if self.cjk else 53, HEAD, MINT)
        self.text(L, 209, d["sub"], 12 if not self.cjk else 15, REG, WHITE, limit=480)
        # Orange always denotes the observed channel. Its crossings form the trace.
        ring = [(93, 285), (172, 285), (204, 338), (166, 389), (91, 389), (60, 338)]
        nodes = ring + [(58, 422), (218, 403), (242, 373)]
        for a, b in [(0, 5), (5, 4), (4, 3), (3, 2), (2, 1), (4, 6), (3, 7), (2, 8)]:
            self.line([nodes[a], nodes[b]], "#77AAAE", 2.3)
        self.line(nodes[:2], PEACH, 5)
        self.line(
            [(132.5, 278), (132.5, 259), (268, 259), (268, 306), (294, 306)], PEACH, 1.2, True
        )
        self.dot(132.5, 285, 5.2, PEACH)
        for i, (x, y) in enumerate(nodes):
            self.dot(x, y, 9 if i < 6 else 7, WHITE if i < 6 else MINT)
        self.text(132, 343, d["motor"], 10.1, BOLD, MINT, "mid", 122)
        self.text(144, 253, d["detector"], 9.5, BOLD, PEACH, limit=131)
        self.rule(355, 288, 520, "#7FA0A9")
        for t, sign in zip([1, 2, 3, 5, 8], [1, -1, 1, 1, 1], strict=True):
            x = 286 + 27 * t
            v = 355 - 43 * sign
            self.line([(x, 355), (x, v)], PEACH, 2.2)
            self.dot(x, v, 3.7, PEACH)
            self.text(
                x,
                v - (12 if sign > 0 else -20),
                "+1" if sign == 1 else "-1",
                10,
                BOLD,
                WHITE,
                "mid",
            )
        self.text(404, 445, d["events"], 10.5, BOLD, WHITE, "mid")
        self.body(483, d["intro"], 542, 12.8, 18.5, col=WHITE)
        self.text(L, 577, d["choose"], 9.4, BOLD, MINT)
        for i, link in enumerate([3, 4, 7]):
            y = 607 + i * 35
            self.rule(y - 19, col="#416673")
            self.text(
                L, y + 3, d["choices"][i], 12.5 if not self.cjk else 14, BOLD, WHITE, limit=388
            )
            self.text(496, y + 3, d["trip"][i], 9.4, BOLD, MINT, "right")
            self.arrow(518, y - 1, MINT)
            self.area(L, y - 18, 480, 33, link)
        self.text(L, 725, d["small"], 9.6, REG, "#B8D6D9")
        self.text(R, 725, "01 / 08", 9.5, BOLD, WHITE, "right")

    def measurement(self):
        d = self.d
        x = lambda t: 69 + 45.6 * t
        y = lambda v: 357 - 34 * v
        self.text(L, 199, d["yaxis"], 9.5, BOLD, GRAY)
        for j in range(4):
            self.rule(y(j), x(0), x(9), RULE)
            self.text(56, y(j) + 4, str(j), 10, REG, GRAY, "right")
        for j in range(10):
            self.text(x(j), y(0) + 18, str(j), 9.7, REG, GRAY, "mid")
        for a, b, key in [(0, 1, d["skip"]), (1, 5, d["wait"][0]), (5, 8, d["wait"][1])]:
            self.line(
                [(x(a) + 1, 236), (x(a) + 1, 230), (x(b) - 1, 230), (x(b) - 1, 236)], SEA, 1.1
            )
            self.text(x((a + b) / 2), 221, key, 9.3, BOLD, SEA, "mid", 47 * (b - a) - 2)
        path = [(x(0), y(0))]
        highs = [(1, 1), (5, 2), (8, 3)]
        for t, k in highs:
            self.line([(x(t), 237), (x(t), y(k))], SEA, 0.9, True)
        prev = 0
        for t, k in ((1, 1), (2, 0), (3, 1), (5, 2), (8, 3), (9, 3)):
            path.extend([(x(t), y(prev)), (x(t), y(k))])
            prev = k
        self.line(path, INK, 2.2)
        for t, k in highs:
            self.dot(x(t), y(k), 4.8, SEA)
        self.dot(x(3), y(1), 4.8, ORANGE)
        self.text(x(3), y(1) - 12, d["old"], 9.5, BOLD, ORANGE, "mid")
        self.text(R, 375, d["xaxis"], 9.2, REG, GRAY, "right")
        self.heading(415, "recordTitle")
        self.body(440, d["recordText"], 489)
        self.body(508, d["reset"], 562)
        self.rule(578)
        self.heading(608, "statsTitle")
        self.body(633, d["statsText"], 688, 11.35, 16.5)

    def cost(self):
        d = self.d
        self.tag(184, "dataSize")
        x = lambda n: 73 + 26.6 * (n - 42)
        y = lambda t: 396 - 8.3 * (t - 56)
        self.text(L, 241, d["sizePlot"], 10.1, BOLD, GRAY)
        for j in (56, 60, 64, 68, 72):
            self.rule(y(j), x(42), x(58))
            self.text(58, y(j) + 3, str(j), 9.4, REG, GRAY, "right")
        pts = [(x(n), y(t)) for n, t in self.totals.items()]
        for n in range(42, 59, 2):
            self.text(x(n), 413, str(n), 9.7, BOLD if n in [42, 46] else REG, INK, "mid")
        self.text(W / 2, 431, d["sizeAxis"], 9.8, REG, GRAY, "mid")
        for i, (px, py) in enumerate(pts):
            self.dot(px, py, 5.3 if i in (0, 4) else 3.6, ORANGE if i == 0 else SEA)
        self.text(x(42) + 13, y(71) + 4, "71", 12, BOLD, ORANGE)
        self.text(x(46), y(58) - 24, "58", 12, BOLD, SEA, "mid")
        for key, xx in [("ring", 282), ("off", 389), ("total", 514)]:
            self.text(xx, 461, d[key], 9.8, BOLD, GRAY, "right")
        for i, (n, key) in enumerate([(42, "shortest"), (46, "smallest")]):
            total = self.totals[n]
            yy = 487 + i * 29
            self.rule(yy - 18)
            c = SEA if i else INK
            self.text(L, yy + 1, d[key], 11.1, BOLD, c)
            for u, num in [(282, n), (389, total - n), (514, total)]:
                self.text(u, yy + 1, str(num), 12.3, BOLD, c, "right")
        self.heading(559, "sizeHeading")
        self.body(584, d["sizeText"], 636)
        self.note(648, "sizeNote", 690)

    def network(self, x, y, nodes, edges, mark=(0, 1), core=(), slow=False, double=False):
        pos = [(x + a, y + b) for a, b in nodes]
        for i, j in edges:
            if {i, j} == set(mark):
                continue
            self.line([pos[i], pos[j]], GRAY, 1.9)
        if double:
            (a, b), (m, n) = pos[:2]
            for sign in (-1, 1):
                self.c.setStrokeColor(HexColor(ORANGE if sign == 1 else GRAY))
                self.c.setLineWidth(3 if sign == 1 else 2)
                self.c.bezier(a, H - b, a, H - b + sign * 47, m, H - n + sign * 47, m, H - n)
        else:
            self.line([pos[i] for i in mark], ORANGE, 3.8)
        for i, (a, b) in enumerate(pos):
            self.dot(a, b, 8, RED if slow and i == 6 else INK if i in core else SEA)

    def topology(self):
        d = self.d
        for i, (key, name, desc, pts) in enumerate(
            (
                (
                    "six",
                    "topA",
                    "state6",
                    [(-61, 0), (61, 0), (0, 36), (100, 51), (0, 83), (0, 128)],
                ),
                (
                    "seven",
                    "topB",
                    "state7",
                    [(-55, 0), (55, 0), (0, 48), (-92, 51), (92, 51), (0, 89), (0, 128)],
                ),
            )
        ):
            xx = 154 + 250 * i
            self.text(xx, 209, d[name] + "   /   " + d[desc], 11.3, BOLD, INK, "mid", 223)
            edges = [(u, v) for u, v, r, b in self.pair[key] if u < v]
            self.network(xx, 241, pts, edges, core=(0, 1))
        self.line([(280, 191), (280, 384)], RULE, 0.8)
        self.text(280, 406, d["pairCaption"], 10.1, REG, GRAY, "mid", 479)
        self.heading(448, "topHeading")
        self.body(473, d["topText"], 534, 11.6, 17)
        self.heading(568, "topHeading2")
        self.body(593, d["topText2"], 644, 11.5, 16.6)
        self.note(653, "topNote", 692)

    def cap(self):
        d = self.d
        self.tag(184, "capData")
        self.text(154, 245, d["capA"] + "   /   " + d["five"], 10.8, BOLD, INK, "mid", 220)
        self.text(405, 245, d["capB"] + "   /   " + d["seven"], 10.8, BOLD, INK, "mid", 220)
        self.line([(280, 229), (280, 403)], RULE, 0.8)
        self.network(
            154,
            312,
            [(-48, 0), (38, 0), (-81, 67), (18, 67), (88, 53)],
            [(0, 2), (1, 3), (1, 4)],
            core=(0, 1),
            double=True,
        )
        self.network(
            405,
            275,
            [(-50, 0), (50, 0), (0, 58), (-94, 48), (94, 48), (-34, 114), (34, 114)],
            [(0, 1), (1, 2), (0, 3), (1, 4), (2, 5), (2, 6)],
            mark=(0, 2),
            core=(0, 1, 2),
            slow=True,
        )
        self.text(454, 393, d["slow"], 9.3, BOLD, RED, limit=66)
        self.text(280, 425, d["capCaption"], 9.9, REG, GRAY, "mid", 478)
        self.heading(465, "capHeading")
        self.body(490, d["capText"], 542, 11.55, 17)
        self.heading(576, "capHeading2")
        self.body(601, d["capText2"], 644, 11.55, 17)
        self.note(650, "drive", 693)

    def rare(self):
        d = self.d
        self.text(L, 204, d["logAxis"], 10.3, BOLD, INK)
        self.text(L, 223, d["logNote"], 10, REG, GRAY)
        xx = lambda value: 48 + math.log10(float(value)) * 21.8
        for power in range(0, 22, 3):
            x = xx(10**power)
            self.line([(x, 376), (x, 381)], RULE, 0.8, True)
            self.text(x, 395, f"10^{power}" if power else "1", 10.2, REG, GRAY, "mid")
        mean, flux, _ = self.leaf
        for i, (dur, col) in enumerate([(mean, RED), (10**12, SEA), (1 / flux, INK)]):
            y = 271 + i * 50
            self.text(48, y - 13, d["rareLabels"][i], 10.6, BOLD, col)
            self.text(R, y - 13, d["rareScale"][i], 11, BOLD, col, "right")
            self.line([(48, y), (xx(dur), y)], col, 3)
            self.dot(xx(dur), y, 4.5, col)
        self.heading(434, "rareHeading")
        self.body(459, d["rareText"], 519, 11.6, 17)
        self.rect(L, 532, 480, 68, WARM)
        self.text(L + 14, 560, d["rareResult"], 20, HEAD, ORANGE, limit=445)
        self.text(L + 14, 583, d["rareDesc"], 10.5, REG, INK, limit=447)
        self.heading(634, "rareHeading2")
        self.body(657, d["rareText2"], 690, 11, 15.5)

    def time(self):
        d = self.d
        self.tag(184, "timeData")
        self.line([(280, 240), (280, 350)], RULE)
        for i, (x, col) in enumerate([(L, SEA), (300, ORANGE)]):
            self.text(x, 250, d["caseTitles"][i], 11.3, BOLD, col, limit=222)
            self.text(x, 298, ["T^2", "T^4"][i], 40, HEAD, col)
            self.body(323, d["caseText"][i], 359, 10.9, 15.3, x, 219)
        self.body(386, d["timeDef"], 434, 11.3, 16.6)
        self.heading(467, "window")
        self.text(L, 490, d["windowData"], 11, BOLD, GRAY)
        for i, col in enumerate((SEA, INK, INK)):
            y = 520 + i * 27
            self.rule(y - 17)
            self.text(L, y, d["rowNames"][i], 11.3, REG, col, limit=270)
            self.text(R, y, d["rowScores"][i], 11.5, BOLD, col, "right", 208)
        self.body(601, d["timeDesc"], 650, 10.7, 15.0)
        self.body(668, d["timeEnd"], 688, 10.2, 14.7, col=GRAY)

    def index(self):
        d = self.d
        self.body(124, d["mapIntro"], 160, 11.8, 17)
        for idx, (y, group, name) in enumerate(
            [(179, [0, 1, 2], "size"), (391, [3], "topology"), (493, [4], "time")]
        ):
            self.rect(L, y, 480, 33, INK)
            self.text(53, y + 21, d["mapTitles"][idx], 11.5, BOLD, WHITE, limit=282)
            self.text(487, y + 21, d["mapLink"], 9.7, BOLD, MINT, "right", 155)
            self.arrow(505, y + 17, MINT, 3.5)
            self.area(L, y, 480, 33, TAG + "reading/" + name + ".md")
            for j, doc in enumerate(group):
                yy = y + 56 + 54 * j
                if j:
                    self.rule(yy - 19)
                self.text(L, yy, d["papers"][doc], 12, BOLD, SEA, limit=415)
                self.text(R, yy, d["filePages"][doc], 9.6, REG, GRAY, "right")
                self.text(L, yy + 18, d["mapDescs"][doc], 10.4, REG, BODY, limit=477)
                self.area(L, yy - 14, 480, 39, TAG + PAPERS[doc])
        for x, key, url in [(L, "mapBottom", TAG + "fixed/REVIEW.md"), (304, "mapRepo", REPO)]:
            w = self.text(x, 614, d[key], 11.1, BOLD, SEA)
            self.arrow(x + w + 16, 610, SEA, 3)
            self.area(x, 596, w + 24, 28, url)
        self.rule(634)
        self.body(655, d["ending"], 690, 10, 14.5, col=GRAY)

    def build(self):
        self.totals = demo.costs()
        self.pair = demo.compare_records()
        self.leaf = demo.slow_leaf()
        demo.comparison()
        self.draw()


if __name__ == "__main__":
    words = json.loads((HERE / "words.json").read_text(encoding="utf-8"))
    Guide(words, HERE / "output/pdf/guide.pdf").build()
