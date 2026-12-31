"""What can one current reveal? An eight-page illustrated introduction.

Run python -B reading/guide.py from the project root. The English edition
uses the five included static fonts. The short experiments supply the
counts, the observed-channel statistics and the rare-visit example.
"""

from fractions import Fraction
from pathlib import Path
from math import pi, log10
import json

import demo
from frontispiece import intaglio
from press import (
    Page,
    W,
    H,
    L,
    R,
    SPAN,
    MID,
    BODY,
    ROMAN,
    ITALIC,
    MEDIUM,
    SANS,
    INK,
    TEXT,
    NOTE,
    BRASS,
    RED,
    BLUE,
    PAPER,
    LINE,
    PALE,
    PEARL,
    GILT,
    WINE,
    EVENTS,
    diagram,
    polar,
    topology,
)

HERE = Path(__file__).resolve().parent
REPO = "https://github.com/R1kieL/cycle-current-synthesis"
# The source edition stays pinned to preserve references to the five papers.
VERSION = "v0.3.2"
TAG = f"{REPO}/blob/{VERSION}/"
PAPERS = [
    "output/pdf/synthesis.pdf",
    "minimum/output/pdf/minimum.pdf",
    "fixed/output/pdf/fixed.pdf",
    "fixed/output/pdf/invisible.pdf",
    "fixed/output/pdf/sampling.pdf",
]
CHAPTERS = ("cover", "counting", "cost", "twins", "cap", "excursions", "duration", "directory")
SOURCES = {2: 4, 3: 1, 4: 3, 5: 2, 6: 4, 7: 4}


def example_motor(p):
    pts = [(85, 267), (165, 267), (174, 322), (125, 354), (76, 322), (49, 358), (201, 358)]
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (4, 5), (2, 6)]
    diagram(p, pts, edges, unit=1.12)


def capped_pair(p):
    import sampling_replay as replay

    diagram(
        p,
        [(109, 326), (194, 326), (66, 361), (225, 290), (231, 363)],
        [(0, 2), (1, 3), (1, 4)],
        double=True,
    )
    graph = replay.read_rows("shorter-return.csv")["graph"]
    (mark,) = [(a, b) for a, b, sign in graph if sign == 1]
    edges = [(a, b) for a, b, _ in graph if a < b]
    pts = [(353, 282), (453, 282), (403, 328), (313, 326), (493, 326), (369, 373), (437, 373)]
    diagram(p, pts, edges, mark, slow=6)


class Guide(Page):
    def __init__(self, words, out, faces=None):
        super().__init__(out, faces=faces)
        self.d = words
        self.c.setTitle(words["title"])
        self.c.setSubject(words["sub"])
        self.c.setViewerPreference("DisplayDocTitle", "true")

    def body(self, y, key, end, x=L, w=SPAN, sz=13.8, lead=19.6, col=TEXT):
        return self.paragraph(
            x,
            y,
            self.d[key],
            w,
            end,
            sz=sz - (0.5 if self.zh else 0),
            lead=lead + (2 if self.zh else 0),
            col=col,
        )

    def head(self, y, key):
        self.text(L, y, self.d[key], 17.5 if self.zh else 21, ROMAN, INK, limit=SPAN)

    def reference(self, x, y, label, target, width, align="left"):
        start = x - width if align == "right" else x
        self.text(
            x if align == "left" else x - 13,
            y,
            label,
            10.8 if self.zh else 11.5,
            MEDIUM,
            NOTE,
            align,
            limit=width - 16,
        )
        end = (
            x
            if align == "right"
            else x + self.width(label, 10.8 if self.zh else 11.5, MEDIUM) + 13
        )
        self.arrow(end, y - 3.6, RED, 5.0, not isinstance(target, int))
        self.link(start, y - 17, width, 25, target, label)

    def frame(self, p):
        d = self.d
        self.box(0, 0, W, H, PAPER)
        self.small(L, 36, d["head"], NOTE, sz=10, gap=1.72)
        if p >= 3:
            self.trace(MID - 43, 32.7, 29, 5.1, BRASS, 0.8)
            self.text(MID - 6, 36, d["guideKey"], 9.75, MEDIUM, BRASS, gap=0.27)
            self.link(MID - 53, 18, 110, 28, 2, d["guideKey"])
        else:
            self.trace(MID - 14.5, 32.7, 29, 5.1, BRASS, 0.8)
        self.small(R, 36, d["sections"][p - 1], RED, "right", 212, sz=10, gap=1.35)
        self.rule(53)
        self.text(
            L,
            109,
            d["titles"][p - 1],
            30 if self.zh else 37,
            ROMAN,
            INK,
            gap=0.9 if self.zh else 0,
            limit=SPAN,
        )
        if p < 8:
            self.body(145, "intro" + str(p), 193, sz=14.7, lead=20.7)
        self.rule(722)
        if p < 8:
            self.reference(L, 748, d["sources"][p - 1], TAG + PAPERS[SOURCES[p]], 278)
            self.reference(452, 748, d["nav"], 8, 114, "right")
        else:
            self.reference(L, 748, d["mapStart"], 1, 174)
            self.reference(452, 748, d["mapRepo"], REPO, 145, "right")
        self.text(R, 749, f"0{p}", 15, ROMAN, INK, "right", gap=0.45)
        self.link(R - 36, 729, 41, 32, 1, d["mapStart"])

    def cover(self):
        d = self.d
        self.box(0, 0, W, H, WINE)
        # Title, readout and three direct entries. The ornament also opens page two.
        self.small(MID, 57, d["head"], GILT, "mid", 190, sz=11.3, gap=3.65 if self.zh else 3.2)
        for direction in (-1, 1):
            a = 70 if self.zh else 117
            x = MID + direction * a
            self.rule(53, x, MID + direction * 220, "#BA8056", 0.52)
            self.diamond(x, 53, 1.85, GILT)
        self.text(
            MID,
            138,
            d["cover"][0],
            46 if self.zh else 59,
            ROMAN,
            PEARL,
            "mid",
            gap=6.4 if self.zh else 0,
            limit=456,
        )
        self.text(
            MID + (11 if self.zh else 0),
            198,
            d["cover"][1],
            44 if self.zh else 65,
            ITALIC,
            PEARL,
            "mid",
            gap=2.9 if self.zh else 0.1,
            limit=456,
        )
        intaglio(self, MID, 419, 184)
        self.text(
            MID,
            647,
            d["sub"],
            15 if self.zh else 19,
            ROMAN,
            GILT,
            "mid",
            gap=1.7 if self.zh else 0,
            limit=455,
        )
        self.link(66, 87, W - 132, 571, 2, d["titles"][1])
        self.rule(675, L, R, "#B7835D", 0.6)
        for x in (197, 348):
            self.diamond(x, 715, 2, GILT)
        for x, key, num in zip((118, 273, 430), d["links"], (3, 4, 7), strict=True):
            self.text(
                x,
                710,
                key,
                14.6 if self.zh else 19,
                ROMAN,
                PEARL,
                "mid",
                gap=1.5 if self.zh else 0.1,
                limit=146,
            )
            self.text(x, 735, "0" + str(num), 11, MEDIUM, GILT, "mid", 1.45)
            self.link(x - 70, 686, 140, 61, num, key)

    def counting(self):
        d = self.d
        # The pulse train and the integrating counter use one time coordinate.
        example_motor(self)
        self.text(125, 243, d["channel"], 12, MEDIUM, RED, "mid")
        self.text(125, 405, d["illustration"], 12.2, SANS, NOTE, "mid")
        self.trace(65, 382, 120, 8, RED, 1.2)

        x0, dx = 254, 27.5

        def row(v):
            return 360 - 32 * v

        def col(t):
            return x0 + dx * t

        self.text(x0 - 18, 221, d["count"], 12, MEDIUM, NOTE)
        for i, (a, b, key) in enumerate(((1, 5, "first"), (5, 8, "second"))):
            h = 242
            self.text((col(a) + col(b)) / 2, h - 8, d[key], 12.5, MEDIUM, RED, "mid")
            self.rule(h, col(a), col(b), RED, 0.8)
            for t in (a, b) if i == 0 else (b,):
                self.diamond(col(t), h, 2, RED)
                self.pathline(
                    [(col(t), h + 5), (col(t), row(i + (1 if t == a else 2)))],
                    BRASS,
                    0.58,
                    [1.8, 2.7],
                )
        for n in range(4):
            self.rule(row(n), x0, col(9), LINE if n == 0 else PALE, 0.75)
            self.text(x0 - 12, row(n) + 3.6, str(n), 11.6, SANS, NOTE, "right")
        for n in range(10):
            self.segment(col(n), 360, col(n), 364, LINE, 0.67)
            self.text(col(n), 379, str(n), 11.6, SANS, NOTE, "mid")
        self.text(col(9), 405, d["axis"], 12, MEDIUM, NOTE, "right")
        points = [(x0, row(0))]
        dots = []
        n = peak = 0
        for t, step in EVENTS:
            points.append((col(t), row(n)))
            n += step
            dots.append((col(t), row(n), n > peak))
            peak = max(peak, n)
            points.append((col(t), row(n)))
        points.append((col(9), row(n)))
        self.pathline(points, BLUE, 1.85)
        for x, y, fresh in dots:
            if fresh:
                self.dot(x, y, 5.4, PAPER, RED, 0.9)
                self.dot(x, y, 3.45, RED)
            else:
                self.dot(x, y, 3.25, PAPER, BLUE, 1.35)
        self.text(col(3) + 2, 315, d["old"], 11.4, SANS, NOTE, "mid")
        self.rule(423)
        self.head(454, "clickTitle")
        self.body(478, "clickBody", 524)
        self.body(543, "reset", 587)
        self.head(617, "statsTitle")
        self.body(641, "stats", 681, sz=13.35, lead=18)
        for x, s in ((125, "F = C₂"), (267, "S = C₃"), (422, "K = C₄ / C₂")):
            self.text(x, 705, s, 17.5, BODY, RED, "mid")

    def count_ring(self, x, y, n, total):
        """Count-preserving schematic. One leaf per selected site."""
        branches = total - n
        sites = {i * n // branches for i in range(branches)}
        for j in range(n):
            phi = pi / 2 + 2 * pi * j / n
            a = polar(x, y, 66, phi)
            b = polar(x, y, 86, phi)
            if j in sites:
                self.segment(*a, *b, BRASS, 0.93)
                self.dot(*b, 3.2, PAPER, BRASS, 1.15)
                self.dot(*b, 1.5, BRASS)
        self.dot(x, y, 66, edge=BLUE, pen=1.1)
        for j in range(n):
            self.dot(*polar(x, y, 66, pi / 2 + 2 * pi * j / n), 2.55, BLUE)
        self.text(x, y + 8, str(total), 51, ROMAN, RED, "mid")
        self.small(x, y + 29, self.d["stateUnit"], NOTE, "mid", sz=10, gap=1.7)

    def cost(self):
        d = self.d
        counts = demo.costs()
        self.rule(208)
        self.text(L, 230, d["freedom"], 12.4, MEDIUM, NOTE)
        for x, t in ((211, "F = 1/4"), (331, "S = 1/100"), (456, "K = −3/20")):
            self.text(x, 231, t, 16.4, BODY, RED, "mid")
        self.rule(243)
        for i, (x, n, tag) in enumerate(((153, 42, "sizeA"), (403, 46, "sizeB"))):
            self.count_ring(x, 350, n, counts[n])
            self.text(x, 469, d[tag], 16 if self.zh else 19, ROMAN, INK, "mid")
            self.text(x, 488, d["sizeCounts"][i], 12.5, MEDIUM, BLUE, "mid")
        self.text(MID, 511, d["composition"], 11.5, SANS, NOTE, "mid")
        self.rule(528)
        self.head(560, "sizeHeading")
        self.body(584, "sizeText", 696, w=198, sz=13.5, lead=18.4)
        self.text(276, 557, d["graphY"], 11.6, MEDIUM, NOTE)

        def row(val):
            return 662 - (val - 56) * 5.8

        def col(k):
            return 299 + (k - 42) * 12.6

        for v in (58, 62, 66, 70):
            self.text(288, row(v) + 3.3, str(v), 11.3, SANS, NOTE, "right")
            self.rule(row(v), col(42), col(58), LINE if v == 58 else PALE, 0.68)
        for n in range(42, 59, 4):
            self.text(col(n), 678, str(n), 11.3, MEDIUM, RED if n == 46 else NOTE, "mid")
        self.text(399, 699, d["graphX"], 11.6, MEDIUM, NOTE, "mid")
        self.pathline([(col(k), row(v)) for k, v in counts.items()], BLUE, 1.18)
        for n, t in counts.items():
            if n == 46:
                self.dot(col(n), row(t), 5.5, PAPER, RED, 1)
                self.dot(col(n), row(t), 3.65, RED)
            else:
                self.dot(col(n), row(t), 2.65, BLUE)

    def paired_labels(self, items, y):
        for x, title, subtitle in items:
            self.text(x, y, self.d[title], 16 if self.zh else 20, ROMAN, INK, "mid", limit=224)
            self.text(x, y + 19, self.d[subtitle], 11.9, MEDIUM, BLUE, "mid", gap=0.5, limit=198)

    def twins(self):
        d = self.d
        pair = demo.compare_records()
        topology(self, pair, 153, 262, "six", 0.96)
        topology(self, pair, 403, 262, "seven", 0.96)
        self.paired_labels(((153, "topologyA", "six"), (403, "topologyB", "seven")), 382)
        self.text(MID, 425, d["common"], 11.8, SANS, NOTE, "mid", limit=SPAN)
        self.rule(442)
        self.text(MID, 474, d["sameSign"], 17.5 if self.zh else 21, ROMAN, INK, "mid", limit=SPAN)
        # After a positive click we are at state 1. Column 0 is the next positive click.
        # After a negative click we are at state 0. Column 1 is the next negative click.
        probabilities = demo.kernels(pair["six"], 0)
        same = (probabilities[1][0], probabilities[0][1])
        demo.require(same == (Fraction(1029, 1390), Fraction(21, 1390)), "sign probabilities")
        for i, (x, q) in enumerate(zip((153, 403), same, strict=True)):
            self.text(x, 499, d["again"][i], 12.6, MEDIUM, NOTE, "mid", limit=214)
            self.text(x - 54, 521, str(q.numerator), 18, BODY, RED, "mid")
            self.rule(526, x - 78, x - 30, RED, 0.75)
            self.text(x - 54, 543, str(q.denominator), 18, BODY, RED, "mid")
            self.text(x - 9, 532, "≈", 17, BODY, BRASS, "mid")
            self.text(x + 48, 536, f"{float(q):.2%}", 31, ROMAN, RED, "mid")
        self.segment(MID, 490, MID, 544, LINE, 0.55)
        self.body(577, "law", 621)
        self.body(650, "costLaw", 697)

    def cap(self):
        d = self.d
        self.rule(208)
        for x, t in (
            (126, "Q = 1/9 − 10^-8"),
            (256, "F = 3"),
            (361, "S = 49/4"),
            (468, "K = 100"),
        ):
            self.text(x, 231, t, 16.2, BODY, RED, "mid")
        self.rule(243)
        capped_pair(self)
        self.text(459, 377, d["slow"], 10.2, MEDIUM, BRASS, limit=55)
        self.paired_labels(((153, "capA", "five"), (403, "capB", "seven")), 412)
        self.text(MID, 455, d["ringCaption"], 11.85, SANS, NOTE, "mid", limit=SPAN)
        self.rule(472)
        self.body(499, "capText", 543)
        self.head(578, "capHeading")
        self.body(604, "capNext", 648)
        self.rule(664)
        self.body(682, "drive", 703, sz=12.1, lead=16.6, col=NOTE)

    def excursions(self):
        d = self.d
        mean, flux, bound = demo.slow_leaf()
        demo.require(round(mean) == 210434 and bound < Fraction(1, 200_000_000), "rounded caption")
        self.small(L, 228, d["logLabel"], BRASS, sz=10.5, gap=1.5)
        self.text(R, 228, d["logNote"], 12, SANS, NOTE, "right", limit=340)
        self.rule(241)
        left, right, y = 57, 498, 348

        def position(t):
            return left + (right - left) * log10(t) / 21

        self.rule(y, left, right, BLUE, 1.2)
        for exponent in range(22):
            x = position(10**exponent)
            major = exponent % 3 == 0
            self.segment(
                x, y, x, y + (8 if major else 3.8), BLUE if major else NOTE, 0.9 if major else 0.64
            )
            if major:
                label = f"10^{exponent}" if exponent else "1"
                self.text(x, 374, label, 13.5, BODY, NOTE, "mid")
        for i, (t, anchor, col) in enumerate(
            zip((mean, 10**12, 1 / flux), (119, 277, 431), (BRASS, RED, BLUE), strict=True)
        ):
            self.text(
                anchor,
                271,
                d["times"][i],
                11.2 if self.zh else 12.1,
                MEDIUM,
                col,
                "mid",
                limit=162,
            )
            self.text(anchor, 302, d["magnitudes"][i], 25.8, ROMAN, col, "mid", limit=152)
            x = position(t)
            self.pathline([(anchor, 312), (anchor, 317), (x, 334), (x, y)], col, 0.84)
            self.dot(x, y, 5.5, PAPER, col, 1.12)
            if i == 0:
                self.diamond(x, y, 3.6, col)
            else:
                self.dot(x, y, 3.2, col)
        self.rule(400)
        a, b = d["odds"]
        self.text(
            MID, 432, a, 14 if self.zh else 17.5, ROMAN, RED, "mid", gap=1 if self.zh else 0.1
        )
        self.text(
            MID, 478, b, 36 if self.zh else 45, ITALIC, RED, "mid", gap=3.5 if self.zh else 0
        )
        self.text(MID, 508, d["oddsTail"], 12 if self.zh else 12.5, SANS, NOTE, "mid", limit=SPAN)
        self.rule(531)
        self.head(562, "entryHead")
        self.body(589, "entryText", 633)
        self.body(657, "weight", 701)

    def duration(self):
        d = self.d
        demo.comparison()
        for i, (x, power) in enumerate(((155, 2), (401, 4))):
            self.text(x - 10, 254, "T", 54, ITALIC, RED, "mid")
            self.text(x + 17, 231, str(power), 30, ROMAN, RED, "mid")
            self.text(
                x, 281, d["cases"][i], 15.6 if self.zh else 18.4, ROMAN, INK, "mid", limit=224
            )
            lines = list(self.wrap(d["caseText"][i], 211, 12.1, SANS))
            demo.require(len(lines) <= 2, "two-line caption")
            for j, line in enumerate(lines):
                self.text(x, 302 + 16 * j, line, 12.1, SANS, NOTE, "mid")
        self.segment(MID, 216, MID, 319, LINE, 0.55)
        self.body(347, "asym", 368, sz=13.55, lead=18.8)
        self.rule(388)
        self.head(420, "window")
        self.text(L, 445, "T = 10^17", 15.1, BODY, RED)
        self.diamond(138, 439, 1.85, BRASS)
        self.text(164, 445, d["duration"] + " = 10^43", 15.1, BODY, RED)
        self.rule(459)
        for i, row in enumerate([d["rowHeads"], *d["rows"]]):
            y = 479 + 27 * i
            for j, (x, label) in enumerate(zip((L, 212, R), row, strict=True)):
                if i == 0:
                    face, sz, color = MEDIUM, 11.65, NOTE
                else:
                    face, sz, color = BODY, 13.6, INK
                    if j == 2:
                        color = BLUE if i == 1 else RED
                self.text(
                    x,
                    y,
                    label,
                    sz,
                    face,
                    color,
                    "right" if j == 2 else "left",
                    limit=(158, 115, 163)[j],
                )
            self.rule(y + 8, col=LINE if i in (0, 3) else PALE)
        self.body(592, "risk", 633, sz=13.15, lead=18.1)
        self.body(656, "threshold", 699, sz=13.15, lead=18.1)

    def directory(self):
        d = self.d
        self.body(142, "mapIntro", 166, sz=14.6, lead=20.6)
        y = 210
        for k, (name, rows) in enumerate(
            (("size", (0, 1, 2)), ("topology", (3,)), ("time", (4,)))
        ):
            self.rule(y - 22)
            self.text(
                L,
                y,
                d["mapLabels"][k],
                13.2 if self.zh else 14,
                MEDIUM,
                RED,
                gap=0.8 if self.zh else 0.5,
                limit=305,
            )
            self.reference(R, y, d["mapLink"], TAG + f"reading/{name}.md", 147, "right")
            for j in rows:
                y += 33
                self.text(L, y, f"0{j + 1}", 14.8, ROMAN, BRASS, gap=0.3)
                self.text(
                    L + 31, y, d["papers"][j], 14.9 if self.zh else 17.9, ROMAN, INK, limit=374
                )
                self.text(R - 15, y, d["pages"][j], 11.6, SANS, NOTE, "right")
                self.arrow(R, y - 4)
                self.text(
                    L + 31, y + 17, d["desc"][j], 11.6 if self.zh else 12.2, SANS, NOTE, limit=425
                )
                self.link(L, y - 16, SPAN, 40, TAG + PAPERS[j], d["papers"][j])
                y += 27
            y += 37
        self.rule(610)
        self.reference(L, 633, d["audit"], TAG + "fixed/REVIEW.md", 283)
        self.body(658, "ending", 679, sz=12.2, lead=16.9, col=NOTE)
        self.text(L, 699, d["terms"], 10.9 if self.zh else 11.6, SANS, NOTE, limit=SPAN)

    def build(self):
        for p, name in enumerate(CHAPTERS, 1):
            self.index = p
            self.c.bookmarkPage(f"leaf{p}")
            self.c.addOutlineEntry(self.d["titles"][p - 1], f"leaf{p}")
            self.set_caps()
            if p != 1:
                self.frame(p)
            getattr(self, name)()
            self.c.showPage()
        self.c.save()


if __name__ == "__main__":
    Guide(
        json.loads((HERE / "words.json").read_text(encoding="utf-8")),
        HERE / "output/pdf/guide.pdf",
    ).build()
