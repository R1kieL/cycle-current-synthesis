"""Regenerate the README illustration from the two exact graphs.

Requires ReportLab and pdftoppm on PATH (or pass its path as the argument).
The signed pulses illustrate one possible sample, not a pathwise coupling.
"""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from reportlab.pdfgen.canvas import Canvas

from demo import compare_records
from guide import BOLD, INK, SEA, ORANGE, GRAY, WHITE, REG, fonts


def preview(filename):
    fonts()
    pair = compare_records()
    c = Canvas(str(filename), pagesize=(960, 216), invariant=1)
    c.setAuthor("")
    c.setTitle("Two networks with the same stationary observation law")
    c.setLineCap(1)
    c.setFillColor("#F2F6F4")
    c.rect(0, 0, 960, 216, stroke=0, fill=1)

    def label(x, y, s, col=INK, sz=17, face=BOLD):
        c.setFillColor(col)
        c.setFont(face, sz)
        c.drawCentredString(x, y, s)

    def line(x, y, b, v, col, width):
        c.setStrokeColor(col)
        c.setLineWidth(width)
        c.line(x, y, b, v)

    def dot(x, y, col, r):
        c.setFillColor(col)
        c.circle(x, y, r, stroke=0, fill=1)

    for name, x, pts, title in [
        (
            "six",
            142,
            [(-68, 0), (68, 0), (0, -39), (107, -56), (0, -87), (0, -133)],
            "6 states, two cycles",
        ),
        (
            "seven",
            818,
            [(-59, 0), (59, 0), (0, -52), (-103, -54), (103, -54), (0, -93), (0, -133)],
            "7 states, one cycle",
        ),
    ]:
        coords = [(x + i, 164 + j) for i, j in pts]
        label(x, 187, title)
        for i, j, _, sign in pair[name]:
            if i < j:
                line(*coords[i], *coords[j], ORANGE if sign else GRAY, 5 if sign else 2.5)
        for i, pt in enumerate(coords):
            dot(*pt, INK if i < 2 else SEA, 10)
            dot(*pt, WHITE, 2.6)
    label(480, 170, "One observed channel", ORANGE, 20)
    line(320, 107, 640, 107, GRAY, 1.5)
    for t, h in ((1, 1), (2, -1), (3, 1), (5, 1), (8, 1)):
        x = 310 + t * 39
        line(x, 107, x, 107 + 26 * h, ORANGE, 2.7)
        dot(x, 107 + 26 * h, ORANGE, 4)
        label(x, 143 if h > 0 else 58, "+1" if h > 0 else "-1", ORANGE, 14)
    label(480, 25, "Same law for crossing times and directions", INK, 16, REG)
    c.showPage()
    c.save()


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        temp = Path(folder) / "example.pdf"
        preview(temp)
        executable = sys.argv[1] if len(sys.argv) > 1 else "pdftoppm"
        subprocess.run(
            [
                executable,
                "-singlefile",
                "-png",
                "-r",
                "144",
                temp,
                Path(__file__).resolve().parent / "networks",
            ],
            check=True,
        )
