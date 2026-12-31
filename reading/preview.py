"""Rebuild the one-channel illustration for the repository and topology guide.

Use python -B reading/preview.py with pdftoppm on PATH or pass its path.
The pulses form one illustrative record. Individual sample paths may differ.
"""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from demo import compare_records
from press import (
    Page,
    PAPER,
    BRASS,
    RED,
    BLUE,
    LINE,
    INK,
    ROMAN,
    ITALIC,
    MEDIUM,
    EVENTS,
    topology,
)


def preview(filename):
    pair = compare_records()
    p = Page(filename, 960, 278)
    p.c.setTitle("Two networks with the same stationary observation law")
    p.box(0, 0, p.w, p.h, PAPER)
    for h in (17, 261):
        for start, end in ((24, 467), (493, 936)):
            p.rule(h, start, end, LINE, 0.9)
        p.diamond(480, h, 3.6, BRASS)
    for name, x, size, cycles in (
        ("six", 157, "Six states", "Two independent cycles"),
        ("seven", 803, "Seven states", "One cycle"),
    ):
        topology(p, pair, x, 95, name, 0.99)
        p.text(x, 221, size, 27, ROMAN, INK, "mid")
        p.text(x, 244, cycles, 17.5, MEDIUM, BLUE, "mid")

    p.small(480, 57, "ONE OBSERVED CHANNEL", RED, "mid", sz=16.4, gap=1.52)
    p.trace(326, 124, 308, 28, RED, 2.45)
    for t, sign in EVENTS:
        p.text(
            326 + 308 * t / 9,
            82 if sign > 0 else 178,
            "+1" if sign > 0 else "−1",
            17,
            MEDIUM,
            RED,
            "mid",
        )
    p.text(480, 216, "The same law for crossing", 26, ITALIC, INK, "mid")
    p.text(480, 242, "times and directions", 26, ITALIC, INK, "mid")
    p.c.showPage()
    p.c.save()


def main():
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


if __name__ == "__main__":
    main()
