"""Build the offline and GitHub Pages editions of the illustrated guide.

From the project root, run python -B reading/reader.py. The two editions
use identical bytes. All data, text, fonts, notices and drawings are inline.
"""

from base64 import b64encode
from fractions import Fraction
from hashlib import sha256
from html import escape
import json
from pathlib import Path

import demo
from guide import EVENTS, PAPERS, REPO, SOURCES, TAG, VERSION
from svgplates import artwork

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
WEB = HERE / "web"
TYPE = HERE / "type"


def read(path):
    return path.read_text(encoding="utf-8")


def serial(data):
    """Keep JSON inside a script element, even when the text mentions HTML."""
    return json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")


def embed_fonts():
    for name, stem in (
        ("ReadingSerif", "SourceSerif4-Regular"),
        ("Display", "SourceSerif4Display-Regular"),
        ("DisplayIt", "SourceSerif4Display-It"),
        ("Label", "SourceSans3-Regular"),
        ("Semi", "SourceSans3-Semibold"),
    ):
        data = b64encode((TYPE / (stem + ".ttf")).read_bytes()).decode("ascii")
        yield (
            "@font-face{font-family:"
            + name
            + ";src:url(data:font/ttf;base64,"
            + data
            + ') format("truetype");font-display:swap}'
        )


def experiments():
    pair = demo.compare_records()
    # English controls show forward first. A forward click arrives at terminal 1.
    probs = demo.kernels(pair["six"], 0)
    values = [[[v.numerator, v.denominator] for v in row] for row in reversed(probs)]
    demo.require(
        values == [[[1029, 1390], [361, 1390]], [[1369, 1390], [21, 1390]]],
        "conditional probabilities",
    )
    mean, flux, bound = demo.slow_leaf()
    demo.require(round(mean) == 210434 and bound < Fraction(1, 200_000_000), "rare event")
    demo.comparison()
    return {
        "links": {
            "repo": REPO,
            "tag": TAG,
            "papers": PAPERS,
            "sources": SOURCES,
            "download": f"{REPO}/releases/download/{VERSION}/",
        },
        "costs": demo.costs(),
        "events": EVENTS,
        "prob": values,
        "scale": [float(mean), 10**12, float(1 / flux)],
    }


def build():
    words = json.loads(read(HERE / "words.json"))
    script = (
        "'use strict'\nconst d="
        + serial(words)
        + "\nconst data="
        + serial(experiments())
        + "\n"
        + read(WEB / "reader.js")
    )
    notices = "\n\n".join(read(TYPE / f"source-{font}-LICENSE.md") for font in ("sans", "serif"))
    text = read(WEB / "template.html")
    fields = {
        **artwork(),
        "fonts": "\n".join(embed_fonts()),
        "css": read(WEB / "reader.css"),
        "script": script,
        "script_hash": b64encode(sha256(script.encode()).digest()).decode("ascii"),
        "licenses": escape(notices + "\n\n" + read(ROOT / "LICENSE")),
        "pdf": TAG + "reading/output/pdf/guide.pdf",
        "repo": REPO,
    }
    for key, value in fields.items():
        token = "@@" + key.upper() + "@@"
        demo.require(token in text, f"missing template field {key}")
        text = text.replace(token, value)
    demo.require("@@" not in text and text.count("</script>") == 1, "template")
    target = ROOT / "docs/index.html"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text, encoding="utf-8", newline="\n")
    print("Built", target.relative_to(ROOT), target.stat().st_size, "bytes")


if __name__ == "__main__":
    build()
