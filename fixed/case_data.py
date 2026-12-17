"""Portable data for the two networks. All numbers are exact.

The size table summarizes proved results for these observations only.
It is not used as an input to a decision or a certificate.
"""

from pathlib import Path
from fractions import Fraction as R
import json

import sympy as sp
import records
from generator import count
from cycle import ratios
from invisible import list_at
from readout import sample, sizes, z
from realize import check

FILE = Path(__file__).resolve().parent / "data" / "marked-pair.json"
FACTS = (
    ("One cycle, fixed", "either", (3, 3, 4, 6, 7, 7, 7, 7, 7, 7, 7)),
    ("One cycle, free", "allowed", (2, 3, 3, 4, 4, 5, 6, 6, 7, 7, 7)),
    ("One drive, fixed", "either", (3, 3, 4, 5, 6, 6, 6, 6, 6, 6, 6)),
    ("One drive, free", "absent", (3, 3, 3, 4, 4, 5, 6, 6, 6, 6, 6)),
    ("One drive, free", "allowed", (2, 3, 3, 4, 4, 5, 5, 6, 6, 6, 6)),
    ("Any drives", "absent", (3, 3, 3, 4, 4, 5, 5, 5, 6, 6, 6)),
    ("Any drives", "allowed", (2, 3, 3, 3, 4, 4, 5, 5, 5, 5, 6)),
)


def rational_function(f):
    top, bottom = (sp.Poly(a, z, domain=sp.QQ) for a in sp.cancel(f).as_numer_denom())

    def vector(p):
        return [str(a / bottom.nth(0)) for a in reversed(p.all_coeffs())]

    return {"numerator": vector(top), "denominator": vector(bottom)}


def dataset():
    a, b = records.six(), records.seven()
    cumulants = count(6, a, 13)
    check(count(7, b, 13) == cumulants and ratios(cumulants) == list_at(1, 13), "exact cumulants")
    K = sample(6, a)
    check(K == sample(7, b), "exact transition record")

    def edges(v):
        return [[i, j, str(rate), mark] for i, j, rate, mark in sorted(v)]

    table = []
    for name, channels, values in FACTS:
        L = 2 + values.index(values[-1])
        table.append(
            {"model": name, "parallel": channels, "totals": list(values), "first_full": L}
        )
    return {
        "description": "One marked bidirectional channel. Exact rational data in units with C1 = 1.",
        "forward": [0, 1],
        "rate_product_ratio": "49",
        "edge_columns": ["from", "to", "rate", "signed_increment"],
        "six": edges(a),
        "seven": edges(b),
        "cumulants_1_to_13": list(map(str, cumulants)),
        "ratios_2_to_13": list(map(str, ratios(cumulants))),
        "convention": "Divide even orders >= 4 by C2. Divide all other orders by C1.",
        "waiting_convention": "Rows index previous arrival. Columns index next departure. Include sign probabilities. Coefficients in ascending powers of z.",
        "waiting": [[rational_function(K[i, j]) for j in range(2)] for i in range(2)],
        "size_convention": "Exact minima for L = 2 through 12. Each row stays constant afterwards. Fixed means A = log(49). One drive means detailed balance after removal of the observed channel. Parallel refers to an additional unobserved direct channel.",
        "sizes": table,
        "additional_case": "One cycle, free, with no parallel channel has the allowed row with just the L = 2 total increased to 3.",
    }


def export():
    FILE.parent.mkdir(exist_ok=True)
    FILE.write_text(json.dumps(dataset(), indent=2) + "\n", encoding="utf-8", newline="\n")


def audit():
    source = FILE.read_text(encoding="utf-8")
    check(source == json.dumps(dataset(), indent=2) + "\n", "case data")
    d = json.loads(source)

    def poly(v):
        return sum(sp.Rational(x) * z**i for i, x in enumerate(v))

    def f(pair):
        return poly(pair["numerator"]) / poly(pair["denominator"])

    K = sp.Matrix([[f(pair) for pair in row] for row in d["waiting"]]).applyfunc(sp.cancel)
    t = sizes(K)
    check((t.general, t.ring) == (6, 7), "recover both minima from the packaged record")
    for n, key in ((6, "six"), (7, "seven")):
        arcs = [(i, j, R(v), k) for i, j, v, k in d[key]]
        check(sample(n, arcs) == K, "packaged generator")
    tex = (FILE.parent.parent / "paper/invisible.tex").read_text(encoding="utf-8")
    rows = tex.split(r"\label{low}", 1)[1].split(r"\end{tabular}", 1)[0]
    rows = [
        line
        for line in rows.splitlines()
        if line.startswith(("One cycle,", "One drive,", "Any drives &"))
    ]
    for entry, line in zip(d["sizes"], rows, strict=True):
        fields = [s.strip() for s in line.split(r"\\", 1)[0].split("&")]
        check(fields[:2] == [entry["model"], entry["parallel"]], "model label")
        for L, (item, cost) in enumerate(zip(fields[2:], entry["totals"], strict=True), 2):
            check(
                item == (r"\textbf{" + str(cost) + "}" if L == entry["first_full"] else str(cost)),
                "minimum table and first attainment",
            )
    print("Portable rational data and manuscript table agree")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the local JSON data file")
    if parser.parse_args().write:
        export()
    audit()
