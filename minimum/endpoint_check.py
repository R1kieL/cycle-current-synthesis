"""Exact algebra and interval constants for the single-level exclusion."""

from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
import sympy as sp

from realize import check


def algebra():
    f, u, a, k = sp.symbols("f u alpha K")
    c = 1 + a * u
    s = 1 + u
    A = (c - f) / 2
    B = (1 - f * f - 6 * f * A) / 6
    D = (c - f * k - 14 * f * f * A - 36 * f * B) / 24
    phase = [
        1,
        s,
        s**2 - 2 * A * s,
        s**3 - 3 * A * s**2 + 3 * B * s,
        s**4 - 4 * A * s**3 + (2 * A * A + 4 * B) * s**2 - 4 * D * s,
    ]
    r = sp.Symbol("r")
    q = [1, 1, f, f * f, f**3 + f * (k - f * f) / 6]
    base = [
        0,
        -1,
        1 - f - a + (1 - a) * u,
        -(
            (1 - f) * (1 - 2 * f - 3 * a) / 2
            + (3 * (1 - f) / 2 - a * (3 - 3 * f / 2)) * u
            + (1 - 3 * a / 2) * u**2
        ),
        (1 - f) * ((1 - 2 * f) * (1 - 3 * f) - a * (7 - 11 * f)) / 6
        + f * (k - f * f) / 6
        + ((7 - 18 * f + 11 * f * f) / 6 - a * (25 - 36 * f + 11 * f * f) / 6 + a * a / 2) * u
        + (2 - 2 * f - 5 * a + 3 * a * f + a * a) * u**2
        + (1 - 2 * a + a * a / 2) * u**3,
    ]
    for j in (1, 2, 3, 4):
        observed = sum(
            sp.binomial(j, i) * (-1) ** i * (f * (1 - r)) ** (j - i) * (phase[i] - q[i])
            for i in range(1, j + 1)
        )
        formula = u * sum(
            sp.binomial(j, i) * (-f * r) ** (j - i) * base[i] for i in range(1, j + 1)
        )
        check(sp.expand(observed - formula) == 0, "centered level formula")
    e, l, B, y, z = sp.symbols("e l B y z")
    v = y + l
    J = e - 2 * (l - z)
    left = 1 + (1 + e - l + z) ** 2 + v**2 - 2 - y**2 - 2 * B * e - e**2 / 2
    right = J * (J + 2 * (1 - y)) / 2 + (1 - 2 * B + y) * e + 2 * v * z - z**2
    check(sp.expand(left - right) == 0, "last comparison")
    g = (3 * sp.sqrt(2) - 4) / 8
    r = (2 - sp.sqrt(2)) / 4
    check(
        sp.simplify(r * r - g * (1 - 2 * r)) == 0
        and sp.simplify(24 * g * (1 - r) ** 2 - 3 * sp.sqrt(2) / 8) == 0,
        "two-channel threshold",
    )
    sigma, b, y = sp.symbols("sigma b y")
    U = y + 2 * b - 1
    G = sp.Matrix([2 * b * b - y * y - 1 + sigma * U**2, 2 * b**3 + y**3 - 1 - sigma**2 * U**3])
    J = G.jacobian([b, y])
    check(
        sp.factor(J.det() - 12 * (b + sigma * U) * (y - sigma * U) * (b + y)) == 0, "root Jacobian"
    )
    Gs = G.diff(sigma)
    check(
        sp.factor(Gs[1] * J[0, 1] - Gs[0] * J[1, 1] - (sigma * U - 3 * y) * (y - sigma * U) * U**2)
        == 0,
        "root monotonicity",
    )


def constants():
    def g2(b, y, t):
        b, y, t = map(Q, (b, y, t))
        return 2 * b * b - y * y - 1 + t * (2 * b + y - 1) ** 2

    def g3(b, y, t):
        b, y, t = map(Q, (b, y, t))
        return 2 * b**3 + y**3 - 1 - t * t * (2 * b + y - 1) ** 3

    p = Q(1, 5)
    x = Q(1, 4)
    check(g3(".72", ".601", 0) < 0 < g3(".8", ".43", p), "large box")
    check(g3(".77", ".43", 0) < 0 < g2(".77", ".43", 0), "large left")
    check(g2(".748", ".601", p) < 0 < g3(".748", ".601", p), "large right")
    check(g3(".745", ".601", p) < 0 < g3(".775", ".43", 0), "large roots")
    check(g3(".741", ".650", x) < 0 < g3(".743", ".649", x), "four box")
    check(g3(".742", ".649", x) < 0 < g2(".742", ".649", x), "four left")
    check(g2(".7419", ".65", x) < 0 < g3(".7419", ".65", x), "four right")

    alpha = Q(1, 128)
    umax = 257 * Q(3, 16) ** 5 * x**5
    factor = 257 * Q(3, 16) ** 5 * x**2 * Q("1.284") ** 3
    check(umax < Q(".00006") and factor < Q(".008"), "positive level range")
    check(Q(".5") + 2 * umax + umax**2 < Q(".501"), "third error")
    check(7 - 18 * x - 25 * alpha > 0 and 2 - 2 * x - 5 * alpha > 0, "fourth residual")
    for m in (4, 5):
        a, b, y, R = [
            Q(z)
            for z in (
                (".741", ".743", ".65", ".284") if m == 4 else (".745", ".775", ".601", ".231")
            )
        ]
        check((2 * b + y - 1) / m <= R and (b + R) / (1 + R) < Q(".83"), "endpoint box")
        check(R / (m * (1 + R)) < Q(".056"), "center adjustment")
        check(
            y * y + y**3 - 2 * b * b * (1 - b) < Q(".414" if m == 4 else ".309"), "negative cost"
        )
        check(R * R * (1 + R) < Q(4, 27), "signed pole cube")
    check(Q(".501") + 3 * Q(".056") + 3 * Q(".056") ** 2 + Q(".25") < 1, "total error")
    b2, b3, b4 = (
        Q(".742"),
        Q(".75") * (Q(".5") - 3 * alpha) / 2,
        Q(".75") * (Q(".125") - 7 * alpha) / 6,
    )
    M = Q("5.128")
    w = Q(".054")
    den = Q(".743") + 2 * Q(".056")
    check(Q(".282") * x / (1 + Q(".282")) > w, "minimum shift")
    check(Q(".742") < Q(".75") - alpha < Q(".75") - alpha + umax < Q(".743"), "second difference")
    check(M * (b3 + 3 * w * b2) > Q(3, 2) * den, "four third ratio")
    check(M * M * (b4 + 4 * w * b3 + 6 * w * w * b2) > Q(3, 2) * den, "four fourth ratio")
    check(2 * p * Q(".231") / Q("1.231") / (1 - p - alpha) < Q(".10"), "other shifts")
    check((1 - 2 * p - 3 * alpha) / 2 > Q(".288"), "other third ratio")
    check(Q("5.92") * Q(".288") > Q("1.10") * Q(3, 2), "large third comparison")
    check(
        Q("5.92") ** 2 * (Q(".24") - 7 * alpha) / 6 + 4 * Q(".92") * Q(".288")
        > Q("1.10") * Q(3, 2),
        "large fourth comparison",
    )
    f = Q(1, 3)
    check(g3(".731", ".7454", f) < 0 < g3(".732", ".745", f), "three box")
    check(g3(".7312", ".745", f) < 0 < g2(".7312", ".745", f), "three left")
    check(g2(".7311", ".7454", f) < 0 < g3(".7311", ".7454", f), "three right")
    check(
        Q(".402") < (2 * Q(".731") + Q(".745") - 1) / 3
        and (2 * Q(".732") + Q(".7454") - 1) / 3 < Q(".404"),
        "three R",
    )
    rho = Q(".0576")
    y = Q(".00282")
    check(
        (1 + rho) ** 2 > Q(34, 27) * (1 - rho) ** 2 and 256 * rho**4 / (1 - rho**4) < y,
        "three bias",
    )
    check(
        y < 2 * alpha and 7 - 18 * f - 25 * alpha > 0 and 2 - 2 * f - 5 * alpha > 0, "three angle"
    )
    aa = Q(".0955")
    bb = Q(".096")
    check(aa < Q(".402") * f / Q("1.402") and bb > Q(".404") * f / Q("1.404"), "three shift")
    check(Q(".658") < 1 - f - alpha and 1 - f - alpha + y < Q(".662"), "three second")
    tmin = (1 - f) * (1 - 2 * f - 3 * alpha) / 2
    check(Q(".103") < tmin and tmin + y + y * y < Q(".107"), "three third")
    check(-(1 - f) * alpha * (7 - 11 * f) / 6 > Q("-.003"), "three fourth")
    M, MM = Q("4.206"), Q("4.212")
    bmin, bmax = Q(".658"), Q(".662")
    dmin = Q(".103") + 3 * aa * bmin + 3 * aa * aa
    dmax = Q(".107") + 3 * bb * bmax + 3 * bb * bb
    check(
        M * dmin > Q("1.5") * (bmax + 2 * bb) and MM * dmax < Q("1.7") * (bmin + 2 * aa),
        "three ratios",
    )
    check(
        M * M * (Q("-.003") + 4 * aa * Q(".103") + 6 * aa**2 * bmin + 4 * aa**3)
        > Q("1.5") * (bmax + 2 * bb),
        "three fourth ratio",
    )
    check(y * MM**2 * (bmax + 2 * bb + MM * dmax) < Q(".12"), "three displacement")
    check(
        Q(".746") ** 2 + Q(".746") ** 3 - 2 * Q(".732") ** 2 * (1 - Q(".732")) < Q(".686"),
        "three pole stretch",
    )
    check(
        Q(".686") + 2 * Q(".404") ** 2 * Q("1.404") + Q(".12") < Q(".7") + Q(".7") * Q(".83")
        and Q(".83") ** 2 < Q(".7"),
        "three negative fourth",
    )
    check(
        2 * Q(".775") ** 2 * (1 - Q(".775")) > Q(".27")
        and Q(8, 27) + Q(".01") - Q(".27") < Q(".04"),
        "larger negative fourth",
    )
    a = Q(".746") ** 2
    check(
        (2 * Q(".732") ** 2 - 1) ** 2 / 2 < Q(".003")
        and (2 * Q(".731") ** 2 - 2 * Q(".404") ** 2) ** 2 / 2 > Q(".25"),
        "three dispersion",
    )
    check(2 * a + Q(".06") - 1 < Q(".18") and Q(".18") * Q("2.7") / 2 < Q(".5"), "three sign gain")
    check(
        Q(".08") * Q(".65") ** 2 + Q(".04") ** 2 + (2 * Q(".775") ** 2 - 1) ** 2 / 2 < Q(".06"),
        "large squared negative mass",
    )
    check(Q(".49") - 1 + (2 * Q(".732") ** 2 - Q(".745") ** 2) ** 2 < 0, "three negative case")
    V0 = Q(".43") ** 2
    check(
        (V0 + Q(".04")) ** 2 - 1 + 3 * Q(".775") ** 4 - 2 * Q(".775") ** 2 * V0 < 0,
        "large negative case",
    )
    check(
        (Q("2.8") - 2 * Q(".75")) ** 2 > Q(9, 4) * Q(".75") and Q(".43") + V0 > Q(".61"),
        "secant slope",
    )
    P = lambda val: 3 * Q(val) / 2 - 2 * Q(val) ** 2
    check(Q("-.04") < P(".775") < P(".731") < Q(".028"), "tangent slopes")
    check(Q(".028") / Q(".61") < Q(".05") < 2 * Q(".731") ** 2 - 1, "positive excess")


def check_transition():
    algebra()
    constants()
    print("Centered endpoint, angular identities and rational constants passed.")
