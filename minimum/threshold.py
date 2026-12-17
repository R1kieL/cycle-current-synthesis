"""Exact constructive intervals for F=1/m, S=F^2, K>=F^2.

The ordered endpoint is sharp for m>=3. For m=2 finite reverse
rates raise the endpoint. The comparison then uses short_ring.py.
The two-channel case m=1 has its own quadratic comparison.
"""

from fractions import Fraction as Q
from functools import lru_cache

from profiles import Root, frac
from budget import Box


def evaluate(p, x):
    value = Box(Q(0), Q(0))
    for a in p.all_coeffs():
        value = value * x + frac(a)
    return value


@lru_cache(maxsize=128)
def compare_endpoint(m, level=Q(0), bits=120):
    """Return an interval for 6 D_m and its exact comparison to level.

    Demand the ordered real endpoint in the proof. Roots of the squared
    equation with incorrect sign are always discarded. A missing certificate
    does not rule out other realizations.
    """
    import sympy as sp

    if not isinstance(m, int) or m < 2:
        raise ValueError("The reciprocal construction requires m >= 2")
    r = sp.Poly(sp.Symbol("r"), domain=sp.QQ)
    q = [-1 - m * r**j for j in range(1, 4)]
    R = (q[0] ** 2 + q[1]) * sp.Rational(1, 2)
    G = q[0] ** 3 - q[0] * R * 6 - q[2]
    pol = G**2 - 36 * R**3
    den = 6 * R
    t = -q[0] * den - 2 * G
    d = -q[0] * den - G
    score = 6 * ((1 + m * r**4) * den**4 + t**4 - 2 * d**4)
    larger = score - den**4 * sp.Rational(level.numerator, level.denominator)
    for fac, _ in pol.factor_list()[1]:
        for (l, h), _ in fac.intervals(
            inf=0, sup=1, eps=sp.Rational(1, 2 ** (bits + m.bit_length()))
        ):
            root = Root(fac, l, h)
            if not all(root.test(v) > 0 for v in (R, G, r, -t, d - r * den, den - d)):
                continue
            if m >= 3:
                # Isolate the actual endpoint from the proof, in the rescaled variables.
                bnum = d - r * den
                ynum = r * den - t
                common = den * (1 - r)
                a, b, c, high = {3: (7310, 7320, 7450, 7454), 4: (7410, 7430, 6490, 6500)}.get(
                    m, (7450, 7750, 4300, 6010)
                )
                box = (
                    10000 * bnum - a * common,
                    b * common - 10000 * bnum,
                    10000 * ynum - c * common,
                    high * common - 10000 * ynum,
                )
                if not all(root.test(v) > 0 for v in box):
                    continue
            direction = root.test(larger)
            if m == 2 and direction <= 0:
                continue
            x = Box(frac(root.lo), frac(root.hi))
            delta = evaluate(den, x)
            if delta.lo > 0:
                return evaluate(score, x) / delta**4, direction
    return None


def endpoint(m, level=Q(0), bits=120):
    """Return an interval for a certified constructive endpoint above level."""
    row = compare_endpoint(m, level, bits)
    return row[0] if row and row[1] > 0 else None


def reciprocal_cost(data):
    """Return an exact total on the certified subintervals, else None."""
    from counts import normalize
    from leafbound import spectral_exclusion

    f, s, k = normalize(data)
    if f.numerator != 1 or s != f * f or k < s:
        return None
    m = f.denominator
    if m == 1:
        return 4 if 32 * (k - 1) ** 2 < 9 else 5
    if m == 2:
        from short_ring import below

        return 5 if below(k) else 6
    if k >= s + Q(32, 9) * f**3 or spectral_exclusion(m + 1, 2, (f, s, k)):
        return m + 4
    if k <= s + Q(3, 25) * f**3:
        return m + 3
    row = compare_endpoint(m, (k - s) / f**3)
    if row is None:
        return None
    if row[1] > 0:
        return m + 3
    return m + 4


def limiting_constant(bits=100):
    """Enclose 12(1-d^2)^2 by rational bisection."""
    lo, hi = Q(77, 100), Q(78, 100)
    for _ in range(bits):
        d = (lo + hi) / 2
        if (2 * d * d - 1) ** 3 < (1 - 2 * d**3) ** 2:
            lo = d
        else:
            hi = d
    return Box(12 * (1 - hi * hi) ** 2, 12 * (1 - lo * lo) ** 2)


if __name__ == "__main__":
    from short_ring import threshold

    print(f"2 K threshold approximately {float(threshold().middle()):.15f}")
    for m in (3, 4, 10, 20, 50, 100, 1000):
        x = endpoint(m)
        if x:
            print(m, f"threshold coefficient {float(x.middle()):.10f}")
    print(f"Asymptotic coefficient {float(limiting_constant().middle()):.12f}")
