"""Return-time and spectral bounds for rings with one leaf per attachment site."""

from profiles import third_gate


def pole_cap(n, g, f, q):
    """Upper bound for each leaf return time. q=P3, f=F."""
    if g < 2 or q > f * f or third_gate(n, g - 1, f, q):
        return None
    if g == n and f <= 1:
        return f
    if g == 2 and f * (n - 1) == 1:
        return f
    return 2 * f


def spectral_exclusion(n, g, data):
    """True excludes g single-leaf sites at period n. False is inconclusive."""
    from counts import inverse_powers

    _, f, q, r = inverse_powers(data)
    cap = pole_cap(n, g, f, q)
    if cap is None:
        return False
    # lambda=sinh(A/2)/(cosh(A/2)-cos(phi)) is at most n F.
    max_square = g * cap**2 + n * f * (n * f - 1 + f)
    for t in (f, 3 * f / 4, 3 * cap / 4):
        v = q - 2 * t * f + t * t + g * max(4 * t**3 / 27, cap * (cap - t) ** 2)
        w = r - 2 * t * q + t * t * f
        if v <= 0 or (w > 0 and w * w >= v * v * max_square):
            return True
    return False
