"""Additional symbolic and determinant checks. SymPy is optional."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, prod
import sympy as sp

from realize import check, Ring


def zero(x, name):
    check(sp.cancel(x) == 0, name)


def inverse_four():
    """Obtain the first three signed moments by substituting the forward series."""
    x, F, S, K, b, f = sp.symbols("x F S K b f")
    d, s, k = F-f, S-b, K-b
    u = [1, d/2, F*d/2-s/6, (5*F**2-b)*d/8-F*s/4-d*s/6+F*k/24]
    z = x+F*x**2/2+S*x**3/6+F*K*x**4/24
    series = sp.expand(sum((-1)**j*y*z**(j+1) for j, y in enumerate(u)))
    rhs = x+f*x**2/2+b*x**3/6+f*b*x**4/24
    for i in range(1, 5):
        zero((series-rhs).coeff(x, i), "moment coefficients")
    upper = b+3*(F**2-f**2)/2
    lower = b-3*d*(F**2-b)/F+(4*d/F-2)*s+4*s**2/(3*F*d)
    zero(u[2]-u[1]**2-(upper-S)/6, "S cutoff")
    zero(u[1]*u[3]-u[2]**2-F*d*(K-lower)/48, "K floor")
    v = [(j+1)*y.subs({b: 0, f: 0}) if j else 1 for j, y in enumerate(u)]
    zero(v[2]-v[1]**2-(F**2-S)/2, "bare third")
    zero(v[1]*v[3]-v[2]**2-F**2*(K+3*F**2/2-S-3*S**2/(2*F**2))/6,
         "bare fourth")
    m, t = sp.symbols("m t")
    g = 3*t+2*t*t+t**3+4*t**4/(3*(1-t))
    zero(lower.subs({S: 0, f: t*F, b: t**2*F**2})/F**2+3-g, "dimensionless floor")
    g2 = (24*m**3+12*m**2+34*m+9)/(3*m*(2*m-1)*(2*m+1)**3)
    g3 = -(192*m**3+624*m**2-220*m-243)/(3*m*(4*m-1)*(4*m+3)**3)
    for j, expr in ((2, g2), (3, g3)):
        zero(g.subs(t, 4/(4*m+j))-3/m-expr, "minimum period family")
    check(all(v > 0 for v in sp.Poly(sp.fraction(-g3)[0].subs(m, m+1), m).all_coeffs()),
          "strict sign for all positive integers")


def principal():
    """Compare the cut formula to the determinant on every nonempty deletion."""
    total = 0
    for n in range(2, 9):
        ring = Ring.from_rates([n+j+2 for j in range(n)], [j+1 for j in range(n)])
        lo, hi = ring.reverse, ring.forward
        matrix = sp.zeros(n)
        for i in range(n):
            j = (i+1) % n
            matrix[i, i] += hi[i]
            matrix[j, j] += lo[i]
            matrix[i, j] -= hi[i]
            matrix[j, i] -= lo[i]
        denom = ring.P[1]
        pi = [matrix.minor_submatrix(i, i).det()/denom for i in range(n)]
        q = [pi[(i+1) % n]*lo[i]/(pi[i]*hi[i]) for i in range(n)]
        check(sum(pi) == 1 and all(0 < t < 1 for t in q), "stationary fluxes")
        for size in range(1, n+1):
            for sites in combinations(range(n), size):
                rest = [i for i in range(n) if i not in sites]
                lhs = matrix.extract(rest, rest).det()/(denom*prod(pi[i] for i in sites))
                rhs = 1/(1-prod(q))
                for i, j in zip(sites, sites[1:]+(n+sites[0],)):
                    rhs *= 1-prod(q[k % n] for k in range(i, j))
                check(0 < lhs == rhs <= 1, "cycle principal minor")
                total += 1
    print("Principal minors checked from exact determinants:", total)


def catalan():
    """Congruence to the identity and the Jacobi block, in exact integers."""
    x = sp.Symbol("x")
    n = 14
    polynomials = [1, x-1]
    while len(polynomials) < n:
        polynomials.append(sp.expand((x-2)*polynomials[-1]-polynomials[-2]))
    p = sp.Matrix([[sp.Poly(v, x).nth(j) for j in range(n)] for v in polynomials])
    def cat(k):
        return comb(2*k, k)//(k+1)
    for shift in (0, 1):
        h = sp.Matrix([[cat(i+j+shift) for j in range(n)] for i in range(n)])
        J = sp.eye(n)
        if shift:
            for j in range(n-1):
                J[j+1, j+1] = 2
                J[j+1, j] = J[j, j+1] = 1
        check(p*h*p.T == J and J.det() == 1, "Catalan congruence")
    check(list(p[:, 0]) == [(-1)**j for j in range(n)], "kernel at zero")


def four_gate():
    """Scaled fourth-order source and conservative constants for F >= c + 5."""
    t, s, k, q, z = sp.symbols("t S K q sigma")
    a, b = 2*s*z**2/3, k*z**2/3
    B = t-t**2+(2-a)*t**3+(-5+5*a-b)*t**4
    u = sp.expand(B+B**2+a*B**3+b*B**4)
    v = sp.expand(B+q*B**2+2*z**2*B**3/3+q*z**2*B**4/3)
    terms = [1, 1-q, 2*(1-q)+2*z**2*(1-s)/3,
             5*(1-q)+z**2*(2-10*s/3+k/3+q*(4*s-1)/3)]
    for j, term in enumerate(terms, 1):
        zero(u.coeff(t, j)-int(j == 1), "small inverse")
        zero(v.coeff(t, j)-(-1)**(j-1)*term, "scaled source")
    beta = 2+Q(4, 90)
    check(5-Q(11, 90)-beta/3-beta**2 == Q(67, 4050), "shifted block margin")
    check(Q(2, 3)*(2-Q(1, 30))-Q(10, 9)**2 == Q(31, 405), "ordinary block margin")


def sites():
    w, u, F, m, y = sp.symbols("w u F m y")
    a = w*u
    t = (F-w*a)/(2*(1-w))
    v = (m-w*a*a/3)/(1-w)-t*t
    g = w*a**3/4+3*t*(m-w*a*a/3)-2*(1-w)*t**3
    zero(g.diff(w)-(t-a)*(3*v-(t-a)**2), "gate inverse in w")
    zero(g.diff(u)-w*w*(3*a*a-8*a*t+6*t*t-6*v)/4, "gate inverse in 1/n")
    zero(g-w*a**3/4-(1-w)*(t**3+3*t*v), "third density moment")
    z, x, b, c = sp.symbols("z x b c")
    rate, alpha = b/(a*c), (b-a)*(c-b)/(a*b*c)
    zero(1+z/rate*(1+alpha/(z+1/b))-(1+a*z)*(1+c*z)/(1+b*z), "leaf law")
    zero(sp.integrate((x-a)*(x-b)*(x-c), (x, a, c))-(c-a)**3*(2*b-a-c)/12,
         "sign across the middle")
    sub = {F: sp.Rational(1, 4), m: sp.Rational(1, 32),
           w: sp.Rational(1, 2)+3*u/2-y/8}
    for form in (g.subs(sub)-sp.Rational(1, 128)-y/512, v.subs(sub)-(y-4*u)/64):
        for term in (form, form.diff(u), form.diff(y)):
            zero(term.subs({u: 0, y: 0}), "large period expansion")


def thirteen():
    """A rational sign test on four faces for the explicit 13-state pure ring."""
    from budget import interval
    from generator import count, transitions
    from sympy.polys.rings import ring
    line, x = ring("x", sp.QQ)
    t0 = Q("0.620759143326414804677478955140")
    d0 = Q("0.880582768615587560334827079600")
    radius = Q(1, 10**25)

    def coeffs(t, d):
        u = (1-t)/12
        f, w = (1+d)/2, (1-d)/2
        a, b = [2, 0, 0, 0, 0], [1, 1, 0, 0, 0]
        for _ in range(2, 14):
            a, b = b, [z+(b[j-1] if j else 0)-f*w*y for j, (y, z) in enumerate(zip(a, b))]
        p, q, r, h = [b[j]*u**(j-1)*(u+j*(t-u)/13) for j in range(1, 5)]
        y = f**13+w**13
        v = y-2*q*d*d
        S = p*p-6*(q*v+r*d*d*p)
        K = y*p*p-q*(8*d*d*S+6*v*v)-36*r*d*d*v*p-24*h*d**4*p*p
        return p, v, S, K

    # Compare the center to the fully tilted generator, independently of the recursion.
    p, v, s, k = coeffs(t0, d0)
    means = [t0]+[(1-t0)/12]*12
    u = [(1+d0)/(2*b) for b in means]
    w = [(1-d0)/(2*b) for b in means[1:]+means[:1]]
    c = count(13, transitions(u, w))
    check(c == (d0, v/p, d0*s/(p*p), k/p**3), "13-site tilt")
    t, d = interval(t0, radius), interval(d0, radius)
    p, v, _, _ = coeffs(t, d)
    F = v/(p*d)
    check(Q(".404137") < F.lo < F.hi < Q(".404139"), "13-site Fano interval")
    for face in (0, 1):
        for sign in (-1, 1):
            t = line(t0)+line(radius)*(x if face else sign)
            d = line(d0)+line(radius)*(sign if face else x)
            p, v, s, k = coeffs(t, d)
            obj = s if face == 0 else -k-v*(p*p*Q(9, 50)+s*Q(9, 4))
            check(sign*obj[(0,)] > sum(abs(z) for key, z in obj.items() if key != (0,)),
                  "rectangle sign")
    print("13-site bare witness: tilted center, four polynomial signs and Fano interval passed.")


def verify():
    thirteen()
    sites()
    inverse_four()
    principal()
    catalan()
    four_gate()
    print("Fourth-order inversions, length family, Catalan blocks and finite guarantee passed.")


if __name__ == "__main__":
    verify()
