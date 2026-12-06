"""Tiny dense linear algebra (standard library only) for the small systems the calculators solve."""
from . import NativeFoamError


def solve(a, b):
    """Solve a x = b by Gaussian elimination with partial pivoting.  a: list of rows (copied)."""
    n = len(b)
    m = [list(a[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(m[r][c]))
        if abs(m[piv][c]) < 1e-300:
            raise NativeFoamError("singular matrix in linear solve")
        if piv != c:
            m[c], m[piv] = m[piv], m[c]
        pc = m[c][c]
        row_c = m[c]
        for r in range(c + 1, n):
            f = m[r][c] / pc
            if f != 0.0:
                row_r = m[r]
                for k in range(c, n + 1):
                    row_r[k] -= f * row_c[k]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = m[r][n]
        row = m[r]
        for k in range(r + 1, n):
            s -= row[k] * x[k]
        x[r] = s / row[r]
    return x


def brent(f, a, b, fa=None, fb=None, tol=1e-12, maxit=200):
    """Root of f in [a, b] (sign change required): bisection/secant (Brent's method)."""
    fa = f(a) if fa is None else fa
    fb = f(b) if fb is None else fb
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    if fa * fb > 0:
        raise NativeFoamError("root not bracketed")
    c, fc = a, fa
    d = e = b - a
    for _ in range(maxit):
        if fb * fc > 0:
            c, fc = a, fa
            d = e = b - a
        if abs(fc) < abs(fb):
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        tol1 = 2 * 2.2e-16 * abs(b) + 0.5 * tol
        xm = 0.5 * (c - b)
        if abs(xm) <= tol1 or fb == 0.0:
            return b
        if abs(e) >= tol1 and abs(fa) > abs(fb):
            s = fb / fa
            if a == c:
                p, q = 2 * xm * s, 1 - s
            else:
                q = fa / fc
                r = fb / fc
                p = s * (2 * xm * q * (q - r) - (b - a) * (r - 1))
                q = (q - 1) * (r - 1) * (s - 1)
            if p > 0:
                q = -q
            p = abs(p)
            if 2 * p < min(3 * xm * q - abs(tol1 * q), abs(e * q)):
                e, d = d, p / q
            else:
                d = e = xm
        else:
            d = e = xm
        a, fa = b, fb
        b += d if abs(d) > tol1 else (tol1 if xm > 0 else -tol1)
        fb = f(b)
    return b
