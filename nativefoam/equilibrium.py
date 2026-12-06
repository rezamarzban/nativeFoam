"""Chemical equilibrium of an ideal-gas mixture (element-potential Newton method).

``Equilibrium.tp(T, p, b)`` : minimum Gibbs energy at fixed T and p.
``Equilibrium.hp(h, p, b)`` : adiabatic, isobaric (flame temperature) -> T and composition.
b = element amounts [kmol of element per kg of mixture] (``element_amounts``).
All amounts are per kg of mixture, so n_i [kmol/kg] and N = sum n_i = 1 / mean molar mass.
"""
import math

from . import NativeFoamError
from .linalg import solve, brent
from .thermo import RU, PSTD


MIN_T = 400.0


class EqState(object):
    """Result: composition and thermodynamic state of an equilibrium mixture."""

    def __init__(self, thermo, T, p, n, u):
        self.T, self.p, self.n, self.u = T, p, n, u      # u: warm start (lambdas, ln N)
        self.N = sum(n)
        self.W = 1.0 / self.N
        self.X = [v / self.N for v in n]
        self.Y = [n[i] * thermo.W[i] for i in range(thermo.n)]
        self.rho = p / (RU * T * self.N)
        self.h = thermo.h(T, self.Y)
        self.cp = None
        self._th = thermo

    def species(self, floor=1e-6):
        """[(name, mole fraction)] above floor, largest first."""
        return sorted(((self._th.names[i], x) for i, x in enumerate(self.X) if x > floor),
                      key=lambda t: -t[1])


class Equilibrium(object):
    def __init__(self, thermo):
        self.th = thermo
        self.els = thermo.elements
        self.a = [[s.elements.get(e, 0.0) for e in self.els] for s in thermo.sp]

    def element_amounts(self, Y):
        th = self.th
        return [sum(self.a[i][j] * Y[i] / th.W[i] for i in range(th.n)) for j in range(len(self.els))]

    # ------------------------------------------------------------------ T, p
    def tp(self, T, p, b, guess=None, y0=None, tol=1e-11, maxit=200):
        """Equilibrium at fixed T and p; falls back to continuation from a hot state when the direct
        Newton iteration (poor starting point at low T) fails."""
        try:
            return self._solve(T, p, b, guess, y0, tol, maxit)
        except NativeFoamError:
            if T >= 1500.0:
                raise
        u = None
        Tc = 2000.0
        steps = 12
        for k in range(steps + 1):
            Tk = Tc * (T / Tc) ** (k / float(steps))
            st = self._solve(Tk, p, b, u, y0, tol, maxit)
            u = st.u
        return st

    def _solve(self, T, p, b, guess, y0, tol, maxit):
        th = self.th
        ns = th.n
        if T < MIN_T:
            raise NativeFoamError("equilibrium is only supported for T >= %g K (the composition is "
                                  "trivial below that and the Gibbs minimisation is ill-conditioned)" % MIN_T)
        E = [j for j, v in enumerate(b) if v > 1e-30 * max(b)]
        S = [i for i in range(ns) if all(self.a[i][j] == 0.0 or j in E for j in range(len(self.els)))]
        ne = len(E)
        c = [th.sp[i].g_RT(T) + math.log(p / PSTD) for i in S]
        A = [[self.a[i][j] for j in E] for i in S]
        bb = [b[j] for j in E]
        scale = sum(bb) / ne

        def n_of(u):
            lnN = u[ne]
            out = []
            for k in range(len(S)):
                e = lnN - c[k] + sum(A[k][j] * u[j] for j in range(ne))
                out.append(math.exp(max(min(e, 600.0), -700.0)))
            return out

        def resid(u):
            n = n_of(u)
            F = [(sum(A[k][j] * n[k] for k in range(len(S))) - bb[j]) / bb[j] for j in range(ne)]
            F.append((sum(n) - math.exp(u[ne])) / math.exp(u[ne]))
            return F, n

        starts = []
        if guess is not None:
            starts.append(list(guess))
        starts.append(self._initial(S, A, c, y0, ne, bb))
        starts.append(self._initial(S, A, c, None, ne, bb))
        last_err = None
        for u in starts:
            u = list(u)
            F, n = resid(u)
            fn = max(abs(x) for x in F)
            for _ in range(maxit):
                if fn < tol:
                    full = [0.0] * ns
                    for k, i in enumerate(S):
                        full[i] = n[k]
                    uu = u[:ne] + [u[ne]]
                    return EqState(th, T, p, full, uu)
                N = math.exp(u[ne])
                J = [[0.0] * (ne + 1) for _ in range(ne + 1)]
                for j in range(ne):
                    for m in range(ne):
                        J[j][m] = sum(A[k][j] * A[k][m] * n[k] for k in range(len(S))) / bb[j]
                    J[j][ne] = sum(A[k][j] * n[k] for k in range(len(S))) / bb[j]
                for m in range(ne):
                    J[ne][m] = sum(A[k][m] * n[k] for k in range(len(S))) / N
                J[ne][ne] = 0.0        # sum(n)/N does not depend on ln N
                try:
                    d = solve(J, [-x for x in F])
                except NativeFoamError:
                    break
                mx = max(abs(x) for x in d)
                lim = min(1.0, 5.0 / mx) if mx > 0 else 1.0
                alpha = lim
                for _ls in range(30):
                    un = [u[k] + alpha * d[k] for k in range(ne + 1)]
                    Fn, nn = resid(un)
                    fnn = max(abs(x) for x in Fn)
                    if fnn < fn * (1 - 1e-4 * alpha) or fnn < tol:
                        break
                    alpha *= 0.5
                else:
                    break
                u, F, n, fn = un, Fn, nn, fnn
            last_err = fn
        raise NativeFoamError("equilibrium (T=%.1f K, p=%.4g Pa) did not converge (residual %.2g)"
                              % (T, p, last_err if last_err is not None else -1))

    def _initial(self, S, A, c, y0, ne, bb):
        """Least-squares element potentials that reproduce a reference composition (ln n_i)."""
        th = self.th
        if y0 is not None:
            n0 = [y0[i] / th.W[i] for i in S]
        else:
            n0 = [0.04 / len(S)] * len(S)
        floor = 1e-12 * sum(n0)
        n0 = [max(v, floor) for v in n0]
        tot = sum(n0)
        w = [max(v / tot, 1e-3) for v in n0]
        rows = [A[k] + [1.0] for k in range(len(S))]
        rhs = [math.log(n0[k]) + c[k] for k in range(len(S))]
        m = ne + 1
        ata = [[sum(w[k] * rows[k][i] * rows[k][j] for k in range(len(S))) for j in range(m)] for i in range(m)]
        atb = [sum(w[k] * rows[k][i] * rhs[k] for k in range(len(S))) for i in range(m)]
        for i in range(m):
            ata[i][i] += 1e-9
        return solve(ata, atb)

    # ------------------------------------------------------------------ h, p
    def hp(self, h0, p, Y0, T_lo=400.0, T_hi=6000.0, tol=1e-9):
        """Adiabatic equilibrium at pressure p for a mixture of initial composition Y0 and enthalpy h0."""
        b = self.element_amounts(Y0)
        cache = {"u": None}

        def hmix(T):
            st = self.tp(T, p, b, guess=cache["u"], y0=Y0)
            cache["u"] = st.u
            return st

        def f(T):
            return hmix(T).h - h0
        flo = None
        for T_try in [T_lo] + [t for t in (600.0, 800.0, 1000.0, 1300.0) if t > T_lo]:
            try:
                flo = f(T_try)
            except NativeFoamError:
                continue
            T_lo = T_try
            break
        if flo is None:
            raise NativeFoamError("equilibrium did not converge for any starting temperature")
        fhi = f(T_hi)
        if flo > 0:
            raise NativeFoamError("enthalpy is below the equilibrium enthalpy at %g K" % T_lo)
        if fhi < 0:
            raise NativeFoamError("enthalpy is above the equilibrium enthalpy at %g K" % T_hi)
        T = brent(f, T_lo, T_hi, flo, fhi, tol=tol * 1000)
        return self.tp(T, p, b, guess=cache["u"], y0=Y0)
