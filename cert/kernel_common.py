"""Shared rigorous enclosures for the inverse-power-law angular kernel b_col (python-flint arb).

Parametrisation (PROOFS.md, Part B, derived from ISV App. A.1 with psi_0 = 1/4):
  n = q - 1,   x = sin(phi),   g(phi) = (1 - sin^n phi)/cos^2 phi = G(cos^2 phi),
  G(c) = (1 - (1-c)^m)/c = m * int_0^1 (1 - c v)^(m-1) dv,  m = n/2,
  I(lam)       = int_0^{pi/2} (1 + lam g)^(-1/2) dphi,     Theta = pi - 2 I,
  A(lam)       = Theta/lam = int_0^{pi/2} 2 g / (u (1+u)) dphi,  u = sqrt(1 + lam g),
  Theta_lam    = int_0^{pi/2} g (1 + lam g)^(-3/2) dphi,
  eps(lam)     = lam (1+lam)^((n-2)/2) = p^(-n).

Monotonicity facts used (all proved in PROOFS.md, Lemma B2):
  * for every n > 0, phi -> g(phi) is monotone on [0, pi/2] (decreasing if n < 2, increasing if n > 2);
  * if n <= 2 then n/2 <= g <= 1;
  * A, I, Theta_lam are non-increasing in lam;  Theta is increasing;
  * if g <= 1:  B(lam) = (1+lam)^(1/2) I(lam) and C(lam) = (1+lam)^(3/2) Theta_lam(lam) are non-decreasing.

Quadrature: [0, pi/2] is cut into M equal pieces.  On a piece, g lies in the hull of its endpoint
enclosures (monotonicity in phi), so for an integrand F(g) that is monotone or unimodal in g the
integral over the piece lies in (piece length) * [min F, max F] over that hull.  Summing gives a
rigorous enclosure.  Floating point is never used for any bound.
"""
from flint import arb, ctx

ctx.prec = 96

PI = arb.pi()


def ball(lo, hi):
    """Smallest arb ball containing the two arb/fmpq/int values lo and hi (and everything in between)."""
    return arb(lo).union(arb(hi))


def lo(x):
    return x.lower()


def hi(x):
    return x.upper()


def hull(*xs):
    r = xs[0]
    for x in xs[1:]:
        r = r.union(x)
    return r


class GGrid:
    """Enclosures of g on the M pieces of [0, pi/2] for all n in the ball N (n > 0)."""

    def __init__(self, N, M):
        self.N, self.M = N, M
        m = N / 2
        gk = []
        for k in range(M + 1):
            if k == 0:
                gk.append(arb(1))                       # g(0) = 1 exactly
            elif k == M:
                gk.append(m)                            # g(pi/2) = n/2 (limit)
            else:
                ph = PI * k / (2 * M)
                c = ph.cos() ** 2
                L = 2 * ph.sin().log()                  # log(1 - c) = log(sin^2 phi)
                gk.append(-((m * L).expm1()) / c)       # (1 - (1-c)^m)/c
        self.gk = gk
        # piece k = [phi_k, phi_{k+1}]: g in [a_k, b_k]
        self.a = [lo(gk[k].union(gk[k + 1])) for k in range(M)]
        self.b = [hi(gk[k].union(gk[k + 1])) for k in range(M)]
        self.dphi = PI / (2 * M)
        self.gmax = max_upper(self.b)
        self.gmin = min_lower(self.a)

    # integral of an increasing function F(g): enclosure [dphi*sum F(a_k), dphi*sum F(b_k)]
    def int_increasing(self, F):
        slo = sum((F(x) for x in self.a), arb(0))
        shi = sum((F(x) for x in self.b), arb(0))
        return ball(lo(self.dphi * slo), hi(self.dphi * shi))

    def int_decreasing(self, F):
        slo = sum((F(x) for x in self.b), arb(0))
        shi = sum((F(x) for x in self.a), arb(0))
        return ball(lo(self.dphi * slo), hi(self.dphi * shi))

    def int_unimodal(self, F, peak):
        """F increasing for g < peak, decreasing for g > peak (peak may be None = +infinity)."""
        slo, shi = arb(0), arb(0)
        Fpk = F(peak) if peak is not None else None
        for x, y in zip(self.a, self.b):
            fx, fy = F(x), F(y)
            slo += fx.min(fy)
            top = fx.max(fy)
            if peak is not None and ball(x, y).overlaps(peak):
                top = top.max(Fpk)
            shi += top
        return ball(lo(self.dphi * slo), hi(self.dphi * shi))


def max_upper(xs):
    r = xs[0]
    for x in xs[1:]:
        r = r.max(x)
    return hi(r)


def min_lower(xs):
    r = xs[0]
    for x in xs[1:]:
        r = r.min(x)
    return lo(r)


def FA(lam):
    def f(gm):
        u = (1 + lam * gm).sqrt()
        return 2 * gm / (u * (1 + u))
    return f


def FI(lam):
    def f(gm):
        return (1 + lam * gm).rsqrt()
    return f


def FC(lam):
    def f(gm):
        w = 1 + lam * gm
        return gm / (w * w.sqrt())
    return f


def integrals(grid, lam, need_A=True, need_I=True):
    """Enclosures of A(lam), I(lam), Theta_lam(lam) for all n in grid.N (lam > 0 exact)."""
    out = {}
    if need_A:
        out['A'] = grid.int_increasing(FA(lam))          # F_A increasing in g
    if need_I:
        out['I'] = grid.int_decreasing(FI(lam))          # F_I decreasing in g
    out['T'] = grid.int_unimodal(FC(lam), 2 / lam)       # F_C: peak at g = 2/lam
    return out


def G1(N):
    """int_0^{pi/2} g dphi = sqrt(pi) Gamma((n+1)/2)/Gamma(n/2)   (PROOFS.md, Lemma B3)."""
    return PI.sqrt() * ((N + 1) / 2).gamma() * (N / 2).rgamma()


def Gm12(grid):
    """int_0^{pi/2} g^(-1/2) dphi, enclosure by the piece sums (g^(-1/2) decreasing in g)."""
    return grid.int_decreasing(lambda gm: gm.rsqrt())
