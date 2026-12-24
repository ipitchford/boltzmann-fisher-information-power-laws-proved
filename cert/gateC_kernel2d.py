"""Gate C helpers: rigorous enclosures for the 2D inverse-power-law kernel (python-flint arb).

2D facts (PROOFS.md, Part C; same scattering parametrisation as Part B, psi_0 = 1/4):
  n = q - 1,  s = 1/(2n),  gamma = 1 - 4s = (q-3)/(q-1),
  b_col(theta) = -dp/dtheta = 2s eps^(-1-2s) eps_lam / Theta_lam      (no sin(theta) factor in 2D),
  chordal reference R_s(theta) = sin(theta/2)^(-1-2s) on S^1,
  rho2 := b_col / R_s = b_col sin(Theta/2)^(1+2s), and with s n = 1/2 exactly:
    small form  rho2 = 2s (A/2)^(1+2s) sinc(Theta/2)^(1+2s) (1+lam)^(2s) (1 + lam n/2) / C,
    large form  rho2 = 2s (1+1/lam)^(2s) (1/lam + n/2) cos(I)^(1+2s) / C,
  C = (1+lam)^(3/2) Theta_lam is monotone in lam for every n (non-decreasing if n <= 2, non-increasing
  if n >= 2), C(0) = G1 = int g, C(inf) = G_{-1/2} = int g^(-1/2); hence on [lam_a, lam_b] the value
  C(lam) lies in the hull of C(lam_a), C(lam_b) whatever the direction.
  Limits: rho2(0) = s G1^(2s)/4^s, rho2(inf) = 1/(2 G_{-1/2}); q = 2: rho2 == 1/4; q = 3: closed form.
  Lambda_{R_s} >= 2 Phi(8)/Phi(4), Phi(mu) = R(1/2 + sqrt mu) - R(1/2), R(z) = Gamma(z+s)/Gamma(z-s).
"""
import sys
from flint import arb, ctx, fmpq
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from kernel_common import ball, lo, hi, GGrid, integrals, G1, Gm12, PI

ctx.prec = 96


def hull(x, y):
    return x.union(y)


# ------------------------------------------------------------------ Lambda_R in 2D
def R(z, s):
    return (z + s).gamma() * (z - s).rgamma()       # rgamma: no pole at z - s = 0


Z8 = arb(1) / 2 + 2 * arb(2).sqrt()                 # z(8) = 1/2 + sqrt(8)
Z4 = arb(5) / 2                                     # z(4) = 1/2 + 2
Z0 = arb(1) / 2                                     # z(0)


def LambdaR2(s):
    return 2 * (R(Z8, s) - R(Z0, s)) / (R(Z4, s) - R(Z0, s))


def LambdaR2_min(slo, shi, parts=4):
    best = None
    for i in range(parts):
        a = slo + (shi - slo) * fmpq(i, parts)
        b = slo + (shi - slo) * fmpq(i + 1, parts)
        v = lo(LambdaR2(ball(a, b)))
        best = v if best is None else best.min(v)
    return lo(best)


# ------------------------------------------------------------------ grid of lambda points
def lam_grid(spo, j0=-12, j1=14):
    return [arb(2.0 ** (j / spo)) for j in range(j0 * spo, j1 * spo + 1)]   # exact binary64 values (not exactly 2^(j/spo))


def safe_meet(x, y):
    if x.overlaps(y):
        return x.intersection(y)
    return None


def point_data(grid, LAM):
    """Enclosures at the grid points (all n in grid.N): A, I, T = Theta_lam, Theta, C."""
    pts = []
    for lam in LAM:
        lamf = float(lam.mid())                       # step selection only
        d = integrals(grid, lam, need_A=lamf <= 4.0, need_I=lamf >= 0.25)
        th = None
        if 'A' in d:
            th = lam * d['A']
        if 'I' in d:
            t2 = PI - 2 * d['I']
            th = t2 if th is None else safe_meet(th, t2)
        if th is None:
            return None
        d['Th'] = th.intersection(ball(0, PI)) if th.overlaps(ball(0, PI)) else None
        if d['Th'] is None:
            return None
        d['C'] = (1 + lam) ** fmpq(3, 2) * d['T']
        d['lam'] = lam
        pts.append(d)
    return pts


def rho2_boxes(N, S, grid, LAM, expo_shift=None, pts=None, GM_override=None):
    """List of (Theta-enclosure, rho2-enclosure) over lambda-boxes covering [0, inf] (theta in (0, pi]).
    expo_shift (negative control): multiply rho2 by sin(theta/2)^expo_shift."""
    if pts is None:
        pts = point_data(grid, LAM)
    if pts is None:
        return None
    G1N = G1_mono(N)
    GM = Gm12(grid) if GM_override is None else GM_override
    E1 = 1 + 2 * S

    def small(lam_a, lam_b, Abox, Th_lo, Th_hi, Cbox):
        Th_lo = Th_lo.max(arb(0))
        Th_hi = Th_hi.min(PI)
        sinc_box = ball(lo((Th_hi / 2).sinc()), hi((Th_lo / 2).sinc()))
        L = ball(lam_a, lam_b)
        E = (1 + L) ** (2 * S) * (1 + L * N / 2)
        return 2 * S * (Abox / 2) ** E1 * sinc_box ** E1 * E / Cbox

    def large(t_lo, t_hi, I_hi, I_lo, Cbox):
        I_lo = I_lo.max(arb(0))
        I_hi = I_hi.min(PI / 2)
        Tb = ball(t_lo, t_hi)
        Et = (1 + Tb) ** (2 * S) * (Tb + N / 2)
        cosI = ball(lo(I_hi.cos()).max(arb(0)), hi(I_lo.cos()))     # cos >= 0 on [0, pi/2]
        return 2 * S * Et * cosI ** E1 / Cbox

    def shift(th_lo, th_hi):
        if expo_shift is None:
            return arb(1)
        if not (th_lo > 0):
            return None
        sl, su = (th_lo / 2).sin(), (th_hi / 2).sin()
        return ball(lo(su ** expo_shift), hi(sl ** expo_shift))

    out = []
    p0 = pts[0]
    # tail [0, lam_0]: A in [A(lam_0), G1], Theta in [0, Theta(lam_0)], C in hull(G1, C(lam_0))
    r = small(arb(0), p0['lam'], ball(lo(p0['A']), hi(G1N)), arb(0), hi(p0['Th']), hull(G1N, p0['C']))
    f = shift(arb(0), hi(p0['Th']))
    out.append((ball(0, hi(p0['Th'])), r * f if f is not None else None))
    for pa, pb in zip(pts[:-1], pts[1:]):
        lam_a, lam_b = pa['lam'], pb['lam']
        Cbox = hull(pa['C'], pb['C'])
        cand = []
        if 'A' in pa and 'A' in pb:
            cand.append(small(lam_a, lam_b, ball(lo(pb['A']), hi(pa['A'])), lo(pa['Th']), hi(pb['Th']), Cbox))
        if 'I' in pa and 'I' in pb:
            cand.append(large(1 / lam_b, 1 / lam_a, hi(pa['I']), lo(pb['I']), Cbox))
        cand = [c for c in cand if c.is_finite()]
        rr = cand[0] if cand else None
        for c in cand[1:]:
            m = safe_meet(rr, c)
            if m is None:
                return None
            rr = m
        f = shift(lo(pa['Th']), hi(pb['Th']))
        out.append((ball(lo(pa['Th']).max(arb(0)), hi(pb['Th']).min(PI)),
                    rr * f if (f is not None and rr is not None) else None))
    pz = pts[-1]
    r = large(arb(0), 1 / pz['lam'], hi(pz['I']), arb(0), hull(pz['C'], GM))
    f = shift(lo(pz['Th']), PI)
    out.append((ball(lo(pz['Th']), PI), r * f if f is not None else None))
    return out


def G1_mono(N):
    """G1(n) = int g_n over all n in the ball N.  g_n(phi) = (1 - sin^n phi)/cos^2 phi is non-decreasing
    in n for each phi, so G1 is non-decreasing in n: evaluate at the two (exact) endpoints only
    (a direct Gamma evaluation on a wide ball over-estimates badly)."""
    return ball(lo(G1(lo(N))), hi(G1(hi(N))))


def c1C2(boxes):
    """(c1 lower bound, C2 upper bound, ratio lower bound); any unbounded box gives ratio 0."""
    if boxes is None:
        return None, None, arb(0)
    c1, C2 = None, None
    for _, r in boxes:
        if r is None or not r.is_finite():
            return None, None, arb(0)
        c1 = lo(r) if c1 is None else c1.min(lo(r))
        C2 = hi(r) if C2 is None else C2.max(hi(r))
    if not (c1 > 0):
        return c1, C2, arb(0)
    return c1, C2, lo(c1 / C2)


def qbox_params(qa, qb):
    na, nb = qa - 1, qb - 1
    N = ball(na, nb)
    S = ball(fmpq(1, 2) / nb, fmpq(1, 2) / na)
    return N, S, fmpq(1, 2) / nb, fmpq(1, 2) / na


# ------------------------------------------------------------------ symmetrised comparison (ISV (1.7))
# ISV (1.7)/Prop. 2.5 compare the symmetrised kernels b(c) + b(-c) and b0(c) + b0(-c), c = cos(theta).
# With rho = b/b0 and w(theta) = b0(theta)/(b0(theta) + b0(pi - theta)),
#   (b(theta) + b(pi-theta)) / (b0(theta) + b0(pi-theta)) = w rho(theta) + (1 - w) rho(pi - theta),
# a function symmetric under theta -> pi - theta, so theta in (0, pi/2] suffices.

def chordal_weight(a, b, S):
    """For R_s: w = 1/(1 + tan(theta/2)^(1+2s)), non-increasing in theta on [0, pi/2 + small].
    Returns exact points (w_lo, w_hi) bracketing w over theta in [a, b], s in S."""
    E1 = 1 + 2 * S
    w_lo = lo(1 / (1 + (b / 2).tan() ** E1))
    w_hi = arb(1) if not (a > 0) else hi(1 / (1 + (a / 2).tan() ** E1))
    return w_lo.max(arb(0)), w_hi.min(arb(1))


SYM_CHECK = {'lists': 0, 'fallbacks': 0}      # audit counters for the window-monotonicity check


def sym_c1C2(boxes, S, weight=chordal_weight):
    """Rigorous (c1, C2, ratio) for the symmetrised comparison.  boxes: list of (Theta-ball, rho-ball)
    in increasing lambda order (so the true Theta-ranges are increasing in the list index)."""
    if boxes is None:
        return None, None, arb(0)
    for _, r in boxes:
        if r is None or not r.is_finite():
            return None, None, arb(0)
    K = len(boxes)
    tl = [lo(t).max(arb(0)) for t, _ in boxes]
    th = [hi(t).min(hi(PI)) for t, _ in boxes]
    # The partner-window search below finds every box meeting [P1, P2] only if both ends of the
    # Theta-ranges are non-decreasing in the box index; verify this exactly, else fail safe (ratio 0).
    SYM_CHECK['lists'] += 1
    for k in range(K - 1):
        if not (tl[k] <= tl[k + 1] and th[k] <= th[k + 1]):
            SYM_CHECK['fallbacks'] += 1
            return None, None, arb(0)
    rl = [lo(r) for _, r in boxes]
    rh = [hi(r) for _, r in boxes]
    tlf = [float(x) for x in tl]          # floats: window search only (then verified exactly)
    HP = hi(PI / 2)
    c1, C2 = None, None
    import bisect
    for j in range(K):
        if tl[j] > HP:
            break
        a, b = tl[j], th[j].min(HP)
        P1, P2 = lo(PI - b), hi(PI - a)    # partner theta range is inside [P1, P2]
        k = min(max(bisect.bisect_left(tlf, float(P1)) - 1, 0), K - 1)
        k0 = k1 = k
        while k0 > 0 and not (th[k0 - 1] < P1):
            k0 -= 1
        while k1 < K - 1 and not (tl[k1 + 1] > P2):
            k1 += 1
        lo2 = rl[k0]
        hi2 = rh[k0]
        for kk in range(k0 + 1, k1 + 1):
            lo2 = lo2.min(rl[kk])
            hi2 = hi2.max(rh[kk])
        w_lo, w_hi = weight(a, b, S)
        low = lo((w_lo * rl[j] + (1 - w_lo) * lo2).min(w_hi * rl[j] + (1 - w_hi) * lo2))
        up = hi((w_lo * rh[j] + (1 - w_lo) * hi2).max(w_hi * rh[j] + (1 - w_hi) * hi2))
        c1 = low if c1 is None else c1.min(low)
        C2 = up if C2 is None else C2.max(up)
    if not (c1 > 0):
        return c1, C2, arb(0)
    return c1, C2, lo(c1 / C2)


# ------------------------------------------------------------------ graded phi-mesh (same interface as GGrid)
class GGridGraded:
    """Enclosures of g on M pieces of [0, pi/2] with nodes phi_k = (pi/2)(k/M)^p (graded towards phi = 0,
    where g has the non-smooth term sin^n(phi) ~ phi^n).  Same interface as kernel_common.GGrid, but the
    piece lengths dphi_k differ.  Validity: g is monotone in phi on [0, pi/2] for every n > 0, so on a piece
    g lies in the hull of its endpoint values; for F monotone/unimodal in g the piece integral lies in
    dphi_k * [min F, max F] over that hull."""

    def __init__(self, N, M, p=2):
        self.N, self.M = N, M
        m = N / 2
        nodes = [PI / 2 * (arb(k) / M) ** p for k in range(M + 1)]
        nodes[0] = arb(0)
        nodes[M] = PI / 2
        gk = []
        for k in range(M + 1):
            if k == 0:
                gk.append(arb(1))
            elif k == M:
                gk.append(m)
            else:
                ph = nodes[k]
                c = ph.cos() ** 2
                L = 2 * ph.sin().log()
                gk.append(-((m * L).expm1()) / c)
        self.gk = gk
        self.a = [lo(gk[k].union(gk[k + 1])) for k in range(M)]
        self.b = [hi(gk[k].union(gk[k + 1])) for k in range(M)]
        # piece lengths: exact upper bounds suffice for nonnegative integrands only if used consistently;
        # use the enclosure of each length (nodes are balls), and take lo/hi as needed.
        self.dph = [nodes[k + 1] - nodes[k] for k in range(M)]
        self.dphi_lo = [lo(d).max(arb(0)) for d in self.dph]
        self.dphi_hi = [hi(d) for d in self.dph]

    def _sum(self, vals_lo, vals_hi):
        slo = sum((self.dphi_lo[k] * vals_lo[k] if vals_lo[k] >= 0 else self.dphi_hi[k] * vals_lo[k]
                   for k in range(self.M)), arb(0))
        shi = sum((self.dphi_hi[k] * vals_hi[k] for k in range(self.M)), arb(0))
        return ball(lo(slo), hi(shi))

    def int_increasing(self, F):
        return self._sum([lo(F(x)) for x in self.a], [hi(F(x)) for x in self.b])

    def int_decreasing(self, F):
        return self._sum([lo(F(x)) for x in self.b], [hi(F(x)) for x in self.a])

    def int_unimodal(self, F, peak):
        Fpk = F(peak) if peak is not None else None
        vl, vh = [], []
        for x, y in zip(self.a, self.b):
            fx, fy = F(x), F(y)
            vl.append(lo(fx.min(fy)))
            top = fx.max(fy)
            if peak is not None and ball(x, y).overlaps(peak):
                top = top.max(Fpk)
            vh.append(hi(top))
        return self._sum(vl, vh)


# ------------------------------------------------------------------ control-variate enclosures (sharper tails)
# Exact anchors: G1 = int g (closed form, G1_mono) and GM = int g^(-1/2) (fine-mesh enclosure).
#   small lambda:  A = G1 - int hA(g),  hA(g) = g - 2g/(u(1+u)) >= 0, increasing in g  (hA' = 1 - u^-3);
#                  T = Theta_lam = G1 - int hC(g),  hC(g) = g - g(1+lam g)^(-3/2) >= 0, increasing in g;
#   large lambda (tau = 1/lam):
#                  I = lam^(-1/2) [GM - int hI(g)],  hI(g) = g^(-1/2) - (g+tau)^(-1/2) >= 0, decreasing in g;
#                  T = lam^(-3/2) [GM - int hT(g)],  hT(g) = g^(-1/2) - g (g+tau)^(-3/2) >= 0, decreasing in g.
# The remainders are O(lam g^2) resp. O(tau/g^(3/2)), so their piece-sum errors are relatively small.

def _hA(lam):
    def f(gm):
        u = (1 + lam * gm).sqrt()
        return gm - 2 * gm / (u * (1 + u))
    return f


def _hC(lam):
    def f(gm):
        w = 1 + lam * gm
        return gm - gm / (w * w.sqrt())
    return f


def _hI(tau):
    def f(gm):
        return gm.rsqrt() - (gm + tau).rsqrt()
    return f


def _hT(tau):
    def f(gm):
        v = gm + tau
        return gm.rsqrt() - gm / (v * v.sqrt())
    return f


def _meet_all(xs):
    r = xs[0]
    for x in xs[1:]:
        if not x.is_finite():
            continue
        if not r.is_finite():
            r = x
            continue
        m = safe_meet(r, x)
        if m is None:
            return None                              # disjoint valid enclosures would signal a bug
        r = m
    return r


def integrals_cv(grid, lam, G1N, GMN, need_A=True, need_I=True):
    """Each quantity is enclosed both directly (kernel_common.integrals) and by the control variate,
    and the enclosures are intersected (all are rigorous; the better one wins)."""
    out = {}
    lamf = float(lam.mid())                          # step selection only
    direct = integrals(grid, lam, need_A=need_A, need_I=need_I)
    tau = 1 / lam
    if need_A:
        out['A'] = _meet_all([direct['A'], G1N - grid.int_increasing(_hA(lam))])
    if need_I:
        out['I'] = _meet_all([direct['I'], lam.rsqrt() * (GMN - grid.int_decreasing(_hI(tau)))])
    Ts = [direct['T'], G1N - grid.int_increasing(_hC(lam))]
    if lamf >= 0.25:
        Ts.append(lam ** fmpq(-3, 2) * (GMN - grid.int_decreasing(_hT(tau))))
    out['T'] = _meet_all(Ts)
    if any(v is None for v in out.values()):
        return None
    return out


def point_data_cv(grid, LAM, G1N, GMN):
    pts = []
    for lam in LAM:
        lamf = float(lam.mid())
        d = integrals_cv(grid, lam, G1N, GMN, need_A=lamf <= 4.0, need_I=lamf >= 0.25)
        if d is None:
            return None
        th = None
        if 'A' in d:
            th = lam * d['A']
        if 'I' in d:
            t2 = PI - 2 * d['I']
            th = t2 if th is None else safe_meet(th, t2)
        if th is None or not th.overlaps(ball(0, PI)):
            return None
        d['Th'] = th.intersection(ball(0, PI))
        d['C'] = (1 + lam) ** fmpq(3, 2) * d['T']
        d['lam'] = lam
        pts.append(d)
    return pts


def GM_fine(N, Mf=4096, p=2):
    """Enclosure of G_{-1/2} = int g^(-1/2) for all n in N on a fine graded mesh."""
    return GGridGraded(N, Mf, p).int_decreasing(lambda gm: gm.rsqrt())


def rho2_boxes_cv(N, S, M, LAM, p=2, Mf=4096, expo_shift=None):
    grid = GGridGraded(N, M, p) if p > 1 else GGrid(N, M)
    G1N = G1_mono(N)
    GMN = GM_fine(N, Mf, p)
    pts = point_data_cv(grid, LAM, G1N, GMN)
    if pts is None:
        return None
    return rho2_boxes(N, S, grid, LAM, expo_shift=expo_shift, pts=pts, GM_override=GMN)


# ------------------------------------------------------------------ periodised reference P_s (ISV's 2D reference)
# P_s(theta) = sum_k |theta + 2 pi k|^(-1-2s) is the kernel of (-Delta)^s on S^1: P_s = int h_t c t^(-1-s) dt
# (periodised Gaussian heat kernel), so ISV Prop. 9.3 / Cor. 9.10 give Lambda_{P_s} >= 2^(1+s) (d = 2).
# For theta in [0, pi]:  P_s = theta^(-E1) (1 + theta^E1 Z(theta)),  E1 = 1 + 2s,
#   Z(theta) = (2 pi)^(-E1) [zeta(E1, 1 + theta/(2 pi)) + zeta(E1, 1 - theta/(2 pi))]  (Hurwitz zeta),
# Z is increasing on [0, pi] (even convex function of theta/(2 pi) on [-1/2, 1/2]), P_s is decreasing on (0, pi].
#   F := R_s/P_s = 2^E1 sinc(theta/2)^(-E1) / (1 + theta^E1 Z(theta)),   rho_P = b/P_s = rho2 * F.

def Zper(theta, S):
    E1 = 1 + 2 * S
    x = theta / (2 * PI)
    return (2 * PI) ** (-E1) * (E1.zeta(1 + x) + E1.zeta(1 - x))


def periodic_boxes(boxes, S):
    if boxes is None:
        return None
    E1 = 1 + 2 * S
    out = []
    for th, r in boxes:
        if r is None:
            out.append((th, None))
            continue
        a, b = lo(th).max(arb(0)), hi(th).min(hi(PI))
        sinc_b = ball(lo((b / 2).sinc()), hi((a / 2).sinc()))
        den_lo = arb(1) if not (a > 0) else lo(1 + a ** E1 * Zper(a, S))
        den_hi = hi(1 + b ** E1 * Zper(b, S))
        F = 2 ** E1 * sinc_b ** (-E1) / ball(den_lo, den_hi)
        out.append((th, r * F))
    return out


def periodic_weight(a, b, S):
    """w = P(theta)/(P(theta) + P(pi - theta)) = 1/(1 + Q),  Q = theta^E1 P(pi-theta)/(1 + theta^E1 Z(theta)).
    Q = P(pi - theta)/P(theta) is non-decreasing and w is non-increasing in theta on (0, pi/2 + small)."""
    E1 = 1 + 2 * S

    def Q(t):
        Ppartner = (PI - t) ** (-E1) + Zper(PI - t, S)
        return t ** E1 * Ppartner / (1 + t ** E1 * Zper(t, S))
    w_lo = lo(1 / (1 + Q(b)))
    w_hi = arb(1) if not (a > 0) else hi(1 / (1 + Q(a)))
    return w_lo.max(arb(0)), w_hi.min(arb(1))
