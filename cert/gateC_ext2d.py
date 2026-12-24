"""Gate C extension: the 2D condition |gamma| <= 2 sqrt(Lambda_b) for EVERY q >= 901, uniformly in q.

Notation (PROOFS.md Part B and Part E): n = q - 1 >= N0 = 900, t = 1/n = 2s, gamma = (n-2)/n = 1 - 2t,
  g_n(phi) = (1 - sin^n phi)/cos^2 phi,   G(phi) = sec^2 phi,   1 <= g_n <= min(G, n/2),
  g_n is increasing in phi and in n, so g_{N0} <= g_n <= G for every n >= N0,
  I = int_0^{pi/2} (1 + lam g)^(-1/2) dphi,  Theta = pi - 2 I,  Theta_lam = int_0^{pi/2} g (1 + lam g)^(-3/2) dphi,
  b(Theta(lam)) = (1+lam)^(-3/2+t) lam^(-t) (t/lam + 1/2) / Theta_lam      (lam in (0, inf) <-> theta in (0, pi)).
Reference: t P_s, P_s(theta) = sum_k |theta + 2 pi k|^(-1-t), with Lambda_{P_s} >= 2^(1+s) >= 2 (ISV Cor. 9.10).
Symmetrised ratio r(theta) = (b(theta) + b(pi-theta)) / (t P_s(theta) + t P_s(pi-theta)), theta in (0, pi/2].
If c1 <= r <= C2 then Lambda_b >= (c1/C2) Lambda_{P_s} (ISV Prop. 2.5), and gamma^2/4 < 1/4, so
c1/C2 >= 1/8 gives |gamma| < 2 sqrt(Lambda_b) (ISV Thm 1.2).  One certificate covers all n >= N0.

Region G (lam <= LS = 1/16): analytic bounds of PROOFS.md Part E (Lemmas E1-E4); their constants are
evaluated below in interval arithmetic.  Region H (lam >= LS): enclosures valid for all n >= N0 at once,
from the hull g_{N0} <= g_n <= G on a phi-mesh graded towards pi/2 (where the boundary layer of width
n^(-1/2) sits).  Binary64 is used only to build the lambda grid (nodes checked exactly); no bound uses it.
Usage: python -I -O gateC_ext2d.py [M]  (M = number of phi-pieces, default 3000)
"""
import sys
import time

from flint import arb, ctx, fmpq

ctx.prec = 128
PI = arb.pi()
N0 = 900
T0 = fmpq(1, N0)
TB = arb(0).union(arb(T0))            # t in [0, 1/N0]: contains t = 1/n for every n >= N0
LS = fmpq(1, 16)                      # lambda_*: region G is lam <= LS, region H is lam >= LS
X0 = fmpq(5, 2)                       # splitting level in Lemma E3
SPO = 32                              # lambda points per octave in region H
OCT_LO, OCT_HI = -4, 24               # region-H grid from 2^-4 = LS to 2^24, then an analytic tail
M = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
T_START = time.time()
FAILS = []


def line(tag, ok, extra=""):
    if not ok:
        FAILS.append(tag)
    print(f"{'PASS' if ok else 'FAIL'} {tag} {extra}", flush=True)


def lo(x):
    return arb(x).lower()


def hi(x):
    return arb(x).upper()


def ball(a, b):
    return arb(a).union(arb(b))


def _dec(v, k):
    v = int(v)
    sgn = '-' if v < 0 else ''
    v = abs(v)
    return f"{sgn}{v // 10**k}.{v % 10**k:0{k}d}"


def down(x, k=4):
    if x is None or not arb(x).is_finite():
        return "-inf"
    return _dec((lo(x) * 10 ** k).floor().unique_fmpz(), k)


def up(x, k=4):
    if x is None or not arb(x).is_finite():
        return "+inf"
    return _dec((hi(x) * 10 ** k).ceil().unique_fmpz(), k)


print(f"== C8: q >= 901 uniformly (n >= {N0}); reference P_s; M = {M} phi-pieces graded towards pi/2, "
      f"{SPO} lambda points per octave on [2^{OCT_LO}, 2^{OCT_HI}] ==", flush=True)

# ------------------------------------------------------------------ lambda grid (region H)
LAM = [arb(2.0 ** (j / SPO)) for j in range(OCT_LO * SPO, OCT_HI * SPO + 1)]   # exact binary64 values
line("C8.0 lambda grid: nodes exact, positive, strictly increasing; ends exactly 1/16 and 2^24",
     all(x.rad() == 0 for x in LAM) and LAM[0] > 0 and all(LAM[i] < LAM[i + 1] for i in range(len(LAM) - 1))
     and LAM[0] == arb(LS) and LAM[-1] == arb(2 ** 24), f"{len(LAM)} nodes")

# ------------------------------------------------------------------ phi-mesh graded towards pi/2
# nodes phi_k = (pi/2)(1 - (1 - k/M)^2); on [phi_k, phi_{k+1}] every g_n (n >= N0) lies in
# [g_{N0}(phi_k), G(phi_{k+1})] because g_{N0} <= g_n <= G and both bounds increase in phi.
NODES = [PI / 2 * (1 - (1 - arb(fmpq(k, M))) ** 2) for k in range(M + 1)]
NODES[0], NODES[M] = arb(0), PI / 2
LEN_HI = [hi(NODES[k + 1] - NODES[k]) for k in range(M)]
LEN_LO = [lo(NODES[k + 1] - NODES[k]) for k in range(M)]   # positivity of the pieces is checked on these
MIN_LEN = LEN_LO[0]
for L_ in LEN_LO[1:]:
    MIN_LEN = MIN_LEN.min(L_)
GN_LO = []                                    # lower bounds of g_{N0}(phi_k), k = 0..M-1
for k in range(M):
    if k == 0:
        GN_LO.append(arb(1))                  # g_n(0) = 1
    else:
        ph = NODES[k]
        c2 = ph.cos() ** 2
        GN_LO.append(lo(-((arb(N0) / 2 * (2 * ph.sin().log())).expm1()) / c2))
GS_HI = [hi(1 / NODES[k].cos() ** 2) for k in range(1, M)] + [None]   # upper bounds of G(phi_{k+1}); None = +inf
line("C8.1 phi-mesh: piece lengths positive, g_{N0} lower bounds increasing and >= 1",
     all(L > 0 for L in LEN_LO) and all(GN_LO[k] <= GN_LO[k + 1] for k in range(M - 1)) and GN_LO[0] >= 1,
     f"min piece length >= {down(MIN_LEN, 12)}")


def I_hi(lam):
    """upper bound of I(lam; n) for all n >= N0 (integrand decreasing in g, g_n >= g_{N0} >= g_{N0}(phi_k))"""
    s = arb(0)
    for k in range(M):
        s += LEN_HI[k] * hi((1 + lam * GN_LO[k]).rsqrt())
    return hi(s)


def I_inf(lam):
    """I(lam; infinity) = arcsin((1+lam)^(-1/2)) <= I(lam; n)   (g_n <= sec^2)"""
    return (1 + lam).rsqrt().asin()


def ThL_hi(lam):
    """upper bound of Theta_lam for all n >= N0: f(x) = x (1+lam x)^(-3/2) is increasing for x <= 2/lam and
    decreasing after; on piece k it is bounded by f at the clipped peak over [g_{N0}(phi_k), G(phi_{k+1})]."""
    xs = 2 / lam
    fpk = hi(xs * (1 + lam * xs) ** fmpq(-3, 2))            # global maximum of f
    s = arb(0)
    for k in range(M):
        p, q = GN_LO[k], GS_HI[k]
        if q is not None and q < xs:
            v = hi(q * (1 + lam * q) ** fmpq(-3, 2))
        elif p > xs:
            v = hi(p * (1 + lam * p) ** fmpq(-3, 2))
        else:
            v = fpk
        s += LEN_HI[k] * v
    return hi(s)


def ThL_inf(lam):
    return 1 / ((1 + lam) * lam.sqrt())


def ThL_lo(lam):
    """Lemma E1: Theta_lam(lam; n) >= Theta_lam(lam; inf) - lam^(-3/2)/(n+1) >= ... - lam^(-3/2)/(N0+1)"""
    return lo(ThL_inf(lam) - lam ** fmpq(-3, 2) / (N0 + 1))


def bnum(lam):
    """(1+lam)^(-3/2+t) lam^(-t) (t/lam + 1/2) = (1+lam)^(-3/2) (1+1/lam)^t (t/lam + 1/2): positive and
    decreasing in lam for every t in [0, 1/N0] (written with (1+1/lam)^t to keep the t-dependence together)"""
    return (1 + lam) ** fmpq(-3, 2) * (1 + 1 / lam) ** TB * (TB / lam + fmpq(1, 2))


def Wfac(lam):
    """(lam/(1+lam))^(3/2), increasing in lam"""
    return (lam / (1 + lam)) ** fmpq(3, 2)


# ------------------------------------------------------------------ region H boxes
t1 = time.time()
GM_HI = arb(0)
for k in range(M):
    GM_HI += LEN_HI[k] * hi(GN_LO[k].rsqrt())
GM_HI = hi(GM_HI)                         # upper bound of G_{-1/2}(n) = int g_n^(-1/2) for all n >= N0
IH = [I_hi(l) for l in LAM]
TLH = [ThL_hi(l) for l in LAM]
TLL = [ThL_lo(l) for l in LAM]
line("C8.2 region H: Theta_lam lower bounds positive at every node", all(x > 0 for x in TLL), "")
# Two monotone factorisations of b over a lambda-box [la, lb], intersected (both rigorous):
#  (i)  b = bnum(lam) / Theta_lam, bnum decreasing, Theta_lam decreasing in lam;
#  (ii) b = (1/2) W(lam) (1+1/lam)^t (1+2t/lam) / V(lam), W = (lam/(1+lam))^(3/2) increasing,
#       V = lam^(3/2) Theta_lam = int g (1/lam + g)^(-3/2) increasing in lam  ((i) is tight for small lam, (ii) for large).
VLO = [lo(LAM[j] ** fmpq(3, 2) * TLL[j]) for j in range(len(LAM))]
VHI = [hi(LAM[j] ** fmpq(3, 2) * TLH[j]) for j in range(len(LAM))]
BOX = []                                  # (theta_lo, theta_hi, b_lo, b_hi), lambda increasing
for j in range(len(LAM) - 1):
    la, lb = LAM[j], LAM[j + 1]
    th_lo = lo(PI - 2 * IH[j])
    th_hi = hi(PI - 2 * I_inf(lb))
    b_lo = lo(bnum(lb) / TLH[j]).max(lo(Wfac(la) / (2 * VHI[j + 1])))
    b_hi = hi(bnum(la) / TLL[j + 1]).min(hi(Wfac(lb) * (1 + 1 / la) ** arb(T0) * (1 + 2 * arb(T0) / la)
                                             / (2 * VLO[j])))
    BOX.append((th_lo, th_hi, b_lo, b_hi))
LMAX = LAM[-1]                            # analytic tail lam >= LMAX (Lemma E2)
tb_lo = lo(fmpq(1, 2) * (LMAX / (1 + LMAX)) ** fmpq(3, 2) / GM_HI)
tb_hi = hi(fmpq(1, 2) * (1 + 1 / LMAX) ** arb(T0) * (1 + 2 * arb(T0) / LMAX) / (1 - (1 + 1 / LMAX) / (N0 + 1)))
BOX.append((lo(PI - 2 * IH[-1]), hi(PI), tb_lo, tb_hi))
line("C8.3 region H: consecutive theta-ranges overlap or touch; first starts below 1/2, last ends at pi",
     all(BOX[k][1] >= BOX[k + 1][0] for k in range(len(BOX) - 1)) and BOX[0][0] < fmpq(1, 2),
     f"{len(BOX)} boxes; theta from {down(BOX[0][0])}; G_(-1/2)(n) <= {up(GM_HI, 6)}; tail b in "
     f"[{down(tb_lo, 5)}, {up(tb_hi, 5)}]")


def box_ok(bx):
    """finite endpoints, theta_lo <= theta_hi and b_lo <= b_hi (ball comparisons: True only when certain)"""
    return all(arb(v).is_finite() for v in bx) and bool(bx[0] <= bx[1]) and bool(bx[2] <= bx[3])


line("C8.3a region H: every box, the tail box included, has finite endpoints, theta_lo <= theta_hi and "
     "b_lo <= b_hi", all(box_ok(bx) for bx in BOX), f"{len(BOX)} boxes")
print(f"TIME region H enclosures {time.time() - t1:.1f}s", flush=True)


# ------------------------------------------------------------------ reference: t P_s via Hurwitz-zeta bounds
# t P_s(theta) = t theta^(-1-t) + (2 pi)^(-1-t) [Z(1 + theta/2pi) + Z(1 - theta/2pi)],  Z(a) = t zeta(1+t, a),
# and a^(-t) <= Z(a) <= a^(-t) + t a^(-1-t)  (integral test), uniformly for t in (0, 1/N0].

def Zb(a):
    return ball(lo(a ** (-TB)), hi(a ** (-TB) + TB * a ** (-1 - TB)))


def Hper(th):
    x = th / (2 * PI)
    return (2 * PI) ** (-1 - TB) * (Zb(1 + x) + Zb(1 - x))


def Dsym(th):
    """D(theta) = t P_s(theta) + t P_s(pi - theta); symmetric, convex, decreasing on (0, pi/2]"""
    return TB * th ** (-1 - TB) + TB * (PI - th) ** (-1 - TB) + Hper(th) + Hper(PI - th)


HP = PI / 2
DMIN = lo(Dsym(HP))                       # minimum of D on (0, pi) (at pi/2)


def partner(P1, P2):
    """hull of b over all boxes whose theta-range meets [P1, P2] (each box: (th_lo, th_hi, b_lo, b_hi))"""
    sel = [bx for bx in BOX if not (bx[1] < lo(P1) or bx[0] > hi(P2))]
    if not sel:
        return None
    blo, bhi = sel[0][2], sel[0][3]
    for bx in sel[1:]:
        blo, bhi = blo.min(bx[2]), bhi.max(bx[3])
    return blo, bhi


# ------------------------------------------------------------------ region H: primary boxes with theta <= pi/2
t1 = time.time()
LH, UH, nprim = None, None, 0
argL = argU = None
for bx in BOX:
    a, b_ = bx[0], bx[1]
    if not (a < hi(HP)):
        continue
    nprim += 1
    Dhi = hi(Dsym(a))
    Dlo = DMIN if not (b_ < lo(HP)) else lo(Dsym(b_))
    pw = partner(PI - (b_.min(hi(HP))), PI - a)
    if pw is None:
        LH = arb(0)
        break
    Lk = lo((bx[2] + pw[0]) / Dhi)
    Uk = hi((bx[3] + pw[1]) / Dlo)
    if LH is None or Lk < LH:
        LH, argL = Lk, (a, b_)
    if UH is None or Uk > UH:
        UH, argU = Uk, (a, b_)
okH = LH is not None and UH is not None and LH > 0 and argL is not None and argU is not None
line("C8.4 region H (lam >= 1/16, all n >= 900): symmetrised ratio bounds", okH,
     f"r in [{down(LH)}, {up(UH)}] over {nprim} primary boxes; min on theta in "
     f"[{down(argL[0]) if okH else '-'}, {up(argL[1]) if okH else '-'}], "
     f"max on theta in [{down(argU[0]) if okH else '-'}, {up(argU[1]) if okH else '-'}]")
if not okH:
    LH, UH = arb(0), arb(1)
print(f"TIME region H ratio {time.time() - t1:.1f}s", flush=True)

# ------------------------------------------------------------------ region G (lam <= 1/16): Lemmas E3, E4
THG = hi(2 * arb(LS).sqrt().atan())       # Theta(LS; n) <= Theta(LS; inf) = 2 arctan sqrt(LS)
TH = ball(0, THG)
Rg = TB * (PI - TH) ** (-1 - TB) + Hper(TH) + Hper(PI - TH)     # R = D - t theta^(-1-t) on [0, THG]
R_lo, R_hi = lo(Rg), hi(Rg)
pw = partner(PI - THG, PI)
bp_lo, bp_hi = pw
A_star = lo((PI - 2 * IH[0]) / arb(LS))   # A(LS) = Theta(LS)/LS, and A is decreasing in lam
line("C8.5 region G inputs: theta <= Theta(1/16) <= 2 arctan(1/4) < pi/2; A(lam) >= A(1/16) >= 1",
     THG < lo(HP) and A_star >= 1, f"Theta(1/16) <= {up(THG)}; A(1/16) >= {down(A_star, 2)}; "
     f"R in [{down(R_lo, 5)}, {up(R_hi, 5)}]; partner b in [{down(bp_lo, 5)}, {up(bp_hi, 5)}]")

LSa = arb(LS)
r_ = lambda x: 2 * (1 + arb(x)) / (1 + (1 + arb(x)).sqrt())     # F_A/F_C <= r(X) on {lam g <= X}
Kt = ((1 + PI / 2) / arb(2).sqrt() * arb(N0).sqrt()) ** arb(T0) * (1 + LSa) ** arb(T0)   # G1^t (1+lam)^t
Q_lo = lo((1 + LSa) ** fmpq(-3, 2))
zs = (LSa / X0).sqrt()
fac = 1 - (1 + LSa) / (2 * arb(X0))
UGa = hi(fmpq(3, 2) * Kt * r_(fmpq(1, 2)))                                   # lam <= t
UGb = hi(Kt * (r_(X0) + 2 * (zs.asin() / zs) * arb(X0).rsqrt() / fac))      # t <= lam <= 1/16
C_lo = lo((1 + LSa) ** fmpq(3, 2) * (ThL_inf(LSa) - LSa ** fmpq(-3, 2) / (N0 + 1)))
b2max = hi(fmpq(1, 2) * arb(N0 + 1) ** arb(T0) / C_lo)
UGp = hi((b2max + bp_hi) / R_lo)
LGp = lo(bp_lo / R_hi)
LG = Q_lo.min(LGp)
UG = UGa.max(UGb).max(UGp)
line("C8.6 region G (lam <= 1/16, all n >= 900): analytic bounds, fac > 0",
     fac > 0 and LG > 0,
     f"r >= min(Q_lo {down(Q_lo)}, b(pi-theta)/R {down(LGp)}) = {down(LG)};  r <= max(1.5 Kt r(1/2) {up(UGa)}, "
     f"Kt(r(5/2) + ...) {up(UGb)}, (b2 + b(pi-theta))/R {up(UGp)}) = {up(UG)};  b2 <= {up(b2max)}, C(1/16) >= {down(C_lo)}")

c1 = LG.min(LH)
C2 = UG.max(UH)
ratio = lo(c1 / C2)
line("C8.7 CLAIM: c1/C2 >= 1/8 for every n >= 900 (q >= 901), hence Lambda_b >= 2 c1/C2 > 1/4 > gamma^2/4",
     ratio >= fmpq(1, 8), f"c1 >= {down(c1)}, C2 <= {up(C2)}, c1/C2 >= {down(ratio)} (needed 1/8 = 0.125, "
     f"margin {down(ratio * 8, 2)}x); Lambda_b >= {down(2 * ratio)}")

# ------------------------------------------------------------------ cross-check with the per-n code of Gate C
# gateC_kernel2d (independent quadrature, phi-mesh graded towards 0) gives enclosures for one exact n; they must
# meet the uniform region-H enclosures at the same lambda.  NEGCTRL: scaled by 1.05 they must not (tightness).
sys.path.insert(0, __file__.rsplit('/', 1)[0])
prec_keep = ctx.prec
from kernel_common import integrals  # noqa: E402
from gateC_kernel2d import GGridGraded  # noqa: E402
ctx.prec = prec_keep
ok_x, neg_x, nchk = True, True, 0
for nn in (900, 4000):
    grid = GGridGraded(arb(nn), 512, 2)
    for lam_q in (fmpq(1, 4), fmpq(1), fmpq(16)):
        lam = arb(lam_q)
        d = integrals(grid, lam, need_A=False, need_I=True)
        th_n = PI - 2 * d['I']
        th_u = ball(lo(PI - 2 * I_hi(lam)), hi(PI - 2 * I_inf(lam)))
        tl_u = ball(ThL_lo(lam), ThL_hi(lam))
        ok_x = ok_x and th_n.overlaps(th_u) and d['T'].overlaps(tl_u)
        neg_x = neg_x and not (d['T'] * fmpq(105, 100)).overlaps(tl_u)
        nchk += 1
line("C8.8 cross-check: per-n enclosures (n = 900, 4000; lam = 1/4, 1, 16) meet the uniform enclosures", ok_x,
     f"{nchk} points")
line("NEGCTRL-detected NC8a per-n Theta_lam scaled by 1.05 misses the uniform enclosure at every check point",
     neg_x, "")

# ------------------------------------------------------------------ negative controls
# NC8b: a kernel with the wrong angular behaviour (b times (theta/pi)^2 in region H) must fail the 1/8 test.
LHm = None
for bx in BOX:
    a, b_ = bx[0], bx[1]
    if not (a < hi(HP)):
        continue
    w_lo = (arb(a) / PI) ** 2
    pw2 = partner(PI - (b_.min(hi(HP))), PI - a)
    Lk = lo((bx[2] * w_lo + pw2[0] * ((PI - b_.min(hi(HP))) / PI) ** 2) / hi(Dsym(a)))
    LHm = Lk if LHm is None else LHm.min(Lk)
line("NEGCTRL-detected NC8b kernel multiplied by (theta/pi)^2: certified c1/C2 falls below 1/8",
     not (lo(LHm.min(LG) / C2) >= fmpq(1, 8)), f"c1/C2 >= {down(lo(LHm.min(LG) / C2))} only")
# NC8c: demand more than the float value of the true ratio (0.7475 at n = 900, -> 0.7071 as n -> inf).
line("NEGCTRL-detected NC8c demand c1/C2 >= 0.71 (above the true value for large n): not certified",
     not (ratio >= arb('0.71')), f"certified {down(ratio)}")
# NC8d: Lemma E3 with X0 too small for lambda_* (fac <= 0) must be refused by the guard.
fac_bad = 1 - (1 + arb(LS)) / (2 * arb(fmpq(1, 2)))
line("NEGCTRL-detected NC8d Lemma E3 guard refuses X0 = 1/2 (1 - (1+lambda_*)/(2 X0) <= 0)",
     not (fac_bad > 0), f"factor {down(fac_bad)}")
# NC8e: one planted box with its theta-range reversed, and one with its b-range reversed, must fail C8.3a.
KM = len(BOX) // 2
e0, e1, e2, e3 = BOX[KM]
BAD_TH = BOX[:KM] + [(e1, e0, e2, e3)] + BOX[KM + 1:]
BAD_B = BOX[:KM] + [(e0, e1, e3, e2)] + BOX[KM + 1:]
line("NEGCTRL-detected NC8e a planted box with theta_lo > theta_hi, or with b_lo > b_hi, is rejected by C8.3a",
     bool(e1 > e0) and bool(e3 > e2) and not all(box_ok(bx) for bx in BAD_TH)
     and not all(box_ok(bx) for bx in BAD_B), f"box {KM} of {len(BOX)}, endpoints swapped")

print(f"TIME total {time.time() - T_START:.1f}s", flush=True)
print("OVERALL " + ("PASS" if not FAILS else "FAIL: " + ", ".join(FAILS)), flush=True)
sys.exit(0 if not FAILS else 1)
