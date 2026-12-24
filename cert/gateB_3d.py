"""Gate B: rigorous certificate (python-flint arb) that the 3D inverse-power-law kernels with force
exponent q in [2, 7/3] satisfy the hypothesis |gamma| <= 2 sqrt(Lambda_b) of ISV Theorem 1.2.

Chain (PROOFS.md):
  * Lemma S + ISV Prop. 9.3:  Lambda_{R_s} >= 3 Phi(11)/Phi(6) =: Lambda_R(s),
      Phi(mu) = R(1/2 + sqrt(mu + 1/4)) - R(1),  R(z) = Gamma(z+s)/Gamma(z-s),  R_s = sin(theta/2)^(-2-2s);
  * ISV Prop. 2.5 with the pointwise bounds c1 <= b_col/R_s <= C2 (all theta in (0, pi]);
  * so Lambda_b >= (c1/C2) Lambda_R(s), and the hypothesis holds if (c1/C2) Lambda_R >= gamma^2/4,
    gamma = 1 - 4s, s = 1/(q-1).
Every condition is printed as a PASS/FAIL line; there are no assert statements.
Usage: python -I gateB_3d.py [M] [steps_per_octave]   (defaults M=256, 64; reference output expected/gateB_3d.out)
"""
import sys, time
from flint import arb, ctx, fmpq, fmpz
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from kernel_common import (ball, lo, hi, GGrid, integrals, G1, Gm12, PI)

ctx.prec = 96
M = int(sys.argv[1]) if len(sys.argv) > 1 else 256
SPO = int(sys.argv[2]) if len(sys.argv) > 2 else 64      # lambda grid points per octave
J0, J1 = -12 * SPO, 14 * SPO                               # lambda from 2^-12 to 2^14
T_START = time.time()
FAILS = []


def line(tag, ok, extra=""):
    if not ok:
        FAILS.append(tag)
    print(f"{'PASS' if ok else 'FAIL'} {tag} {extra}", flush=True)


def down(x, k=5):
    """decimal string <= every point of the arb ball x (k digits)"""
    if not x.is_finite():
        return "-inf"
    v = (lo(x) * 10 ** k).floor().unique_fmpz()
    return _dec(v, k)


def up(x, k=5):
    if not x.is_finite():
        return "+inf"
    v = (hi(x) * 10 ** k).ceil().unique_fmpz()
    return _dec(v, k)


def _dec(v, k):
    v = int(v)
    sgn = '-' if v < 0 else ''
    v = abs(v)
    return f"{sgn}{v // 10**k}.{v % 10**k:0{k}d}"


# ---------------------------------------------------------------- B1: Lambda_R(s) in 3D
def R(z, s):
    return (z + s).gamma() * (z - s).rgamma()


Z11 = (1 + arb(45).sqrt()) / 2          # z(11) = 1/2 + sqrt(11 + 1/4)
Z6, Z0 = arb(3), arb(1)                 # z(6) = 3, z(0) = 1


def LambdaR3(s):
    return 3 * (R(Z11, s) - R(Z0, s)) / (R(Z6, s) - R(Z0, s))


def LambdaR3_min(slo, shi, parts=8):
    """lower bound of Lambda_R over s in [slo, shi] (fmpq endpoints)"""
    best = None
    for i in range(parts):
        a = slo + (shi - slo) * fmpq(i, parts)
        b = slo + (shi - slo) * fmpq(i + 1, parts)
        v = lo(LambdaR3(ball(a, b)))
        best = v if best is None else best.min(v)
    return lo(best)


print("== B1: Arb lower bounds for Lambda_R(s) = 3[R(z11)-R(1)]/[R(3)-R(1)], s in [3/4, 1] ==")
for sq in (fmpq(3, 4), fmpq(4, 5), fmpq(9, 10), fmpq(99, 100), fmpq(1)):
    v = LambdaR3(arb(sq))
    print(f"   Lambda_R({sq}) in [{down(v, 6)}, {up(v, 6)}]")
mins = []
NB = 400
for i in range(NB):
    a, b = fmpq(3, 4) + fmpq(i, 4 * NB), fmpq(3, 4) + fmpq(i + 1, 4 * NB)
    mins.append((a, b, LambdaR3_min(a, b, parts=2)))
glob = mins[0]
for m in mins[1:]:                      # exact minimum of the exact lower endpoints (no float selection)
    if m[2] < glob[2]:
        glob = m
line(f"B1 Lambda_R(s) >= {down(glob[2], 5)} on all of [3/4, 1]: exact minimum of the 400 box lower bounds",
     all(m[2] >= glob[2] for m in mins) and glob[2] >= arb(fmpq(24, 5)),
     f"attained on s in [{glob[0]}, {glob[1]}]; also >= 4.8")
line("B1 limit s=1: Phi(mu) = mu, Lambda_R(1) = 11/2", LambdaR3(arb(1)).overlaps(arb(fmpq(11, 2))),
     f"Lambda_R(1) = {LambdaR3(arb(1)).str(10)}")

# ---------------------------------------------------------------- positive controls on b_col
print("== Positive controls ==")
# Reference decimals: ISV's App. A.1 small-angle formula (1/(q-1)) (sqrt(pi) Gamma(q/2)/Gamma(q/2-1/2))^(2s),
# evaluated independently in double precision (ISV print the formula, not these values).
for qq, ref in ((fmpq(9, 4), '1.019463'), (fmpq(201, 100), '1.003701')):
    n = arb(qq - 1)
    s = 1 / n
    lim = s * G1(n) ** (2 * s)        # lim_{theta->0} b_col theta^(2+2s) = s (int g)^(2s)
    pr = arb(ref) + arb(0, fmpq(5, 10**7))
    line(f"PC small-angle constant q={qq} vs ISV App. A.1 formula, double-precision value {ref}", lim.overlaps(pr),
         f"Arb: {lim.str(10)}")

gr = GGrid(arb(fmpq(5, 4)), 64)
# int g dphi by piece sums (g increasing function of itself) vs closed form sqrt(pi)Gamma((n+1)/2)/Gamma(n/2)
sg = ball(lo(gr.dphi * sum(gr.a, arb(0))), hi(gr.dphi * sum(gr.b, arb(0))))
line("PC int_0^{pi/2} g = sqrt(pi) Gamma((n+1)/2)/Gamma(n/2) at n=5/4 (piece sums, M=64)",
     sg.overlaps(G1(arb(fmpq(5, 4)))), f"pieces [{down(sg)}, {up(sg)}], closed {G1(arb(fmpq(5, 4))).str(10)}")

# ---------------------------------------------------------------- B2: rho enclosures
LAM = [arb(2.0 ** (j / SPO)) for j in range(J0, J1 + 1)]   # exact binary64 grid values (not exactly 2^(j/SPO))
line("B2 lambda grid: nodes exact, positive and strictly increasing; ends exactly 2^-12 and 2^14",
     all(x.rad() == 0 for x in LAM) and LAM[0] > 0 and all(LAM[i] < LAM[i + 1] for i in range(len(LAM) - 1))
     and LAM[0] == arb(fmpq(1, 4096)) and LAM[-1] == arb(16384), f"{len(LAM)} nodes")


def safe_meet(x, y):
    if x.overlaps(y):
        return x.intersection(y)
    return None


def rho_boxes(N, S, grid, expo_shift=None):
    """Enclosures of rho = b_col * sin(theta/2)^(2+2s) over lambda-boxes covering [0, inf].
    expo_shift (negative control): multiply by sin(theta/2)^expo_shift."""
    G1N = G1(N)
    GM = Gm12(grid)
    pts = []
    for lam in LAM:
        lamf = float(lam.mid())
        d = integrals(grid, lam, need_A=lamf <= 4.0, need_I=lamf >= 0.25)
        th = None
        if 'A' in d:
            th = lam * d['A']
        if 'I' in d:
            t2 = PI - 2 * d['I']
            th = t2 if th is None else safe_meet(th, t2)
        if th is None:
            return None
        d['Th'] = th
        d['C'] = (1 + lam) ** fmpq(3, 2) * d['T']
        if 'I' in d:
            d['B'] = (1 + lam).sqrt() * d['I']
        d['lam'] = lam
        pts.append(d)
    out = []
    half = fmpq(1, 2)
    E1 = 1 + 2 * S
    # ---- small-lambda form: rho = (s/2)(A/2)^(1+2s) sinc(Th/2)^(1+2s) (1+lam)^(2s-1/2)(1+lam n/2)/(cos(Th/2) C)
    def small(lam_a, lam_b, A_a, A_b, Th_a_lo, Th_b_hi, C_a_lo, C_b_hi):
        Th_a_lo = Th_a_lo.max(arb(0))                     # true Theta lies in [0, pi]
        Th_b_hi = Th_b_hi.min(PI)
        Abox = ball(lo(A_b), hi(A_a))
        sinc_box = ball(lo((Th_b_hi / 2).sinc()), hi((Th_a_lo / 2).sinc()))
        cos_box = ball(lo((Th_b_hi / 2).cos()), hi((Th_a_lo / 2).cos()))
        Cbox = ball(C_a_lo, C_b_hi)
        L = ball(lam_a, lam_b)
        E = (1 + L) ** (2 * S - half) * (1 + L * N / 2)
        return (S / 2) * (Abox / 2) ** E1 * sinc_box ** E1 * E / (cos_box * Cbox)
    # ---- large-lambda form: rho = (s/2)(1+1/lam)^(2s)(1/lam + n/2) cos(I)^(1+2s)/(B C sinc(I))
    def large(t_lo, t_hi, I_a_hi, I_b_lo, B_a_lo, B_b_hi, C_a_lo, C_b_hi):
        I_b_lo = I_b_lo.max(arb(0))                       # true I lies in [0, pi/2]
        I_a_hi = I_a_hi.min(PI / 2)
        Tb = ball(t_lo, t_hi)
        Et = (1 + Tb) ** (2 * S) * (Tb + N / 2)
        sincI = ball(lo(I_a_hi.sinc()), hi(I_b_lo.sinc()))
        cosI = ball(lo(I_a_hi.cos()), hi(I_b_lo.cos()))
        return (S / 2) * Et * cosI ** E1 / (ball(B_a_lo, B_b_hi) * ball(C_a_lo, C_b_hi) * sincI)
    def shift_factor(th_lo, th_hi):
        if expo_shift is None:
            return arb(1)
        if not (th_lo > 0):
            return None                                   # unbounded factor
        sl, su = (th_lo / 2).sin(), (th_hi / 2).sin()
        return ball(lo(su ** expo_shift), hi(sl ** expo_shift))
    # tail box [0, lam_0]
    p0 = pts[0]
    r = small(arb(0), p0['lam'], G1N, p0['A'], arb(0), hi(p0['Th']), lo(G1N), hi(p0['C']))
    f = shift_factor(arb(0), hi(p0['Th']))
    out.append(('[0,lam0]', r * f if f is not None else None))
    # interior boxes
    for pa, pb in zip(pts[:-1], pts[1:]):
        lam_a, lam_b = pa['lam'], pb['lam']
        cand = []
        if 'A' in pa and 'A' in pb:
            cand.append(small(lam_a, lam_b, pa['A'], pb['A'], lo(pa['Th']), hi(pb['Th']), lo(pa['C']), hi(pb['C'])))
        if 'I' in pa and 'I' in pb:
            cand.append(large(1 / lam_b, 1 / lam_a, hi(pa['I']), lo(pb['I']), lo(pa['B']), hi(pb['B']),
                              lo(pa['C']), hi(pb['C'])))
        rr = cand[0]
        for c in cand[1:]:
            m = safe_meet(rr, c)
            if m is None:
                return None
            rr = m
        f = shift_factor(lo(pa['Th']), hi(pb['Th']))
        out.append((f'[{float(lam_a.mid()):.6g},{float(lam_b.mid()):.6g}]', rr * f if f is not None else None))
    # tail box [lam_max, inf]
    pz = pts[-1]
    r = large(arb(0), 1 / pz['lam'], hi(pz['I']), arb(0), lo(pz['B']), hi(GM), lo(pz['C']), hi(GM))
    f = shift_factor(lo(pz['Th']), PI)
    out.append(('[lamMax,inf]', r * f if f is not None else None))
    return out


def c1C2(boxes):
    """(c1 lower bound, C2 upper bound, ratio lower bound); unbounded boxes give ratio 0."""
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


# ---- positive control: q = 2 exactly (n = 1, s = 1): rho == 1/16 (Rutherford)
N2 = arb(1)
bx = rho_boxes(N2, arb(1), GGrid(N2, M))
ok = bx is not None and all(r is not None and r.contains(arb(fmpq(1, 16))) for _, r in bx)
c1_q2, C2_q2, rt = c1C2(bx)
line("PC q=2 (Rutherford): every box enclosure contains 1/16", ok,
     f"c1 >= {down(c1_q2)}, C2 <= {up(C2_q2)}, certified c1/C2 >= {down(rt)}")

# ---------------------------------------------------------------- B3: q-box certificate
print(f"== B2/B3: q-boxes covering [2, 7/3]; M = {M} phi-pieces, {SPO} lambda points per octave ==")
NQ = 32
summary = []
for k in range(NQ):
    t0 = time.time()
    qa, qb = 2 + fmpq(k, 3 * NQ), 2 + fmpq(k + 1, 3 * NQ)
    na, nb = qa - 1, qb - 1
    N = ball(na, nb)
    S = ball(1 / nb, 1 / na)
    grid = GGrid(N, M)
    boxes = rho_boxes(N, S, grid)
    c1, C2, ratio = c1C2(boxes)
    LR = LambdaR3_min(1 / nb, 1 / na, parts=4)
    need = hi((4 * S - 1) ** 2 / 4)                       # gamma^2/4, gamma = 1 - 4s
    prod = lo(ratio * LR)
    ok = prod >= need
    summary.append((qa, qb, c1, C2, ratio, LR, need, prod))
    line(f"B3 q in [{qa}, {qb}]: (c1/C2)*Lambda_R >= gamma^2/4", ok,
         f"c1>={down(c1)} C2<={up(C2)} c1/C2>={down(ratio, 4)} Lambda_R>={down(LR, 4)} "
         f"product>={down(prod, 4)} gamma^2/4<={up(need, 4)} needed c1/C2<={up(need / LR, 4)}")
    print(f"TIME qbox {k} {time.time() - t0:.1f}s", flush=True)

rmin = min(summary, key=lambda t: float(t[4].mid()))
print(f"SUMMARY min certified c1/C2 over q in [2,7/3]: {down(rmin[4], 4)} (q-box [{rmin[0]}, {rmin[1]}])")
print(f"SUMMARY Lambda_R lower bounds over q-boxes: from {down(min(t[5] for t in summary), 4)} "
      f"to {down(max(t[5] for t in summary), 4)}")
print(f"SUMMARY max needed c1/C2 = gamma^2/(4 Lambda_R): {up(max(t[6] / t[5] for t in summary), 4)}")

# ---------------------------------------------------------------- B4: robustness in the constant Lambda_local
# ISV Thm 9.4 uses Ji's Lambda_local = d + 3 - 1/(d-1) = 11/2; ISV line 1626 records the earlier value 4.73 of
# Guillen-Silvestre [17] in 3D.  Re-check every q-box with 2*Lambda_local = 473/50 instead of 11.
print("== B4: robustness: Lambda_local = 4.73 (Guillen-Silvestre, ISV line 1626) instead of 11/2 ==")
Z946 = arb(1) / 2 + (arb(fmpq(473, 50)) + arb(fmpq(1, 4))).sqrt()      # z(9.46)


def LambdaGS(s):
    return 3 * (R(Z946, s) - R(Z0, s)) / (R(Z6, s) - R(Z0, s))


b4_ok, b4_min, b4_lmin = True, None, None
for (qa, qb, c1, C2, ratio, LR, need, prod) in summary:
    na, nb = qa - 1, qb - 1
    LG = None
    for i in range(4):
        a = 1 / nb + (1 / na - 1 / nb) * fmpq(i, 4)
        b = 1 / nb + (1 / na - 1 / nb) * fmpq(i + 1, 4)
        v = lo(LambdaGS(ball(a, b)))
        LG = v if LG is None else LG.min(v)
    pg = lo(ratio * LG)
    b4_ok = b4_ok and (pg >= need)
    b4_min = (pg - need) if b4_min is None else b4_min.min(pg - need)
    b4_lmin = LG if b4_lmin is None else b4_lmin.min(LG)
line("B4 with Lambda_local = 4.73: (c1/C2) * 3 Phi(9.46)/Phi(6) >= gamma^2/4 on all 32 q-boxes", b4_ok,
     f"min Lambda lower bound {down(b4_lmin, 4)}; min margin product - gamma^2/4 >= {down(b4_min, 4)}")

# ---------------------------------------------------------------- negative controls (each must FAIL)
print("== Negative controls (each must be detected as a failure) ==")
# NC1: generic bound Lambda_b >= d - 2 = 1 instead of Lambda_R
nc1 = [lo(t[4]) >= t[6] for t in summary]
line("NEGCTRL-detected NC1 generic Lambda=1 fails on every q-box", not any(nc1),
     f"({sum(nc1)} boxes would pass)")
# NC2: wrong reference exponent sin(theta/2)^(-2-2s') with s' = s - 1/20 (ratio must be 0)
for k in (0, NQ - 1):
    qa, qb = 2 + fmpq(k, 3 * NQ), 2 + fmpq(k + 1, 3 * NQ)
    N = ball(qa - 1, qb - 1)
    S = ball(1 / (qb - 1), 1 / (qa - 1))
    b2 = rho_boxes(N, S, GGrid(N, M), expo_shift=arb(fmpq(-1, 10)))
    _, _, rr = c1C2(b2)
    LR = LambdaR3_min(1 / (qb - 1), 1 / (qa - 1), parts=4)
    passes = lo(rr * LR) >= hi((4 * S - 1) ** 2 / 4)
    line(f"NEGCTRL-detected NC2 perturbed exponent s-1/20, q in [{qa},{qb}]", not passes,
         f"certified ratio {down(rr, 4)}")
# NC3: demand more than the true (float) ratio on the boxes containing four sample points (float values computed beforehand)
for qpt, fl in ((fmpq(201, 100), '0.9903'), (fmpq(21, 10), '0.9260'), (fmpq(9, 4), '0.8790'), (fmpq(7, 3), '0.8727')):
    for t in summary:
        if t[0] <= qpt <= t[1]:
            passes = t[4] >= arb(fl) + arb('0.005')
            line(f"NEGCTRL-detected NC3 demand c1/C2 >= float({qpt})+0.005 = {fl}+0.005", not passes,
                 f"certified {down(t[4], 4)} <= float value {fl}")
            break

# NC4: the q = 2 enclosures must be tight enough to refute wrong Rutherford constants
for wrong in (fmpq(1, 15), fmpq(1, 17)):
    claims = bx is not None and all(r is not None and r.contains(arb(wrong)) for _, r in bx)
    line(f"NEGCTRL-detected NC4 q=2 boxes all contain wrong constant {wrong}", not claims,
         f"(true constant 1/16; certified range [{down(c1_q2)}, {up(C2_q2)}])")
# NC5: a false strengthening of B1 (Lambda_R(3/4) = 4.80520... < 4.81) must not be certified
claims = all(m[2] >= arb('4.81') for m in mins)
line("NEGCTRL-detected NC5 Lambda_R >= 4.81 on [3/4, 1] (false: Lambda_R(3/4) < 4.81)", not claims,
     f"Lambda_R(3/4) <= {up(LambdaR3(arb(fmpq(3, 4))), 6)} certified")

print(f"TIME total {time.time() - T_START:.1f}s")
print("OVERALL gateB_3d:", "PASS" if not FAILS else f"FAIL ({len(FAILS)} failing lines)")
sys.exit(0 if not FAILS else 1)
