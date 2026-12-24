"""Gate C (2D, q <= 901): rigorous certificate (python-flint arb) that 2D inverse-power-law kernels with
force exponent q satisfy the hypothesis |gamma| <= 2 sqrt(Lambda_b) of ISV Theorem 1.2 on a q-range.

2D data (PROOFS.md Part C): n = q-1, s = 1/(2n), gamma = 1 - 4s = (q-3)/(q-1); b_col = 2s eps^(-1-2s) eps_lam/Theta_lam.
References (both subordinate, so ISV Prop. 9.3 applies; d = 2, Lambda_local = 4):
  * R_s = sin(theta/2)^(-1-2s):            Lambda >= 2 Phi(8)/Phi(4),  Phi(mu) = R(1/2+sqrt mu) - R(1/2);
  * b0 = R_s + kappa R_{1/2} (kappa = 1):   Lambda >= 2 Phi0(8)/Phi0(4), Phi0 = K_s Phi_s + kappa K_{1/2} Phi_{1/2},
    K_{1,s} = 2 sqrt(pi) |Gamma(-s)|/Gamma(1/2+s), K_{1,1/2} = 4 pi, Phi_{1/2}(mu) = sqrt(mu).
Comparison: ISV (1.7)/Prop. 2.5 with symmetrised kernels ("sym"), or the stronger pointwise bound ("unsym").
Every condition is a PASS/FAIL line; boxes at the edge of a mapped range that do not certify are EDGE lines.
No assert statements.   Usage: python -I gateC_2d.py [M] [steps_per_octave]   (defaults 256, 64)
"""
import sys, time
from flint import arb, ctx, fmpq
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from kernel_common import ball, lo, hi, PI
from gateC_kernel2d import (R, Z8, Z4, Z0, LambdaR2, LambdaR2_min, lam_grid, rho2_boxes_cv, c1C2, sym_c1C2,
                            qbox_params, Zper, periodic_boxes, periodic_weight, SYM_CHECK)

ctx.prec = 96
M = int(sys.argv[1]) if len(sys.argv) > 1 else 256
SPO = int(sys.argv[2]) if len(sys.argv) > 2 else 64
LAM = lam_grid(SPO)
T_START = time.time()
FAILS = []


def line(tag, ok, extra=""):
    if not ok:
        FAILS.append(tag)
    print(f"{'PASS' if ok else 'FAIL'} {tag} {extra}", flush=True)


def _dec(v, k):
    v = int(v)
    sgn = '-' if v < 0 else ''
    v = abs(v)
    return f"{sgn}{v // 10**k}.{v % 10**k:0{k}d}"


def down(x, k=4):
    if x is None or not x.is_finite():
        return "-inf"
    return _dec((lo(x) * 10 ** k).floor().unique_fmpz(), k)


def up(x, k=4):
    if x is None or not x.is_finite():
        return "+inf"
    return _dec((hi(x) * 10 ** k).ceil().unique_fmpz(), k)


line("C0 lambda grid: nodes exact, positive and strictly increasing; ends exactly 2^-12 and 2^14",
     all(x.rad() == 0 for x in LAM) and LAM[0] > 0 and all(LAM[i] < LAM[i + 1] for i in range(len(LAM) - 1))
     and LAM[0] == arb(fmpq(1, 4096)) and LAM[-1] == arb(16384), f"{len(LAM)} nodes")


# ------------------------------------------------------------------ Lambda for the references
KAPPA = fmpq(1)
SQ8 = 2 * arb(2).sqrt()


def nu(s):
    """K_{1,1/2}/K_{1,s} = 2 sqrt(pi) Gamma(1/2+s) |1/Gamma(-s)|  (entire in s; -> 0 as s -> 1)."""
    return 2 * PI.sqrt() * (arb(1) / 2 + s).gamma() * abs((-s).rgamma())


def LambdaMix(s, kap=KAPPA):
    v = kap * nu(s)
    return 2 * ((R(Z8, s) - R(Z0, s)) + v * SQ8) / ((R(Z4, s) - R(Z0, s)) + v * 2)


def LambdaMix_min(slo, shi, kap=KAPPA, parts=8):
    best = None
    for i in range(parts):
        a = slo + (shi - slo) * fmpq(i, parts)
        b = slo + (shi - slo) * fmpq(i + 1, parts)
        v = lo(LambdaMix(ball(a, b), kap))
        best = v if best is None else best.min(v)
    return lo(best)


print("== C0: Lambda lower bounds in 2D (d = 2, Lambda_local = 4) ==")
for sq in (fmpq(1, 10), fmpq(1, 4), fmpq(1, 2), fmpq(3, 4), fmpq(9, 10), fmpq(99, 100), fmpq(1)):
    print(f"   s = {sq}: Lambda_R = {LambdaR2(arb(sq)).str(8)}   Lambda_mix(kappa=1) = "
          f"{LambdaMix(arb(sq)).str(8) if sq >= fmpq(1, 2) else 'n/a'}")
line("C0 PC Lambda_R(1/2) = 2 sqrt(2) (Phi(mu) = sqrt(mu) at s = 1/2)",
     LambdaR2(arb(fmpq(1, 2))).overlaps(SQ8), LambdaR2(arb(fmpq(1, 2))).str(10))
line("C0 PC Lambda_R(1) = 4 (Phi(mu) = mu at s = 1)", LambdaR2(arb(1)).overlaps(arb(4)), LambdaR2(arb(1)).str(10))
line("C0 PC Lambda_mix(1) = 4 (K_s -> infinity as s -> 1)", LambdaMix(arb(1)).overlaps(arb(4)),
     LambdaMix(arb(1)).str(10))
line("C0 PC Lambda_mix(1/2) = 2 sqrt(2) (b0 = 2 R_{1/2})", LambdaMix(arb(fmpq(1, 2))).overlaps(SQ8),
     LambdaMix(arb(fmpq(1, 2))).str(10))


# ------------------------------------------------------------------ box certificates
def mix_boxes(boxes, S, kap=KAPPA):
    """rho_mix = b/(R_s + kap R_{1/2}) = rho2/(1 + kap sin(theta/2)^(2s-1)); needs s > 1/2."""
    if boxes is None:
        return None
    E = 2 * S - 1
    out = []
    for th, r in boxes:
        if r is None:
            out.append((th, None))
            continue
        a, b = lo(th).max(arb(0)), hi(th).min(hi(PI))
        xlo = arb(0) if not (a > 0) else lo((a / 2).sin() ** E)
        xhi = hi(((b / 2).sin().min(arb(1))) ** E)
        out.append((th, r / (1 + kap * ball(xlo, xhi))))
    return out


def cert_R(qa, qb, expo_shift=None):
    N, S, slo, shi = qbox_params(qa, qb)
    bx = rho2_boxes_cv(N, S, M, LAM, expo_shift=expo_shift)
    c1u, C2u, ru = c1C2(bx)
    c1s, C2s, rs = sym_c1C2(bx, S)
    LR = LambdaR2_min(slo, shi, 4)
    need = hi((4 * S - 1) ** 2 / 4)
    return dict(bx=bx, ru=ru, rs=rs, c1u=c1u, C2u=C2u, c1s=c1s, C2s=C2s, L=LR, need=need,
                ok_u=lo(ru * LR) >= need, ok_s=lo(rs * LR) >= need)


def cert_mix(qa, qb, kap=KAPPA):
    N, S, slo, shi = qbox_params(qa, qb)
    bx = mix_boxes(rho2_boxes_cv(N, S, M, LAM), S, kap)
    c1u, C2u, ru = c1C2(bx)
    LM = LambdaMix_min(slo, shi, kap)
    need = hi((4 * S - 1) ** 2 / 4)
    return dict(ru=ru, c1u=c1u, C2u=C2u, L=LM, need=need, ok_u=lo(ru * LM) >= need)


def fmt(tag, qa, qb, d, key):
    r = d['rs'] if key == 's' else d['ru']
    return (f"{tag} q in [{qa}, {qb}]: c1/C2>={down(r, 6)} Lambda>={down(d['L'], 6)} "
            f"product>={down(r * d['L'], 6)} gamma^2/4<={up(d['need'], 6)} needed c1/C2<={up(d['need'] / d['L'], 6)}")


STATS = {}


def stat(name, qa, qb, d, key):
    """record a certified (PASS) box for the SUMMARY lines"""
    r = lo(d['rs'] if key == 's' else d['ru'])
    L = lo(d['L'])
    st = STATS.setdefault(name, dict(n=0, qlo=qa, qhi=qb, rmin=r, Lmin=L, Lmax=L))
    st['n'] += 1
    st['qlo'], st['qhi'] = min(st['qlo'], qa), max(st['qhi'], qb)
    st['rmin'], st['Lmin'], st['Lmax'] = st['rmin'].min(r), st['Lmin'].min(L), st['Lmax'].max(L)


# ------------------------------------------------------------------ positive controls
print("== C1: positive controls ==")
d2 = cert_R(fmpq(2), fmpq(2))
line("C1 PC q=2 (2D Rutherford, rho2 == 1/4): every box enclosure contains 1/4",
     d2['bx'] is not None and all(r is not None and r.contains(arb(fmpq(1, 4))) for _, r in d2['bx']),
     f"c1 >= {down(d2['c1u'], 5)}, C2 <= {up(d2['C2u'], 5)}, certified c1/C2 >= {down(d2['ru'])}")
d3 = cert_R(fmpq(3), fmpq(3))


def rho_q3(lam):     # q = 3 (n = 2, g == 1): Theta = pi(1 - (1+lam)^(-1/2)), b = ((1+lam)/lam)^(3/2)/pi
    th = PI * (1 - (1 + lam).rsqrt())
    return ((1 + lam) / lam) ** fmpq(3, 2) / PI * (th / 2).sin() ** fmpq(3, 2)


okq3 = d3['bx'] is not None and all(
    d3['bx'][j + 1][1].contains(rho_q3(LAM[j])) and d3['bx'][j + 1][1].contains(rho_q3(LAM[j + 1]))
    for j in range(len(LAM) - 1))
line("C1 PC q=3 (n = 2, closed form): every interior box contains rho2 at both of its endpoints", okq3,
     f"certified c1/C2 >= {down(d3['ru'])} (unsym), {down(d3['rs'])} (sym)")

# ------------------------------------------------------------------ C2: R_s alone, cover of a core range
print(f"== C2: R_s alone; M = {M} graded phi-pieces, {SPO} lambda points per octave ==")
CORE = [(fmpq(8, 5), fmpq(2), fmpq(1, 50)), (fmpq(2), fmpq(3), fmpq(1, 10)), (fmpq(3), fmpq(10), fmpq(1, 4)),
        (fmpq(10), fmpq(20), fmpq(1, 4))]
core_ok_s, core_ok_u, core_min = True, True, None
unsym_boxes = []
for a, b, w in CORE:
    q = a
    while q < b:
        t0 = time.time()
        d = cert_R(q, q + w)
        core_ok_s = core_ok_s and d['ok_s']
        unsym_boxes.append((q, q + w, d['ok_u']))
        core_min = d['rs'] if core_min is None else core_min.min(d['rs'])
        if d['ok_s']:
            stat("R_s alone, symmetrised", q, q + w, d, 's')
        line("C2 " + fmt("R_s sym", q, q + w, d, 's'), d['ok_s'], f"| unsym c1/C2>={down(d['ru'])} "
             f"({'certifies' if d['ok_u'] else 'does not certify'})")
        print(f"TIME qbox {time.time() - t0:.1f}s", flush=True)
        q += w


def frontier(q0, direction, w0, wmin, key, certfun):
    """Extend a certified range from q0 box by box; on failure halve the box width, after a success double
    it again (at most w0); stop when a failing box is narrower than wmin.  Returns (frontier point, count)."""
    q, w, count = q0, w0, 0
    while w >= wmin:
        qa, qb = (q, q + w) if direction > 0 else (q - w, q)
        t0 = time.time()
        d = certfun(qa, qb)
        ok = d['ok_s'] if key == 's' else d['ok_u']
        tag = ("R_s sym" if key == 's' else "R_s unsym") if certfun is cert_R else "mix unsym"
        if ok:
            print("PASS C3 " + fmt(tag, qa, qb, d, key), flush=True)
            if key == 's' and certfun is cert_R:
                stat("R_s alone, symmetrised", qa, qb, d, 's')
            q = qb if direction > 0 else qa
            count += 1
            w = min(2 * w, w0)
        else:
            print("EDGE C3 " + fmt(tag, qa, qb, d, key) + "  (not certified: halve the box)", flush=True)
            w = w / 2
        print(f"TIME qbox {time.time() - t0:.1f}s", flush=True)
    return q, count


print("== C3: frontiers of the R_s-alone ranges ==")
lo_s, n1 = frontier(fmpq(8, 5), -1, fmpq(1, 50), fmpq(1, 3200), 's', cert_R)
hi_s, n2 = frontier(fmpq(20), +1, fmpq(1, 4), fmpq(1, 64), 's', cert_R)
lo_u, n3 = frontier(fmpq(8, 5), -1, fmpq(1, 50), fmpq(1, 3200), 'u', cert_R)
# unsym upper end: last certified core box, then frontier from there
u_top = fmpq(8, 5)
for qa, qb, ok in unsym_boxes:
    if not ok:
        break
    u_top = qb
hi_u, n4 = frontier(u_top, +1, fmpq(1, 4), fmpq(1, 64), 'u', cert_R)
line("C2/C3 R_s alone, symmetrised (ISV (1.7)): contiguous certified q-range", core_ok_s,
     f"[{lo_s}, {hi_s}] = [{float(lo_s):.5f}, {float(hi_s):.4f}]; min certified c1/C2 on core boxes {down(core_min)}")
print(f"INFO R_s alone, pointwise (unsym): certified q-range [{lo_u}, {hi_u}] = [{float(lo_u):.5f}, {float(hi_u):.4f}]")

# ------------------------------------------------------------------ C4: mixture R_s + R_{1/2} towards q -> 3/2
print("== C4: mixture b0 = R_s + R_{1/2} (kappa = 1), pointwise comparison, q in [3/2, 8/5] ==")
mix_ok, mix_min = True, None
q, w = fmpq(3, 2), fmpq(1, 200)
while q < fmpq(8, 5):
    t0 = time.time()
    d = cert_mix(q, q + w)
    mix_ok = mix_ok and d['ok_u']
    mix_min = d['ru'] if mix_min is None else mix_min.min(d['ru'])
    if d['ok_u']:
        stat("mixture R_s + R_1/2, pointwise", q, q + w, d, 'u')
    line("C4 " + fmt("mix unsym", q, q + w, d, 'u'), d['ok_u'])
    print(f"TIME qbox {time.time() - t0:.1f}s", flush=True)
    q += w
line("C4 mixture certifies every q in (3/2, 8/5] (box [3/2, 151/100] includes the limit s = 1)", mix_ok,
     f"min certified c1/C2 {down(mix_min)}")

# ------------------------------------------------------------------ C6: periodised reference P_s for large q
print("== C6: periodised reference P_s (kernel of (-Delta)^s on S^1, Lambda >= 2^(1+s)), symmetrised comparison ==")
Sh = arb(fmpq(1, 2))
th7 = arb(fmpq(7, 10))
idP = (th7 ** (-2) + Zper(th7, Sh)) * 4 * (th7 / 2).sin() ** 2
line("C6 PC s = 1/2: P_{1/2}(theta) = 1/(4 sin^2(theta/2)) at theta = 7/10 (Hurwitz-zeta evaluation)",
     idP.overlaps(arb(1)), idP.str(12))


def cert_P(qa, qb):
    N, S, slo, shi = qbox_params(qa, qb)
    bp = periodic_boxes(rho2_boxes_cv(N, S, M, LAM), S)
    c1u, C2u, ru = c1C2(bp)
    c1s, C2s, rs = sym_c1C2(bp, S, weight=periodic_weight)
    L = lo(arb(2) ** (1 + arb(slo)))                  # 2^(1+s) is increasing in s
    need = hi((4 * S - 1) ** 2 / 4)
    return dict(ru=ru, rs=rs, L=L, need=need, ok_u=lo(ru * L) >= need, ok_s=lo(rs * L) >= need)


def pow2_floor(x):
    """largest power of two (as fmpq) not exceeding the positive rational x (step selection only)"""
    w = fmpq(1)
    while w > x:
        w = w / 2
    while 2 * w <= x:
        w = 2 * w
    return w


qP, rP, rmin, nP = fmpq(20), fmpq(1, 8), fmpq(1, 512), 0
while rP >= rmin:
    w = pow2_floor(qP * rP)
    t0 = time.time()
    d = cert_P(qP, qP + w)
    if d['ok_s']:
        print("PASS C6 " + fmt("P_s sym", qP, qP + w, d, 's'), flush=True)
        stat("P_s alone, symmetrised", qP, qP + w, d, 's')
        qP, nP = qP + w, nP + 1
        rP = min(2 * rP, fmpq(1, 8))
    else:
        print("EDGE C6 " + fmt("P_s sym", qP, qP + w, d, 's') + "  (not certified: halve the box)", flush=True)
        rP = rP / 2
    print(f"TIME qbox {time.time() - t0:.1f}s", flush=True)
line("C6 P_s alone, symmetrised: contiguous certified q-range from 20", nP > 0, f"[20, {qP}] = [20, {float(qP):.2f}]")
Q_top = max(hi_s, qP)
line("C2-C6 2D CLAIM: |gamma| <= 2 sqrt(Lambda_b) for every q in (3/2, Q_top]",
     mix_ok and core_ok_s and lo_s <= fmpq(8, 5) and nP > 0 and hi_s >= fmpq(20),
     f"Q_top = {Q_top} = {float(Q_top):.2f} (mixture on (3/2, 8/5], R_s sym on [8/5, {hi_s}], P_s sym on [20, {qP}])")

# ------------------------------------------------------------------ negative controls
print("== C5: negative controls (each must be detected as a failure) ==")
dneg = cert_R(fmpq(5, 2), fmpq(5, 2) + fmpq(1, 5), expo_shift=arb(fmpq(-1, 10)))
line("NEGCTRL-detected NC1 wrong reference exponent s-1/20 at q in [5/2, 27/10]: ratio must be 0",
     not (dneg['ru'] > 0) and not (dneg['rs'] > 0), f"certified ratio {down(dneg['ru'])}")
for wrong in (fmpq(6, 25), fmpq(13, 50)):
    claims = d2['bx'] is not None and all(r is not None and r.contains(arb(wrong)) for _, r in d2['bx'])
    line(f"NEGCTRL-detected NC2 q=2 boxes all contain wrong constant {wrong}", not claims,
         f"(true constant 1/4; certified range [{down(d2['c1u'], 5)}, {up(d2['C2u'], 5)}])")
for qpt, fu, fs in ((fmpq(31, 20), '0.5947', '0.6584'), (fmpq(3), '0.6960', '0.7603'), (fmpq(10), '0.1362', '0.2146')):
    dd = cert_R(qpt, qpt)
    line(f"NEGCTRL-detected NC3 demand c1/C2 >= float+0.01 at q = {qpt} (float unsym {fu}, sym {fs})",
         not (dd['ru'] >= arb(fu) + arb('0.01')) and not (dd['rs'] >= arb(fs) + arb('0.01')),
         f"certified {down(dd['ru'])} / {down(dd['rs'])}")
dd = cert_R(fmpq(3, 2), fmpq(1501, 1000))
line("NEGCTRL-detected NC4 R_s alone at q in [3/2, 1501/1000] (float: sym ratio 0.551 < needed 0.562)",
     not dd['ok_s'] and not dd['ok_u'], f"certified sym {down(dd['rs'])}, needed {up(dd['need'] / dd['L'])}")
dd = cert_mix(fmpq(3, 2), fmpq(301, 200), kap=fmpq(8))
line("NEGCTRL-detected NC5 mixture with kappa = 8 at q in [3/2, 301/200] (float ratio 0.23 < needed 0.56)",
     not dd['ok_u'], f"certified {down(dd['ru'])}, needed {up(dd['need'] / dd['L'])}")

dd = cert_P(fmpq(3, 2), fmpq(1501, 1000))
line("NEGCTRL-detected NC6 P_s alone at q in [3/2, 1501/1000] (float: sym ratio 0.42 < needed 0.56)",
     not dd['ok_s'], f"certified sym {down(dd['rs'])}, needed {up(dd['need'] / dd['L'])}")

line("C7 symmetrised comparison: Theta-ranges non-decreasing in every box list (window search valid)",
     SYM_CHECK['fallbacks'] == 0, f"{SYM_CHECK['lists']} box lists checked, {SYM_CHECK['fallbacks']} fell back to ratio 0")

print("== SUMMARY (certified boxes only; Lambda column = range of the certified lower bounds for Lambda_b0) ==")
for name, st in STATS.items():
    print(f"SUMMARY {name}: {st['n']} boxes covering [{st['qlo']}, {st['qhi']}]; min certified c1/C2 "
          f"{down(st['rmin'], 6)}; Lambda lower bounds in [{down(st['Lmin'], 6)}, {down(st['Lmax'], 6)}]")
print(f"TIME total {time.time() - T_START:.1f}s")
print("OVERALL gateC_2d:", "PASS" if not FAILS else f"FAIL ({len(FAILS)} failing lines)")
sys.exit(0 if not FAILS else 1)
