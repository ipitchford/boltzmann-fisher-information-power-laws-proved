"""Symbol check (Gate A), step (i) of Lemma S: Arb check of the Funk-Hecke symbol of the chordal Riesz kernel on S^n.

Claim (PROOFS.md, Lemma A1; Lemma 3.1 of the paper): for n >= 1, 0 < s < 1, l >= 0,
  lam_l := int_{S^n} (1 - P_l(x.y)) sin(theta/2)^(-n-2s) dy = K_{n,s} [R(l+n/2) - R(n/2)],
  R(z) = Gamma(z+s)/Gamma(z-s),  K_{n,s} = 2^n pi^(n/2) |Gamma(-s)| / Gamma(n/2+s),
where P_l is the degree-l zonal (Gegenbauer) polynomial of S^n with P_l(1) = 1.

Three rigorous enclosures are compared for l = 1..10, n = 1, 2, 3 and several s:
  (F) the closed form above;
  (Q) rigorous adaptive quadrature (acb.integral) of the angular integral, after the
      substitutions v = sin(theta/2), v = w^(1/(2-2s)) on [0, 1/sqrt 2] and v = sin(psi) on [1/sqrt 2, 1];
  (B) the exact Beta-function sum obtained from the hypergeometric form of P_l.
Every comparison prints a PASS/FAIL line (balls must overlap). A negative control with a
wrong shift (n/2 -> (n+1)/2 in R) must FAIL.  No assert statements: run under python -O too.
"""
import sys, time
from flint import arb, acb, ctx, fmpq

ctx.prec = 128
T0 = time.time()
ALL_OK = True

def report(tag, ok, extra=""):
    global ALL_OK
    if not ok:
        ALL_OK = False
    print(f"{'PASS' if ok else 'FAIL'} {tag} {extra}")

def R(z, s):
    return (z + s).gamma() * (z - s).rgamma()

def sphere_area(m):           # |S^m| = 2 pi^((m+1)/2) / Gamma((m+1)/2)
    h = arb(m + 1) / 2
    return 2 * arb.pi() ** h / h.gamma()

def closed_form(n, s, l, shift=None):
    h = arb(n) / 2 if shift is None else shift
    K = arb(2) ** n * arb.pi() ** (arb(n) / 2) * abs((-s).gamma()) / (arb(n) / 2 + s).gamma()
    return K * (R(l + h, s) - R(h, s))

def q_coeffs(n, l):
    """Exact coefficients of Q(x) = (1 - P_l(1-2x))/x, P_l(1-2x) = 2F1(-l, l+n-1; n/2; x)."""
    c = []
    term = fmpq(1)
    for k in range(1, l + 1):
        term = term * fmpq(-l + k - 1) * fmpq(l + n - 1 + k - 1) / (fmpq(n, 2) + k - 1) / k
        c.append(-term)        # coefficient of x^(k-1) in Q
    return c

def Q_eval(coeffs, x):        # Horner, x an arb/acb
    r = 0 * x
    for a in reversed(coeffs):
        r = r * x + a
    return r

def beta_sum(n, s, l):
    c = q_coeffs(n, l)
    tot = arb(0)
    for k, a in enumerate(c, start=1):      # int_0^1 v^(2k-1-2s) (1-v^2)^((n-2)/2) dv = B(k-s, n/2)/2
        x, y = arb(k) - s, arb(n) / 2
        tot += arb(a) * x.gamma() * y.gamma() * (x + y).rgamma() / 2
    return sphere_area(n - 1) * arb(2) ** n * tot

def quadrature(n, s, l):
    c = q_coeffs(n, l)
    sa = acb(s)
    e = 1 / (1 - sa)                         # v^2 = w^(1/(1-s))
    def f1(w, analytic):
        lw = w.log(analytic=analytic)
        if lw.is_finite():
            v2 = (e * lw).exp()
        elif analytic:
            return acb('nan')
        else:                                  # ball touching w = 0: |v^2| = |w|^(1/(1-s)) <= r^e
            re_ = w.abs_upper() ** arb(e.real)
            v2 = acb(arb(0, re_), arb(0, re_))
        val = Q_eval(c, v2)
        if n != 2:
            lb = (1 - v2).log(analytic=analytic)
            if not lb.is_finite():
                return acb('nan')
            val = val * ((acb(n - 2) / 2) * lb).exp()
        return val / (2 - 2 * sa)
    w0 = (-(1 - s) * arb(2).log()).exp()      # (1/sqrt2)^(2-2s)
    p1 = acb.integral(f1, 0, w0)
    def f2(psi, analytic):
        sn = psi.sin()
        ls = sn.log(analytic=analytic)
        if not ls.is_finite():
            return acb('nan')
        val = Q_eval(c, sn * sn) * ((1 - 2 * sa) * ls).exp()
        if n != 1:
            val = val * psi.cos() ** (n - 1)
        return val
    p2 = acb.integral(f2, arb.pi() / 4, arb.pi() / 2)
    return sphere_area(n - 1) * arb(2) ** n * (p1 + p2).real

S_LIST = [fmpq(3, 10), fmpq(3, 5), fmpq(19, 25), fmpq(9, 10), fmpq(99, 100)]
for n in (1, 2, 3):
    for sq in S_LIST:
        s = arb(sq)
        worst = arb(0)
        for l in range(1, 11):
            F = closed_form(n, s, l)
            B = beta_sum(n, s, l)
            Qd = quadrature(n, s, l)
            ok = F.overlaps(B) and F.overlaps(Qd) and B.overlaps(Qd) and F.rel_accuracy_bits() > 60 \
                 and Qd.rel_accuracy_bits() > 40
            report(f"FH n={n} s={sq} l={l:2d}", ok,
                   f"closed={F.str(12, radius=False)} quad={Qd.str(12, radius=False)} beta={B.str(12, radius=False)}")
            # negative control: wrong shift n/2 -> (n+1)/2 must NOT match the quadrature
            if l in (1, 4, 10):
                Fw = closed_form(n, s, l, shift=arb(n + 1) / 2)
                neg_fail = not Fw.overlaps(Qd)
                report(f"NEGCTRL-detected FH-wrong-shift n={n} s={sq} l={l:2d}", neg_fail,
                       f"wrong={Fw.str(8, radius=False)} vs quad={Qd.str(8, radius=False)}")
print(f"TIME fh_symbol_check {time.time()-T0:.1f}s")
print("OVERALL fh_symbol_check:", "PASS" if ALL_OK else "FAIL")
sys.exit(0 if ALL_OK else 1)
