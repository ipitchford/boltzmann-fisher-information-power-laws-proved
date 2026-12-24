# PROOFS: making the inverse-power-law step of Imbert–Silvestre–Villani rigorous

Reference: C. Imbert, L. Silvestre, C. Villani, *On the monotonicity of the Fisher information for the
Boltzmann equation*, Invent. Math. 243(1) (2026) 127–179 (published online 7 October 2025), doi
10.1007/s00222-025-01376-3; arXiv 2409.01183v1. All equation, proposition and line numbers below refer to
arXiv v1; line numbers are those of the output of `pdftotext -layout` (Poppler 26.01.0) applied to the
arXiv v1 PDF, whose SHA-256 is 385fc918939ae9508c966a6448cb989614460396de25009bfba302dbdfc54fed. The
published text was not compared with v1 directly. W. Ding (Zenodo, version 1, 2 December 2026, doi
10.5281/zenodo.24743750), who cites the published version, refers to its Theorem 1.2, Props. 7.6, 7.11 and
9.11 and Lemma 8.1 under the same numbers as v1 and summarises their conclusions consistently with v1
(lines 158, 1290, 1486, 1781 and 1508; for Prop. 9.11 Ding records `Λ ≥ d`, where v1 states `Λ_b = d`);
Theorem 1.2 and Prop. 7.11 are among the statements used below.

Notation. Part A: `n` is the dimension of the sphere `S^n` (so `n = d − 1`). Parts B and C follow the
code: `n = q − 1`, and the sphere is `S^{d−1}` with `d = 3` (Part B) or `d = 2` (Parts C and E).
`θ ∈ (0, π]` is the angle between `σ` and `σ'`. `R(z) := Γ(z+s)/Γ(z−s)`; `1/Γ` is entire, so `R` is
analytic wherever `Γ(z+s)` is.

## 0. The chain of implications

ISV Theorem 1.2 (line 158): the Fisher information is non-increasing along the flow with kernel
`B = |v − v*|^γ b(cos θ)` provided `|γ| ≤ 2 √Λ_b`, where `Λ_b` is the best constant in the
functional inequality (1.4) (line 151). Three facts from ISV are used.

* **Symmetrisation.** (1.4) is required only for even functions `f(σ) = f(−σ)`, so `Λ_b` is unchanged
  when `b(c)` is replaced by `[b(c) + b(−c)]/2` (line 234).
* **Comparison, (1.7) and Prop. 2.5 (lines 221–226, 517–523).** If `c1 [b0(c) + b0(−c)] ≤ b(c) + b(−c) ≤
  C2 [b0(c) + b0(−c)]` for all `c ∈ [−1, 1]`, then `Λ_b ≥ (c1/C2) Λ_{b0}`. A pointwise bound
  `c1 b0 ≤ b ≤ C2 b0` on `θ ∈ (0, π)` implies (1.7). (ISV print "Λb = c1Λ0/C2" at line 519; the proof at
  line 521 shows that (1.4) holds for `b` with the constant `c1Λ0/C2`, so, `Λ_b` being the largest such
  constant, the statement is `Λ_b ≥ c1Λ0/C2`.)
* **Linearity in `b` (Lemma M).** By ISV Lemma 4.6 (line 860), `Γ2^{B,Δ}(f, f) = ½∫|∇f(σ') − ∇f(σ)|²_{σ',σ}
  b(σ'·σ) dσ'`, so the left side of (1.4) is linear in `b` with a nonnegative integrand; so is the right side.
  Hence if (1.4) holds for `b1` with constant `Λ1` and for `b2` with `Λ2`, adding the two inequalities gives
  (1.4) for `b1 + b2` with `min(Λ1, Λ2)`: `Λ_{b1+b2} ≥ min(Λ_{b1}, Λ_{b2})`, and `Λ_{κb} = Λ_b` for `κ > 0`.
  The certificates do not need Lemma M: the mixture of Part C uses Prop. 9.3 on the summed weight, which
  is sharper, and Part E uses `P_s` alone.
* **Subordinate kernels, Prop. 9.3 (lines 1592–1597).** If `b = ∫_0^∞ h_t ω(t) dt` with `ω ≥ 0`, where
  `h_t` is the heat kernel of `S^{d−1}`, then
  `Λ_b ≥ d ∫ω(t)(1 − e^{−2Λ_local t}) dt / ∫ω(t)(1 − e^{−2dt}) dt`. ISV state this with
  `Λ_local = d + 3 − 1/(d−1)`, the constant of Thm 9.4 (lines 1629–1637), which asserts the inequality (9.2):
  `Λ_local ∫ |∇f|²/f dσ ≤ ∫ Γ2^{Δ,Δ}(log f, log f) f dσ` for every smooth even `f: S^{d−1} → (0, ∞)`.
  The proof of Prop. 9.3 uses Thm 9.4 only in Lemma 9.7 (lines 1668–1672), which combines (9.2) with the
  heat-flow identity `∂_t I(f_t) = −2J(f_t)` of Lemma 9.5 (line 1656) and Grönwall's inequality. Lemma 9.8,
  Prop. 9.1 (the constant `c_K`), Prop. 9.2 with Lemma 9.9 (the constant `C_P`, from the even spectral gap
  `2d`) and the final step `Λ_b ≥ 2c_K/C_P` (lines 1752–1763) do not use it otherwise. Hence Prop. 9.3, and
  Cor. 9.10 (line 1769), which is Prop. 9.3 with the weight `ω(t) = c_s t^{−1−s}`, hold with `Λ_local`
  replaced by any constant for which (9.2) holds. The values used are:
  * `d = 3`: `Λ_local = 11/2`, from Thm 9.4. ISV credit the theorem to S. Ji (their ref. [24]) and do not
    prove it; that proof is not reproduced here. ISV add (line 1625) that (9.2) was proved earlier in their
    ref. [17] (Guillen–Silvestre) with the optimal constant in 2D and with 4.73 in 3D; Theorem B also holds
    with 4.73 (B.6, line B4 of the output).
  * `d = 2`: `Λ_local = 4`, proved below (Lemma L).

Prop. 9.3 assumes only `ω ≥ 0`. If `b1` and `b2` have nonnegative weights `ω1` and `ω2`, then
`b1 + b2 = ∫_0^∞ h_t (ω1 + ω2)(t) dt` with `ω1 + ω2 ≥ 0`, so Prop. 9.3 applies to the sum directly; this is
how the mixture of Part C is treated. (For context: the proof of Prop. 9.1, lines 1682–1696, writes `Γ2` as
`∫ω(t) Γ2^{B_t} dt` and applies Lemma 9.8 for each `t`.)

### 0.1 Lemma L: the constant of (9.2) on `S¹`

**Lemma L.** For every smooth `f: S¹ → (0, ∞)` with `f(σ) = f(−σ)`,

`4 ∫_{S¹} |∇f|²/f dσ ≤ ∫_{S¹} Γ2^{Δ,Δ}(log f, log f) f dσ`,

and no constant larger than 4 has this property. This is the case `d = 2` of Thm 9.4
(`d + 3 − 1/(d−1) = 4`); the proof is given so that Parts C and E do not rely on the proofs in ISV refs. [17]
and [24].

Here `Γ(f, g) = ∇f·∇g` ((4.1), line 671) and `Γ2^{Δ,Δ}(u, u) = ½(ΔΓ(u, u) − 2Γ(u, Δu))`, the case `B = Δ`
of (4.4) (lines 741–750). (The display at line 738 prints the last term as `ΔΓ(f, Δg)`, and the arXiv v1
PDF shows the same glyphs on p. 12; the form `Γ(f, Δg)` of (4.4) and of the usual definition is used here.
With it the 2D constant is 4, which matches Thm 9.4 and ISV's remark at line 1625 that the 2D constant of
[17] is optimal.)

*Proof.* Use the arc length `θ ∈ [0, 2π)` and write `'` for `∂_θ`; then `∇ = ∂_θ`, `Δ = ∂_θ²`, and
`f(σ) = f(−σ)` means `f(θ + π) = f(θ)`. For smooth `u`,
`Γ2^{Δ,Δ}(u, u) = ½(u'²)'' − u'u''' = (u''² + u'u''') − u'u''' = u''²`.
Put `h = √f`, which is smooth, positive and `π`-periodic. Then `|∇f|²/f = (2hh')²/h² = 4h'²`,
`(log f)'' = (2 log h)'' = 2(h''/h − h'²/h²)`, and

`Γ2^{Δ,Δ}(log f, log f) f = 4(h'' − h'²/h)² = 4[h''² − 2h''h'²/h + h'⁴/h²]`.

Since `(h'³)' = 3h'²h''`, integration by parts over a period gives
`∫ h''h'²/h dθ = −(1/3)∫ h'³ (1/h)' dθ = (1/3)∫ h'⁴/h² dθ`. Hence

`∫ Γ2^{Δ,Δ}(log f, log f) f dθ = 4∫ h''² dθ + (4/3)∫ h'⁴/h² dθ ≥ 4∫ h''² dθ`.

The function `h'` is `π`-periodic with mean zero, so `h'(θ) = Σ_{k≠0} a_k e^{2ikθ}`, and Parseval's identity
gives `∫_0^{2π} h''² dθ = 2π Σ 4k²|a_k|² ≥ 4 · 2π Σ |a_k|² = 4∫_0^{2π} h'² dθ`. Therefore the right side is
at least `16∫ h'² dθ = 4∫ |∇f|²/f dθ`.

Optimality: for `f = 1 + ε cos 2θ`, `∫ |∇f|²/f dθ = 4πε² + O(ε³)` and
`∫ Γ2^{Δ,Δ}(log f, log f) f dθ = ∫ (−4ε cos 2θ + O(ε²))² (1 + O(ε)) dθ = 16πε² + O(ε³)`, so the ratio of the
two sides tends to 4 as `ε → 0`. ∎

Evenness is used only through the gap in the frequencies of `h'`: for `f = 1 + ε cos θ` the ratio of the two
sides tends to 1.

Strategy for each `q`:
1. choose a subordinate reference `b0` with an explicit lower bound for `Λ_{b0}`;
2. enclose `c1` and `C2` in (1.7) rigorously;
3. check `(c1/C2) Λ_{b0} ≥ γ²/4` in interval arithmetic.

## Part A. Lemma S: the chordal Riesz kernel on `S^n` is subordinate

**Lemma S.** Let `n ≥ 1`, `s ∈ (0, 1)` and `R_s(θ) := sin(θ/2)^{−n−2s}` on `S^n`. There is a weight
`ω_s(t) = K_{n,s} m_s(t)` with `m_s` completely monotone such that `R_s = ∫_0^∞ h_t ω_s dt` almost
everywhere, and `∫ ω_s(t) min(1, t) dt < ∞`. Consequently, for `d = n + 1`,

`Λ_{R_s} ≥ Λ_R(s) := d Φ(2Λ_local)/Φ(2d)`, where `Φ(μ) := R(1/2 + √(μ + c²)) − R(n/2)` and `c = (n−1)/2`,
and `Λ_local` is any constant for which (9.2) holds (§0): `11/2` in 3D and `4` in 2D (Lemma L).

In 3D (`n = 2`): `Λ_R(s) = 3 [R((1+√45)/2) − R(1)] / [R(3) − R(1)]`. In 2D (`n = 1`):
`Λ_R(s) = 2 [R(1/2 + 2√2) − R(1/2)] / [R(5/2) − R(1/2)]`.

### A.1 Funk–Hecke symbol (step (i))

**Lemma A1.** For `ℓ ≥ 0`, with `P_ℓ` the zonal harmonic of degree `ℓ` on `S^n` normalised by
`P_ℓ(1) = 1`,

`∫_{S^n} (1 − P_ℓ(cos θ)) sin(θ/2)^{−n−2s} dσ'  =  K_{n,s} [R(ℓ + n/2) − R(n/2)]`,

where `K_{n,s} = 2^n π^{n/2} |Γ(−s)| / Γ(n/2 + s)`.

*Proof.* For `0 < λ < n`, the Funk–Hecke formula gives the eigenvalue of `|x − y|^{−λ}` on degree-`ℓ`
harmonics:

`μ_ℓ(λ) = 2^{n−λ} π^{n/2} [Γ((n−λ)/2)/Γ(λ/2)] · Γ(ℓ + λ/2)/Γ(ℓ + n − λ/2)`.

This is Frank–Lieb, arXiv 1010.5821, Cor. 4.3 eq. (4.7), after the reflection and duplication
formulas; it was checked against their text, and they attribute it to Beckner, Ann. Math. 138 (1993).
It can be derived directly with the Rodrigues formula

`P_ℓ(t) = (−1)^ℓ ρ_{ℓ,n} (1 − t²)^{−(n−2)/2} (d/dt)^ℓ (1 − t²)^{ℓ+(n−2)/2}`, `ρ_{ℓ,n} = Γ(n/2) / (2^ℓ Γ(ℓ + n/2))`,

followed by `ℓ` integrations by parts: the boundary terms vanish for `λ < n`, and the result is a Beta
integral.

For `0 < λ < n` this gives `∫(1 − P_ℓ)|x − y|^{−λ} dσ' = μ_0(λ) − μ_ℓ(λ)`.

* The left side is analytic in `λ` on `{Re λ < n + 2}`, because `1 − P_ℓ = O(θ²)` and `dσ' ~ θ^{n−1} dθ`.
* The right side is meromorphic. On the strip `0 < Re λ < n + 2` its only singular point is `λ = n`,
  where the pole of `Γ((n−λ)/2)` meets a zero of the bracket `[Γ(λ/2)/Γ(n−λ/2) − Γ(ℓ+λ/2)/Γ(ℓ+n−λ/2)]`.
  That singularity is removable.

By the identity theorem the two sides agree at `λ = n + 2s` for `s ∈ (0, 1)`. There:

* `Γ((n−λ)/2) = Γ(−s) < 0`;
* `Γ(ℓ + λ/2)/Γ(ℓ + n − λ/2) = R(ℓ + n/2)`;
* `|x − y| = 2 sin(θ/2)` contributes a factor `2^{n+2s}`.

The powers of 2 combine to `2^n`. ∎

The same symbol follows from Jin–Li–Xiong, JEMS (doi 10.4171/jems/456), eq. (1.4), which attributes the
hypersingular representation of the conformal operator `P_s = Γ(B+1/2+s)/Γ(B+1/2−s)` to Pavlov–Samko
(1984). Their constant `c_{n,−s} = 2^{2s} s Γ(n/2+s)/(π^{n/2} Γ(1−s))` reproduces `K_{n,s}`, using
`Γ(1−s)/s = |Γ(−s)|`.

*Arb check* (`cert/fh_symbol_check.py`, expected output `cert/expected/fh_symbol_check.out`). Three
independent enclosures are compared:
1. the closed form;
2. `acb.integral` quadrature of the left side;
3. an exact Beta-function sum, using `P_ℓ(1 − 2x) = ₂F₁(−ℓ, ℓ + n − 1; n/2; x)` and
   `∫ = B(k − s, n/2)/2` termwise.

They overlap for `n ∈ {1, 2, 3}`, `s ∈ {3/10, 3/5, 19/25, 9/10, 99/100}` and `ℓ = 1, …, 10`
(150 comparisons). A deliberately wrong shift `(n+1)/2` is rejected in all 45 cases. Result: 195 PASS.

### A.2 Pick and complete Bernstein property (step (ii))

Let `F(w) := R(1/2 + w) = Γ(a + w)/Γ(b + w)`, with `a = 1/2 + s` and `b = 1/2 − s`. `F` is analytic on
`Re w > −a`, hence on a neighbourhood of the closed quarter plane `Q̄`, where
`Q = {Re w > 0, Im w > 0}`. (In the variable `z = 1/2 + w`, `Q` is the region
`{Re z > 1/2, Im z > 0}`.)

**Lemma A2.** `Im F > 0` on `Q`.

*Proof.* Boundary values:

* On `w > 0`, `F` is real.
* On `w = it` with `t > 0`, the reflection formula `Γ(b + it) Γ(a − it) = π / sin(π(a − it))` gives
  `F(it) = |Γ(a + it)|² sin(π(a − it))/π`. Hence
  `Im F(it) = |Γ(a + it)|² sin(πs) sinh(πt)/π > 0`. Bouzeffour's Lemma 4 uses the same computation.

(The same formula gives `Re F(it) ∝ cos(πs) cosh(πt)`. So on the imaginary axis `arg F ∈ (0, π/2)` for
`s < 1/2`, `arg F = π/2` at `s = 1/2`, and `arg F ∈ (π/2, π)` for `s > 1/2`.)

Growth: by Stirling (DLMF 5.11.12), `F(w) = w^{2s}(1 + O(1/|w|))` uniformly on `Q̄`, so
`|F(w)| ≤ C (1 + |w|)^{2s}`.

Phragmén–Lindelöf in the quarter plane: fix `γ ∈ (2s, 2)` and `ε > 0`, and set
`u_ε := Im F + ε Re[(e^{−iπ/4} w)^γ]`.

* On `Q̄`, `|arg(e^{−iπ/4} w)| ≤ π/4`, so `Re[(e^{−iπ/4} w)^γ] ≥ cos(γπ/4) |w|^γ ≥ 0`.
* Therefore `u_ε` is harmonic on `Q`, nonnegative on `∂Q`, and tends to `+∞` uniformly as `|w| → ∞` in
  `Q̄`, because `γ > 2s`.
* The minimum principle on `Q ∩ {|w| < r}` with `r` large gives `u_ε ≥ 0` on `Q`.
* Letting `ε → 0` gives `Im F ≥ 0`.
* `Im F` is harmonic, nonnegative and not identically zero (it is positive on the imaginary axis), so the
  strong minimum principle gives `Im F > 0` on `Q`. ∎

**Lemma A3.** `Φ(μ) = F(√(μ + c²)) − F(c)`, with the principal branch of the square root, is a
complete Bernstein function (CBF). It has no drift and no killing:

`Φ(μ) = ∫_0^∞ (1 − e^{−μt}) m(t) dt`, where `m(t) = ∫ e^{−tr} σ(dr) ≥ 0` is completely monotone and
`∫ min(1, t) m(t) dt < ∞`.

*Proof.*
1. `μ ↦ √(μ + c²)` maps the upper half-plane conformally onto `Q`, so `Im Φ > 0` there by Lemma A2:
   `Φ` is a Pick function.
2. `Φ` is analytic on `C \ (−∞, −c²]`, which contains `C \ (−∞, 0]`, and real on `(−c², ∞)`.
3. On `(−c², ∞)`, `Im Φ(x + iy) > 0` for `y > 0` and `Im Φ(x) = 0`, so by Cauchy–Riemann
   `Φ'(x) = ∂_y Im Φ(x) ≥ 0`. Hence `Φ` is non-decreasing there, and `Φ(0) = 0` gives `Φ ≥ 0` on
   `(0, ∞)`.
4. By Schilling–Song–Vondraček, *Bernstein Functions* (2nd ed.), Thm 6.2, these properties make `Φ` a
   CBF. This theorem was seen only through Castillo, arXiv 2609.19186, Thm 2.1; the book itself was not
   opened.
5. The killing term is `Φ(0+) = 0`. The drift is `lim Φ(μ)/μ = 0`, because `Φ(μ) ~ μ^s` and `s < 1`. ∎

**Prior art for Lemma A3.** Bouzeffour, *Mathematics* 14(21) (2026), 3886, doi 10.3390/math14213886,
published 25 Oct 2026, Theorem 1 (verified from the text). It states that
`m_{κ,s}(z) = κ^{2s} Γ(a + ν)/Γ(b + ν)`, with `ν = √(b² + z/κ²)`, is a CBF for all `κ > 0` and
`0 < s < 1`, and gives the explicit Stieltjes density.

With `κ = 1`, our function is `Φ(μ) = m_{1,s}(μ + δ) − m_{1,s}(δ)`, where
`δ = (n−1)²/4 − (1/2 − s)²`:

* For `n ≥ 2`, `δ > 0`. A positive real shift of a CBF, minus its value, is again a CBF: the Lévy
  density is multiplied by `e^{−δt}`. So Lemma A3 for `n ≥ 2` is a corollary of Bouzeffour's Theorem 1.
* For `n = 1`, `δ = −b² ≤ 0`, and the shift goes down to the branch point. Bouzeffour's statement does not
  cover this case verbatim; the proof above covers every `n ≥ 1` uniformly.

The novelty claim for the CBF step is therefore dropped. The first bounded search (REPORT.md §6) did not
find the sphere statement of Lemma S or its use as an ISV reference kernel. A re-check before release
found both for `n = 2`, with a positive weight: K. Du, arXiv:2612.36337v1 (22 December 2026),
Appendix A, by the skew-product decomposition of Brownian motion. Lemma S for `n ≠ 2`, and the
completely monotone weight, were not found.

### A.3 Identification of the kernel (step (iii))

Set `ω := K_{n,s} m ≥ 0` and `b_ω := ∫_0^∞ h_t ω(t) dt`.

`h_t ≥ 0`, `ω ≥ 0` and `1 − P_ℓ ≥ 0`, so Tonelli applies. Using `∫(1 − P_ℓ) h_t dσ' = 1 − e^{−ℓ(ℓ+n−1)t}`
and Lemma A1:

`∫(1 − P_ℓ) b_ω dσ' = K_{n,s} Φ(ℓ(ℓ + n − 1)) = K_{n,s}[R(ℓ + n/2) − R(n/2)] = ∫(1 − P_ℓ) R_s dσ'`

for every `ℓ ≥ 1`, since `√(ℓ(ℓ+n−1) + c²) = ℓ + (n−1)/2`.

Write `t = cos θ` and let `D = b_ω − R_s` as a function on `[−1, 1)`, with the zonal weight
`w_n(t) = (1 − t²)^{(n−2)/2}`.

* `(1 − P_ℓ(t))/(1 − t)` is a polynomial of degree exactly `ℓ − 1`. These polynomials span all
  polynomials, so `∫ p(t)(1 − t) D(t) w_n(t) dt = 0` for every polynomial `p`.
* `(1 − t) R_s w_n ∈ L¹`: the integrand behaves like `θ^{1−2s}`.
* `(1 − t) b_ω w_n ∈ L¹`: by the `ℓ = 1` identity it equals `K_{n,s} Φ(n) < ∞`, up to a constant.

By Weierstrass density, `(1 − t) D w_n = 0` almost everywhere, so `b_ω = R_s` almost everywhere. Kernels
enter (1.4) only through integrals, so `Λ_{R_s} = Λ_{b_ω}`. ∎

### A.4 Consequence (step (iv))

Prop. 9.3 applied to `b_ω` (the constant `K_{n,s}` cancels) gives
`Λ_{R_s} ≥ d Φ(2Λ_local)/Φ(2d)`.

The second eigenvalue on even functions is `2d` (line 1741). For `S²`: `z(6) = 3`, `z(11) = (1+√45)/2`
and `z(0) = 1`. For `S¹`: `z(8) = 1/2 + 2√2`, `z(4) = 5/2` and `z(0) = 1/2`.

Limits used as checks:
* At `s = 1`, `R(z) = z(z−1)`, so `Φ(μ) = μ`. This gives `Λ_R(1) = 11/2` in 3D and `4` in 2D.
* At `s = 1/2` in 2D, `Φ(μ) = √μ`, so `Λ_R(1/2) = 2√2`.

**Certified (gateB_3d.py, B1).** `Λ_R(s) ≥ 4.80193` on all of `s ∈ [3/4, 1]`: this is the exact minimum
of the lower endpoints of 400 interval enclosures, compared exactly (it is attained on the first box,
`s ∈ [3/4, 1201/1600]`). Also `Λ_R(3/4) ∈ [4.805207, 4.805208]` and `Λ_R(1) = 11/2`; no monotonicity in
`s` is claimed. A false strengthening, `≥ 4.81`, is refused (control NC5).

## Part B. The 3D certificate, `q ∈ (2, 7/3]`

Here `n = q − 1 ∈ (1, 4/3]`, `s = 1/n ∈ [3/4, 1)`, `γ = (q−5)/(q−1) = 1 − 4s`, and the reference is
`R_s = sin(θ/2)^{−2−2s}` on `S²`. We need `(c1/C2) Λ_R(s) ≥ (1 − 4s)²/4`.

### B.1 Parametrisation (from ISV App. A.1, lines 1854–1895)

ISV gives the following, with the potential `ψ0 r^{1−q}/(q−1)` and the scaling `ψ0 = 1/4`, which only
multiplies `b_col` by a constant:

* `θ(p) = π − 2p ∫_{r0}^∞ dr / (r² √(1 − p²/r² − 4ψ0/r^{q−1}))`;
* `b_col = −(p / sin θ)^{d−2} dp/dθ`.

Substitute in turn:
1. `u = 1/r`;
2. `u = u0 x`, where `u0` is the root of `1 = p² u0² + u0^n`;
3. `w0 = p u0` and `λ := 1/w0² − 1`, so that `u0^n = λ/(1+λ)`;
4. `x = sin φ`.

The radicand factors as `w0² (1 − x²)(1 + λ g)`, with

`g(φ) := (1 − sin^n φ)/cos² φ = G(cos² φ)`, where `G(c) = (1 − (1−c)^m)/c = m ∫_0^1 (1 − cv)^{m−1} dv`
and `m = n/2`.

Hence:
* `Θ(λ) = π − 2I(λ)`, with `I(λ) = ∫_0^{π/2} (1 + λg)^{−1/2} dφ`;
* `ε := p^{−n} = λ(1+λ)^{(n−2)/2}`, so `ε_λ = (1+λ)^{(n−4)/2}(1 + λn/2) > 0`;
* `dΘ/dλ = Θ_λ := ∫_0^{π/2} g (1 + λg)^{−3/2} dφ > 0`.

`p` is decreasing and `Θ` increasing in `λ`, so `θ(p)` is a bijection `(0, ∞) → (0, π)` and
`b_col = s ε^{−1−2s} ε_λ / (sin Θ · Θ_λ)` (`d = 3`).

Set `A := Θ/λ = ∫ 2g/(u(1+u)) dφ` with `u = √(1 + λg)`, `C := (1+λ)^{3/2} Θ_λ` and
`B := (1+λ)^{1/2} I`.

### B.2 Two exact forms of `ρ := b_col / R_s = b_col sin(Θ/2)^{2+2s}`

These use `s n = 1` exactly. Simplify the powers of `(1+λ)` with
`sin(Θ/2) = (λA/2) sinc(Θ/2)`, respectively `sin(Θ/2) = cos I` and `cos(Θ/2) = I sinc I`:

* small form: `ρ = (s/2) (A/2)^{1+2s} sinc(Θ/2)^{1+2s} (1+λ)^{2s−1/2} (1 + λn/2) / (cos(Θ/2) C)`;
* large form: `ρ = (s/2) (1 + 1/λ)^{2s} (1/λ + n/2) cos(I)^{1+2s} / (B C sinc I)`.

Limits:
* `A(0) = C(0) = G1 := ∫_0^{π/2} g dφ`, and `B(∞) = C(∞) = G_{−1/2} := ∫_0^{π/2} g^{−1/2} dφ`, by
  monotone convergence.
* Hence `ρ(0+) = s G1^{2s}/2^{2+2s}` and `ρ(∞) = 1/(4 G_{−1/2}²)`.

**Lemma B3.** `G1 = √π Γ((n+1)/2)/Γ(n/2)`.

*Proof.* Integrate by parts: `∫(1 − sin^n φ) d(tan φ) = n ∫_0^{π/2} sin^n φ dφ`. The boundary terms
vanish because `(1 − sin^n φ) tan φ ~ (n/2) cos φ`. ∎

Consistency with ISV:
* `lim_{θ→0} b_col θ^{2+2s} = 2^{2+2s} ρ(0+) = s G1^{2s} = (1/(q−1)) (√π Γ(q/2)/Γ(q/2 − 1/2))^{2s}`,
  which is ISV's formula at lines 1891–1894. Arb gives 1.019463053 at `q = 9/4` and 1.003701347 at `q = 201/100`.
  ISV print the formula, not these values; a separate double-precision evaluation of their formula gives
  1.019463052918 and 1.003701347068, which the controls PC compare with the Arb values.
* At `q = 2` (`n = 1`), `g = 1/(1 + sin φ)` and `G_{−1/2} = ∫ √(1 + sin φ) dφ = 2`, so `ρ ≡ 1/16`.
  This is Rutherford's `b = sin(θ/2)^{−4}`. Every enclosure of the `q = 2` run contains `1/16` (PC),
  and the wrong constants `1/15` and `1/17` are refuted (NC4).

### B.3 Monotonicity facts (Lemma B2)

1. `g` is monotone in `φ` for every `n > 0`: `(1 − cv)^{m−1}` is monotone in `c`, and `c = cos² φ`.
   It is decreasing if `n < 2` and increasing if `n > 2`. For `n ≤ 2`, `n/2 ≤ g ≤ 1`.
2. Monotonicity in `λ`, for fixed `g > 0`:
   * `2g/(u(1+u)) = (2/λ)(1 − 1/u)` decreases, so `A` is non-increasing;
   * `I` and `Θ_λ` are non-increasing, and `Θ = π − 2I` is increasing;
   * if `g ≤ 1`, then `(1+λ)/(1+λg)` is non-decreasing, so `B = ∫((1+λ)/(1+λg))^{1/2}` and
     `C = ∫ g((1+λ)/(1+λg))^{3/2}` are non-decreasing.
3. Shape in `g`, for fixed `λ`:
   * `F_A = (2/λ)(1 − 1/u)` is increasing in `g`, since `dF_A/dg = u^{−3} > 0`;
   * `F_I = (1 + λg)^{−1/2}` is decreasing;
   * `F_C = g(1 + λg)^{−3/2}` is unimodal with peak at `g = 2/λ`;
   * `g^{−1/2}` is decreasing.

### B.4 Rigorous quadrature (Lemma B4)

Cut `[0, π/2]` into `M` equal pieces and enclose `g` at the nodes in Arb. The node values are
`g(0) = 1`, `g(π/2) = n/2`, and in between `g = −expm1(m · 2 log sin φ)/cos² φ`, which is valid for all
`n` in a ball.

By B.3(1), on each piece `g` lies in the hull `[a_k, b_k]` of the two endpoint enclosures. For a
monotone integrand `F(g)` the piece integral lies in `Δφ · [min, max]` of `F` at `a_k` and `b_k`. For a
unimodal `F`, the minimum is at an endpoint and the maximum is at an endpoint, or at the peak if the
peak lies in `[a_k, b_k]`. Summing gives rigorous enclosures of `A`, `I`, `Θ_λ` and `G_{−1/2}` at any
exact `λ`. Binary64 is used only to build grids, choose formula branches and seed searches; each such use is
followed by exact or interval checks, so no uncertified floating-point bound remains.

Controls:
* the piece sums for `∫ g` contain the closed form `G1(5/4)` (PC);
* the two enclosures `λA` and `π − 2I` of `Θ` must intersect, and the code fails safe if they do not.

### B.5 Enclosure over `λ`-boxes, tails, and uniformity

Let `λ_j` (`j = −768, …, 896`) be the binary64 approximations of `2^{j/64}`, embedded exactly in Arb. They
are exact at integral powers of two, so `λ_{−768} = 2^{−12}` and `λ_{896} = 2^{14}`. The argument uses only
that the nodes are exact, positive and strictly increasing, and the code checks this exactly (line B2).
On `[λ_a, λ_b]`, B.3 bounds every ingredient by values at the endpoints:

* `A ∈ [A(λ_b), A(λ_a)]` and `Θ ∈ [Θ(λ_a), Θ(λ_b)]`, clamped to `[0, π]`;
* `C ∈ [C(λ_a), C(λ_b)]`, `B ∈ [B(λ_a), B(λ_b)]` and `I ∈ [I(λ_b), I(λ_a)]`;
* `sinc` and `cos` are decreasing on `[0, π/2]`.

Each form of `ρ` is then evaluated in interval arithmetic over the box, with independent balls for `n`,
`s` and `λ` (conservative). The small form is used for `λ ≤ 4`, the large form for `λ ≥ 1/4`, and both
are intersected where they overlap. Disjoint enclosures would fail safe.

Tails:
* `[0, λ_min]`: `A ∈ [A(λ_min), G1]`, `C ∈ [G1, C(λ_min)]` and `Θ ∈ [0, Θ(λ_min)]`.
* `[λ_max, ∞]`: `t = 1/λ ∈ [0, 1/λ_max]`, `I ∈ [0, I(λ_max)]`, `B ∈ [B(λ_max), G_{−1/2}]` and
  `C ∈ [C(λ_max), G_{−1/2}]`.

Since `λ ↦ Θ(λ)` is a bijection onto `(0, π)`, this covers every `θ ∈ (0, π)`. It gives constants with
`c1 ≤ ρ(θ) ≤ C2` uniformly in `θ`, and the pointwise bound implies (1.7).

`q` enters through closed `q`-boxes of width `1/96` covering `[2, 7/3]`, with `N = [n_a, n_b]` and
`S = [1/n_b, 1/n_a]` as independent balls. Every bound holds for every `q` in the box, so uniformity as
`q → 2+` is automatic. `q = 2` itself lies in the first box and is harmless: there `b_col` is
Rutherford's kernel exactly.

### B.6 Result (cert/gateB_3d.py; M = 256, 64 λ-points per octave; 37 s)

On each of the 32 `q`-boxes, `lo(c1/C2) · lo(Λ_R over the s-box) ≥ hi(γ²/4)` is a PASS line.

* Certified `c1/C2 ≥ 0.8431`. The minimum is at `q ∈ [37/16, 223/96]`; the value is 0.8936 at
  `q ∈ [2, 193/96]`.
* The certified lower bounds for `Λ_R` per `q`-box run from 4.7897 (at `q → 7/3`) to 5.4410 (at
  `q → 2`).
* The products give `Λ_{b_col} ≥ 4.0391` for every `q ∈ (2, 7/3]`, against `γ²/4 ≤ 2.2501`. The required
  ratio is at most 0.4136, so the margin is a factor of more than 2.

Negative controls, each detected as a failure:
* NC1: the generic `Λ = 1` fails on every box;
* NC2: a wrong reference exponent `s − 1/20` gives an unbounded ratio, so the ratio is 0;
* NC3: demanding more than the float value of `c1/C2` plus 0.005 is refused at four sample `q`;
* NC4: the wrong Rutherford constants are refuted;
* NC5: the false bound `Λ_R ≥ 4.81` is refused.

Robustness (B4): `Λ_local = 11/2` is the constant of ISV Thm 9.4, which ISV credit to Ji. With the
earlier 3D value 4.73 of Guillen–Silvestre (ISV lines 1625–1626), so that `Λ_R ≥ 3Φ(9.46)/Φ(6)`, every `q`-box still passes:
`Λ_R ≥ 4.2624`, and `(c1/C2)Λ_R − γ²/4 ≥ 1.9379` (a difference, not a ratio).

The run uses `python -I -O` (no `assert` statements are used), and `run_all.sh` replays it
byte-identically apart from the TIME lines.

**Theorem B (computer-assisted).** For every `q ∈ (2, 7/3]`, the 3D angular kernel of the repulsive
potential `ψ0 r^{1−q}/(q−1)` satisfies `Λ_b ≥ 4.039 > 9/4 ≥ γ²/4`. With ISV's analytic bound
`Λ_b ≥ 1 ≥ γ²/4` for `q ≥ 7/3` (`d − 2 = 1`, Prop. 7.11), the hypothesis of ISV Theorem 1.2 holds for
every `q > 2` in 3D. This replaces ISV App. A.2; Du (arXiv:2612.36337v1, Lemma A.1) had already replaced
it by an analytic proof for `2 < q ≤ 3`, and Theorem B is an independent proof with sharper constants.

## Part C. The 2D certificate, `q ∈ (3/2, 901]` (cert/gateC_2d.py, cert/gateC_kernel2d.py)

Here `n = q − 1`, `s = 1/(2n)` and `γ = (q−3)/(q−1) = 1 − 4s`; we need `Λ_b ≥ (1 − 4s)²/4`. In 2D,
`b_col = −dp/dθ = 2s ε^{−1−2s} ε_λ / Θ_λ`, with no `sin Θ` factor. With `s n = 1/2`, the ratio
`ρ2 := b_col / sin(θ/2)^{−1−2s}` has two forms:

* small form: `ρ2 = 2s (A/2)^{1+2s} sinc(Θ/2)^{1+2s} (1+λ)^{2s} (1 + λn/2) / C`;
* large form: `ρ2 = 2s (1 + 1/λ)^{2s} (1/λ + n/2) cos(I)^{1+2s} / C`.

Limits: `ρ2(0+) = s G1^{2s}/4^s` and `ρ2(∞) = 1/(2 G_{−1/2})`. At `q = 2`, `ρ2 ≡ 1/4`; at `q = 3`
(`g ≡ 1`) there is a closed form. Both are checked as positive controls (C1).

For `n > 2` we have `g ≥ 1` and `C` becomes non-increasing. Since `C` is monotone in `λ` for each fixed
`n`, the code uses the hull of the endpoint values, which is valid for every `n`.

**References and their Λ** (each is subordinate, so Prop. 9.3 applies with `d = 2` and `Λ_local = 4`,
by Lemma L and §0):

1. `R_s = sin(θ/2)^{−1−2s}` on `S¹`. This is Lemma S with `n_sphere = 1`, giving
   `Λ ≥ 2 Φ_s(8)/Φ_s(4)`.
2. The mixture `b0 = R_s + R_{1/2}`. By Lemma S its weight is `ω_s + ω_{1/2} ≥ 0`, and Lemma A1 gives
   `Φ0 = K_{1,s} Φ_s + K_{1,1/2} Φ_{1/2}` with `Φ_{1/2}(μ) = √μ` and `K_{1,1/2} = 4π`. Hence
   `Λ ≥ 2[Φ_s(8) + ν√8]/[Φ_s(4) + 2ν]`, where `ν = K_{1,1/2}/K_{1,s} = 2√π Γ(1/2+s)/|Γ(−s)|`. The ratio
   is `b/b0 = ρ2 / (1 + sin(θ/2)^{2s−1})`.
3. `P_s(θ) = Σ_k |θ + 2πk|^{−1−2s}`, the kernel of `(−Δ)^s` on `S¹` (weight `c_s t^{−1−s}`). ISV
   Cor. 9.10 (line 1769) gives `Λ ≥ Λ_local^s d^{1−s} = 2^{1+s}`.
   * Write `P_s = θ^{−1−2s}(1 + θ^{1+2s} Z(θ))`, where
     `Z = (2π)^{−1−2s}[ζ(1+2s, 1 + θ/2π) + ζ(1+2s, 1 − θ/2π)]` (Hurwitz zeta).
   * `Z` is increasing on `[0, π]`: it is even and convex in `θ/2π`.
   * `P_s` is decreasing on `(0, π)`: pair the terms `k` and `−k−1`.
   * The identity `P_{1/2} = 1/(4 sin²(θ/2))` is checked as a positive control.

**Comparison.** For `R_s` and `P_s` the code uses ISV's symmetrised (1.7):

`(b(θ) + b(π−θ))/(b0(θ) + b0(π−θ)) = w ρ(θ) + (1 − w) ρ(π − θ)`, with `w = b0(θ)/(b0(θ) + b0(π−θ))`.

* For `R_s`, `w = 1/(1 + tan(θ/2)^{1+2s})`, which is non-increasing.
* For `P_s`, `w = 1/(1+Q)` with `Q` increasing.
* The ratio is linear in `w` and increasing in both values of `ρ`, so its extremes over a box are at the
  ends of the `w`-range. The partner values `ρ(π − θ)` are taken over every `λ`-box whose `Θ`-range
  meets `[π − b, π − a]`.
* That window search is complete only if the `Θ`-ranges are non-decreasing in the box index. The code
  verifies this with exact comparisons and otherwise falls back to ratio 0 (line C7).

The mixture uses the pointwise comparison.

**Sharper enclosures.** The mesh is graded, with nodes `φ_k = (π/2)(k/M)²`; it is valid by the same
piecewise-monotone argument. Each integral is also enclosed through a control variate with exact
anchors `G1` and `G_{−1/2}`, and the two enclosures are intersected; disjoint enclosures fail safe.

* `A = G1 − ∫(g − F_A)`, where `g − F_A ≥ 0` is increasing in `g`.
* `Θ_λ = G1 − ∫ g(1 − (1+λg)^{−3/2})`, increasing in `g`.
* With `τ = 1/λ`: `I = λ^{−1/2}[G_{−1/2} − ∫(g^{−1/2} − (g+τ)^{−1/2})]`, decreasing in `g`.
* `Θ_λ = λ^{−3/2}[G_{−1/2} − ∫(g^{−1/2} − g(g+τ)^{−3/2})]`, decreasing in `g`.

The signs and monotonicities were checked by hand. Since `G1` is non-decreasing in `n`, it is enclosed
by its values at the two ends of the `n`-ball.

**Result** (M = 256 graded pieces, 64 λ-points per octave; 1030–1100 s per run):

| q range | reference, comparison | boxes | min certified c1/C2 | Λ lower bounds |
|---|---|---|---|---|
| (3/2, 8/5] | `R_s + R_{1/2}`, pointwise | 20 | 0.698127 | 3.3516 – 3.9382 |
| [963/640, 1459/64] ≈ [1.5047, 22.797] | `R_s`, symmetrised | 129 | 0.090713 | 2.2681 – 3.9666 |
| [20, 901] | `P_s`, symmetrised | 61 | 0.124428 | 2.0007 – 2.0332 |

**Theorem C (computer-assisted).** In 2D the hypothesis `|γ| ≤ 2√Λ_b` of ISV Theorem 1.2 holds for
every `q ∈ (3/2, 901]`.

The per-`n` enclosure of this part degrades as `n` grows: its mesh is graded towards `φ = 0`, so near
`φ = π/2` the pieces have length about `π/M` (0.012 for `M = 256`), comparable with the boundary-layer
width `n^{−1/2}` of `g` (0.033 at `n = 900`). The certified `P_s` ratio falls from 0.624 at `q = 20` to
0.1244 at `q = 901`, while the float value (float/ext2d_probe.py) only falls from 0.91 to 0.75. The range `q ≥ 901` is covered uniformly in
Part E.

Two obstructions at the ends of the ranges:
* With `R_s` alone the end `q → 3/2` is blocked by the reference itself, not by the enclosures. In floats
  the optimal symmetrised ratio tends to about 0.551, below the 0.5625 needed. Control NC4 confirms that
  the certificate refuses the box `[3/2, 1.501]`; this is a refusal, not a proof that the ratio is too
  small. The mixture `R_s + R_{1/2}` removes the obstruction.
* The `R_s` range ends because the float ratio drops below the requirement near `q ≈ 23`.

## Part E. 2D, every `q ≥ 901`, uniformly in `q` (cert/gateC_ext2d.py)

Here `n = q − 1 ≥ N0 = 900`, `t := 1/n = 2s` and `γ = 1 − 2t`. With `ε = λ(1+λ)^{(n−2)/2}` (Part B.1),
the 2D kernel of Part C is

`b(Θ(λ)) = 2s ε^{−1−2s} ε_λ / Θ_λ = (1+λ)^{−3/2+t} λ^{−t} (t/λ + 1/2) / Θ_λ`.

Reference `b0 = t P_s` with `Λ_{P_s} ≥ 2^{1+s}` (ISV Cor. 9.10). Since `γ² < 1` and `2^{1+s} > 2`, it
suffices that the symmetrised ratio `r(θ) = N/D`, with `N = b(θ) + b(π−θ)` and `D = tP_s(θ) + tP_s(π−θ)`,
satisfies `c1 ≤ r ≤ C2` on `(0, π/2]` with `c1/C2 ≥ 1/8`: then `Λ_b ≥ (c1/C2) 2^{1+s} > 1/4 > γ²/4`.

### E.0 Facts about `g_n` (`n ≥ 2`)

With `u = sin² φ` and `m = n/2`, `g_n = (1 − u^m)/(1 − u)`, the mean of `m x^{m−1}` over `[u, 1]`.
1. `1 ≤ g_n ≤ min(G, n/2)`, where `G := sec² φ` (because `u^m ≤ u`, and `1 − u^m ≤ m(1 − u)`).
2. `g_n` is non-decreasing in `φ` and in `n` (strictly increasing in both when `n > 2` and `0 < φ < π/2`).
   Hence `g_{N0} ≤ g_n ≤ G` for every `n ≥ N0`.
3. Consequences. `I` decreases in `g`, so `I(λ; ∞) ≤ I(λ; n) ≤ I(λ; N0)`, where
   `I(λ; ∞) = arcsin((1+λ)^{−1/2})` (substitute `x = sin φ`), so that `Θ(λ; n) ≤ 2 arctan √λ`.
   `A = Θ/λ ≤ G1 := ∫ g_n` (the weight `2/(u(1+u)) ≤ 1`). `A` and `Θ_λ` are non-increasing in `λ`;
   `C := (1+λ)^{3/2} Θ_λ` is non-increasing in `λ` because `g ≥ 1`; and
   `V := λ^{3/2} Θ_λ = ∫ g (1/λ + g)^{−3/2} dφ` is non-decreasing in `λ`.
4. `G1 ≤ √(n/2 − 1) + (n/2) arcsin √(2/n) ≤ ((1 + π/2)/√2) √n` (integrate `min(G, n/2)`).

### E.1 Bounds for `Θ_λ` (Lemma E1)

For every `λ > 0`: `Θ_λ^∞ − λ^{−3/2}/(n+1) ≤ Θ_λ(λ; n) ≤ λ^{−3/2} G_{−1/2}(n)`, where
`Θ_λ^∞ = 1/((1+λ)√λ)` and `G_{−1/2}(n) = ∫ g_n^{−1/2} ≤ G_{−1/2}(N0)` for `n ≥ N0`.

*Proof.* Write `g = (1 − e)G` with `e = sin^n φ`. Since `g ≤ G`, `g(1+λg)^{−3/2} ≥ (1−e) G (1+λG)^{−3/2}`.
With `v = tan φ`, `∫ G(1+λG)^{−3/2} dφ = ∫_0^∞ (1 + λ + λv²)^{−3/2} dv = 1/((1+λ)√λ)`, and
`∫ e G (1+λG)^{−3/2} dφ ≤ λ^{−3/2} ∫_0^∞ (v²/(1+v²))^{n/2} (1+v²)^{−3/2} dv`. With `u = 1/(1+v²)` the last
integral is `½ ∫_0^1 (1−u)^{(n−1)/2} du = 1/(n+1)`. The upper bound uses `(1+λg)^{−3/2} ≤ (λg)^{−3/2}`. ∎

### E.2 The tail `λ ≥ Λ` (Lemma E2)

`b = ½ W(λ) (1 + 1/λ)^t (1 + 2t/λ) / V(λ)` with `W = (λ/(1+λ))^{3/2}`, and by Lemma E1
`λ/(1+λ) − 1/(n+1) ≤ V ≤ G_{−1/2}(n)`. Hence, for `λ ≥ Λ` and `t ≤ t0 = 1/N0`,

`½ (Λ/(1+Λ))^{3/2} / G_{−1/2}(N0) ≤ b ≤ ½ (1 + 1/Λ)^{t0} (1 + 2t0/Λ) / (1 − (1 + 1/Λ)/(N0 + 1))`.

### E.3 The grazing region `λ ≤ λ* = 1/16` (Lemma E3)

Split `b = b1 + b2` with `b1 = t λ^{−1−t} (1+λ)^{−3/2+t}/Θ_λ` and `b2 = (λ/2t) b1 = ½ (1 + 1/λ)^t / C`.
Since `θ = λA`, `Q := b1/(t θ^{−1−t}) = A^t (1+λ)^t · A/C`. Put `x = λg`, `F_A(x) = 2(1 − (1+x)^{−1/2})` and
`F_C(x) = x(1+x)^{−3/2}`, so `λA = ∫F_A`, `λΘ_λ = ∫F_C`, and `F_A/F_C = r(x) := 2(1+x)/(1 + √(1+x))`, which
increases from `r(0) = 1`.
1. `A/C ≥ (1+λ)^{−3/2}` (from `r ≥ 1`). With `A ≥ 1` (true for `λ ≤ λ*`, see E.5) and `t ≥ 0`, `Q ≥ (1+λ)^{−3/2}`.
2. If `λn/2 ≤ X`, then `λg ≤ X` everywhere and `A ≤ r(X) C (1+λ)^{−3/2} ≤ r(X) C`.
3. If `2X/n ≤ λ ≤ λ* ≤ X` and `κ := 1 − (1+λ*)/(2X) > 0`, then
   `A/C ≤ r(X) + 2 (arcsin z*/z*) X^{−1/2}/κ` with `z* = √(λ*/X)`.
   Split `[0, π/2]` into `{λg ≤ X}`, where `F_A ≤ r(X) F_C`, and `{λg > X}`, where `F_A ≤ 2`; the latter
   lies in `{G > X/λ}`, of measure `arcsin √(λ/X)`. So `A ≤ r(X) C + 2 arcsin(√(λ/X))/λ`. By Lemma E1,
   `C ≥ λ^{−1/2} (1+λ)^{1/2} [1 − (1+λ)/(λ(n+1))] ≥ λ^{−1/2} κ`, because `λ(n+1) > 2X`. Finally
   `arcsin z/z` is increasing.
4. `A^t (1+λ)^t ≤ K_t := (((1 + π/2)/√2) √N0)^{1/N0} (1 + λ*)^{1/N0}` for `n ≥ N0`, by E.0(3–4) and
   because `(c√n)^{1/n}` is decreasing in `n ≥ 3` when `c ≥ 1` (the derivative of its logarithm has the
   sign of `1/2 − log c − (1/2) log n`).
5. For `t ≤ λ ≤ λ*`: `b2 ≤ ½ (1 + N0)^{1/N0} / C(λ*)` (C non-increasing; `(1 + 1/λ)^t ≤ (1+n)^{1/n}`,
   decreasing in `n`), and `C(λ*) ≥ (1+λ*)^{3/2} [Θ_λ^∞(λ*) − λ*^{−3/2}/(N0+1)]` by Lemma E1.

### E.4 The reference (Lemma E4)

For `θ ∈ (0, 2π)`, `t P_s(θ) = t θ^{−1−t} + (2π)^{−1−t} [Z(1 + θ/2π) + Z(1 − θ/2π)]` with
`Z(a) := t ζ(1+t, a)`, and the integral test gives `a^{−t} ≤ Z(a) ≤ a^{−t} + t a^{−1−t}` for every `t > 0`.
These bounds are evaluated with `t` a ball `[0, 1/N0]`, so no pole of `ζ` is met. `P_s` is a sum of convex
functions on `(0, 2π)`, so `D` is convex and symmetric about `π/2`: it is decreasing on `(0, π/2]` with
minimum `D(π/2)`. Set `R(θ) := D(θ) − t θ^{−1−t} > 0`.

**Mediant inequality.** For positive `a_i, b_i`, `min a_i/b_i ≤ Σa_i/Σb_i ≤ max a_i/b_i`.

### E.5 Assembly

Fix `n ≥ N0` and `θ ∈ (0, π/2]`; then `θ = Θ(λ; n)` for exactly one `λ`.

**Region G (`λ ≤ λ*`).** Then `θ ≤ Θ(λ*; n) ≤ 2 arctan(1/4) =: θ_G < π/2`, and `π − θ = Θ(λ'; n)` with
`λ' > λ*` (region H). `A ≥ A(λ*) = Θ(λ*; n)/λ* ≥ 7.64`.
* Lower bound: `r ≥ (b1 + b(π−θ))/(tθ^{−1−t} + R) ≥ min(Q, b(π−θ)/R) ≥ min((1+λ*)^{−3/2}, b_lo/R_hi)`, where
  `b_lo` is the least lower bound of `b` over the region-H boxes whose `Θ`-range meets `[π − θ_G, π]` and
  `R_hi` bounds `R` on `[0, θ_G]`.
* Upper bound, `λ ≤ t`: `r ≤ max((b1 + b2)/(tθ^{−1−t}), b(π−θ)/R)` and `(b1 + b2)/(tθ^{−1−t}) = Q(1 + λ/2t)
  ≤ (3/2) K_t r(1/2)` (E.3(2) with `X = 1/2`).
* Upper bound, `t ≤ λ ≤ λ*`: `r ≤ max(Q, (b2 + b(π−θ))/R)`, with `Q ≤ K_t × [r(5/2) + 2(arcsin z*/z*)
  (5/2)^{−1/2}/κ]` (E.3(2) or (3) with `X = 5/2`, `κ = 1 − (17/16)/5`), and `b2` from E.3(5).

**Region H (`λ ≥ λ*`): enclosures valid for every `n ≥ N0` at once.**
* `φ`-mesh `φ_k = (π/2)(1 − (1 − k/M)²)`, `M = 3000`, graded towards `π/2`, where the boundary layer of
  width `n^{−1/2}` lies. On `[φ_k, φ_{k+1}]`, every `g_n` with `n ≥ N0` lies in `[g_{N0}(φ_k), G(φ_{k+1})]`
  (E.0(2)); `G(π/2) = +∞` is allowed.
* `I(λ; n) ≤ Σ Δφ_k (1 + λ g_{N0}(φ_k))^{−1/2}` and `I ≥ arcsin((1+λ)^{−1/2})`.
* `Θ_λ(λ; n) ≤ Σ Δφ_k max{x(1+λx)^{−3/2} : x ∈ [g_{N0}(φ_k), G(φ_{k+1})]}` (unimodal, peak `2/λ`), and the
  lower bound of Lemma E1; also `G_{−1/2}(N0) ≤ Σ Δφ_k g_{N0}(φ_k)^{−1/2}`.
* `λ`-grid: the binary64 values of `2^{j/32}` from `2^{−4} = λ*` to `2^{24}` (exact, positive, increasing,
  exact ends; line C8.0), then the tail by Lemma E2.
* On `[λ_a, λ_b]`: `Θ ∈ [π − 2 I_hi(λ_a), π − 2 I(λ_b; ∞)]`. `b` is enclosed in two ways and the results
  are intersected: `b = bnum(λ)/Θ_λ` with `bnum = (1+λ)^{−3/2} (1 + 1/λ)^t (t/λ + 1/2)` and `Θ_λ` both
  decreasing; and `b = ½ W (1 + 1/λ)^t (1 + 2t/λ)/V` with `W` and `V` increasing. `t ∈ [0, 1/N0]` is a ball.
  Line C8.3a checks that every box, the tail box included, has finite ends, `θ_lo ≤ θ_hi` and `b_lo ≤ b_hi`.
* For each box whose `Θ`-range meets `(0, π/2]`, the partner values are the hull of `b` over every box whose
  `Θ`-range meets `π − (that range)`, found by scanning all boxes (no ordering is assumed), and `D` is
  bounded at the ends by Lemma E4 (with `D(π/2)` as the lower bound if the range reaches `π/2`).

### E.6 Result (cert/gateC_ext2d.py; 897 λ-nodes, M = 3000; 4.7 s)

| quantity | certified value |
|---|---|
| region H, `r` | [0.9393, 1.1372] (129 primary boxes) |
| region G, lower | `min((17/16)^{−3/2} ≥ 0.9130, b_lo/R_hi ≥ 0.7573) = 0.7573`; `b_lo ≥ 0.48321`, `R ≤ 0.63804` |
| region G, upper | `max(2.0319, 4.0697, 0.9842) = 4.0697`; `b2 ≤ 0.1246`, `C(1/16) ≥ 4.0453` |
| `c1/C2` | ≥ 0.1860 > 1/8 for every `n ≥ 900` |
| `Λ_b` | ≥ 0.3721 > 1/4 > `γ²/4` |

The region-G constant 4.0697 comes from the analytic Lemma E3, which is crude: in floats the quantity `Q`
lies in `[1.00, 2.00)` for `n` from 900 to `10^7`, and the true symmetrised `c1/C2` is about 0.75 at
`n = 900` and tends to `1/√2` as `n → ∞` (float/ext2d_probe.py; not part of the proof).

Checks and controls:
* C8.3a: every box for `λ ≥ 1/16`, the tail box included, has finite ends and non-empty `θ`- and `b`-ranges.
* C8.8: per-`n` enclosures from the Part C code (`n = 900, 4000`; `λ = 1/4, 1, 16`) meet the uniform ones.
* NC8a: those per-`n` values of `Θ_λ`, scaled by 1.05, miss the uniform enclosure at every check point, so
  the comparison C8.8 can fail.
* NC8b: the kernel multiplied by `(θ/π)²` fails the `1/8` test (certified `c1/C2 ≥ 0.0660` only).
* NC8c: demanding `c1/C2 ≥ 0.71` is refused.
* NC8d: Lemma E3(3) with `X = 1/2` is refused by its guard `κ > 0`.
* NC8e: a planted box with its `θ`-range, or its `b`-range, reversed is rejected by C8.3a.

**Theorem C′ (computer-assisted).** In 2D the hypothesis `|γ| ≤ 2√Λ_b` of ISV Theorem 1.2 holds for every
`q ≥ 901`, uniformly: `Λ_b ≥ 0.372 > 1/4 > γ²/4`. With Theorem C, it holds for every `q > 3/2`.

*Dependence on `Λ_local`.* Cor. 9.10 gives `Λ_{P_s} ≥ Λ_local^s d^{1−s}`. For `q ≥ 901` the step above needs
only `Λ_local ≥ 1`: then `Λ_{P_s} ≥ 2^{1−s} ≥ 2^{1−1/1800} > 1.999` and `Λ_b ≥ 0.1860 × 1.999 > 0.37`.
Lemma L proves (9.2) in 2D with `Λ_local = 4`, the optimal constant. Theorem C (`q ≤ 901`) uses this
value with less room to spare.
