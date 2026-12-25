# Formal proofs (Lean 4 + Mathlib)

Machine-checked versions of results in Appendix AB and in the theory of the M6 test: the
deterministic cores and, for Proposition E.2, the Gaussian tail. Lean `v4.35.0`, Mathlib tag `v4.35.0` (see `lean-toolchain`,
`lakefile.toml`). CI: `.github/workflows/lean.yml` builds the library and fails on any
`sorry`, `admit` or `axiom`; `formal/AxiomCheck.lean` prints the axioms each theorem uses, and
CI fails unless every line lists exactly `propext`, `Classical.choice`, `Quot.sound` (the
standard ones of Mathlib).

Build locally: `cd formal && lake exe cache get && lake build`.

## Status labels (rule 31)

A Lean proof is strong verification of the **formal statement**. It does not replace the
independent review nor the director's review of the results that support the contribution,
and it covers only what the formal statement says. Each row lists what the formal statement
leaves out or changes with respect to the written one.

| Result | Lean file / theorem | What is formalized | Left out / changed |
|:--|:--|:--|:--|
| AB.A.9 (P carries no first-order term; F3) | `PPolarization.lean`: `pAmplitude_cross_eq_zero`, `kappa_P_eq_zero` | For any fixed vector `u`, any `n_src`, `c` and any two 3x3 tensors, the cross product of the two P amplitudes is 0, so `κ_iP = 0` | The far-field form of the operator is an input (definition), not derived from elastodynamics |
| E.2, null gain at fixed times | `M6NullGain.lean`: `gain_null_eq`, `gain_null_pivotal` | With `P₁`, `P₂` orthogonal projectors and the signal in both classes, `RSS₁(μ+ε) − RSS₂(μ+ε) = εᵀ(P₂−P₁)ε` for every ε | Fixed times only (the search inflation is not covered, as in E.2) |
| E.2, mean | `M6NullMean.lean`: `integral_quadForm`, `integral_gain_null`, `trace_mul_sum_vecMulVec`, `trace_eq_lambda_mul_card` | `E[gain] = tr((P₂−P₁)Cᵀ)` for any noise law with second moments `C`; `tr(C P) = ∑_k q_kᵀCq_k`, and `= λ_r dim P` when each basis vector gives `λ_r` | That each column gives exactly `λ_r = rᵀCr/rᵀr` (stationary noise, separated pulses away from the edges) is a hypothesis |
| E.2, tail (Laurent–Massart) | `LaurentMassart.lean`: `laurent_massart_upper`, `laurent_massart_lower`; `M6NullTail.lean`: `gain_tail_eigen`; `GaussianRotation.lean`: `rotation_iid`, `quadForm_eigen`, `gain_null_tail`, `gain_null_tail_rss`; `LogBounds.lean` | For `X` i.i.d. `N(0,1)` and `λ ≥ 0`: `P(∑λ(X²−1) ≥ 2√(vτ) + 2aτ) ≤ e^{−τ}` and `P(∑λ(X²−1) ≤ −2√(vτ)) ≤ e^{−τ}`, with `v = ∑λ²`, `a ≥ max λ`. Orthonormal combinations of i.i.d. `N(0,1)` are i.i.d. `N(0,1)`, and `xᵀBx = ∑λ_j⟨u_j,x⟩²`. Hence, for noise `ε = L X` (covariance `C = LLᵀ`) and projectors `P₁, P₂` containing the signal, `P(RSS₁ − RSS₂ ≥ tr((P₂−P₁)C) + 2√(v⁺τ) + 2aτ + 2√(v⁻τ)) ≤ 2e^{−τ}`, with `λ_j` the eigenvalues of `Lᵀ(P₂−P₁)L` | Gaussian noise with a square factor `L` (any covariance `C = LLᵀ`; Lean takes `L`, not `C`). The bound is the signed form for eigenvalues of both signs (two Laurent–Massart tails and a union bound, hence the factor 2); constants checked in review against the written E.2: identical. Fixed times only (no search inflation). `v⁺ > 0` and `v⁻ > 0` are assumed (each alone is not needed for truth, see `Controls3.lean`); at least one `λ_j ≠ 0` is needed, since with `λ = 0` the bound fails (`tail_needs_some_weight`) |
| AB.C.1, deterministic part, complete | `CappedScore.lean`: `readingMap_lipschitz`, `readBlocks_lipschitz`, `blockRadial_lipschitz`, `tailFunction_lipschitz`, `read_le_tailFunction`; `ReadingContraction.lean`; `RadialMap.lean` | In Euclidean spaces: the reading (rows of norm ≤ 1, disjoint supports) is 1-Lipschitz from the white noise; the block-wise radial map is 1-Lipschitz for the identity, the cap and the logarithmic map `ℓ_c`; `Q†` is a contraction; so `F(z) = max_s ‖Q† φ(A_s z)‖` is 1-Lipschitz, and the score at any data-dependent reading is `≤ F` | The radial lemma uses `0 ≤ r(t) ≤ t` and `r` 1-Lipschitz instead of the written constant `max(sup r', sup r(t)/t)` (equivalent for the three maps used). Gaussian concentration is formalized with the sharp constant `1/2`, and the tail of the maximum is the written one (row "AB.C.1, full tail, sharp constant"); `E f_s ≤ √6` is formalized in the row "AB.C.1 / AA.9.5, second moment" |
| Gaussian concentration (TIS type), Maurey–Pisier constant | `GaussConcentration.lean`: `gaussian_concentration`, `lintegral_exp_diff_le`, `lintegral_exp_centered_le`, `stdGaussian_prod_rot`, `ae_differentiableAt_stdGaussian` | For the standard Gaussian on any finite-dimensional real inner product space and `F` 1-Lipschitz: `E exp(λ(F − EF)) ≤ exp(λ²π²/8)` and `P(F ≥ EF + t) ≤ exp(−2t²/π²)`, `t ≥ 0`. Proof by rotation of an independent pair, Rademacher's theorem and the fundamental theorem of calculus along the path | The constant is `2/π²`. Kept as an independent, shorter proof; the sharp constant is in the row "Gaussian concentration, sharp constant" |
| Maximal inequality and AB.C.1, full tail | `GaussMax.lean`: `integral_sup'_le`, `integral_sup'_le_of_nonpos`, `max_lipschitz_tail`, `readScore_lipschitz`, `abc1_tail` | `E max_s Y_s ≤ m + √(2v log N)` for sub-Gaussian `Y_s` (no independence). For the readings of AB.C.1: `P(σ_φ ≥ μ₀ + (π/2)√(2 log N) + (π/2)√(2 log(1/p))) ≤ p` at any data-dependent reading | Factor `π/2` in both terms instead of 1 (from the constant above). `E f_s ≤ μ₀` is a hypothesis; the written `μ₀ = √6` (second moments of the transformed blocks) is not formalized. With `n_b = 14`, `L = 9`, `p = 10⁻⁴` the formal bound is about 21.5 against 14.59 written |
| Gaussian integration by parts (Stein) | `GaussStein.lean`: `stein_real`, `stein_unit`, `indep_split`; `GaussSharp.lean`: `stein_vec` | `E[X g(X)] = E[g'(X)]` for `X ~ N(0,1)` and `g` Lipschitz (`g'` = `deriv g`, defined almost everywhere). On any finite-dimensional real inner product space, `E[⟪v, W⟫ g(W)] = E[Dg(W) v]` for `W` standard Gaussian, `g` Lipschitz and any vector `v` | — |
| Gaussian concentration, sharp constant | `GaussSharp.lean`: `cov_exp_le`, `mgf_le_of_bounded`, `mgf_le`, `gaussian_concentration_sharp` | For `F` 1-Lipschitz: `E e^{λF} ≤ e^{λ EF + λ²/2}` (`λ ≥ 0`) and `P(F ≥ EF + t) ≤ e^{−t²/2}` (`t ≥ 0`), the Tsirelson–Ibragimov–Sudakov bound used in the written AB.C.1. Proof: `Cov(e^{λF}, F) = ∫₀^{π/2} cos θ E⟪∇e^{λF}(X), ∇F(Z_θ)⟫ dθ ≤ λ E e^{λF}` (rotation of an independent pair and Stein in the second variable), then the differential inequality for `log E e^{λF}`, first for bounded `F` and then by truncation | No Ornstein–Uhlenbeck semigroup or log-Sobolev inequality is used. The constant `1/2` of the MGF bound cannot be improved (`mgf_le_tight`: equality for `F(x) = x`); optimality of the tail constant is not formalized |
| AB.C.1, full tail, sharp constant | `GaussMaxSharp.lean`: `lintegral_exp_centered_sharp`, `max_lipschitz_tail_sharp`, `abc1_tail_sharp` | For the readings of AB.C.1: `P(σ_φ ≥ μ₀ + √(2 log N) + √(2 log(1/p))) ≤ p` at any data-dependent reading, as written | `E f_s ≤ μ₀` is a hypothesis here; `abc1_tail_six` (next row) removes it with `μ₀ = √6`. With `n_b = 14`, `L = 9`, `p = 10⁻⁴` the formal bound equals the written 14.59 |
| AB.C.1 / AA.9.5, second moment (`E f_s ≤ √6`) | `GaussSecondMoment.lean`: `stdGaussian_flip`, `wcomp_flip`, `integral_wcomp_cross`, `integral_wcomp_sq_le`, `integral_inner_sq_le`, `integral_readScore_sq_le`, `integral_readScore_le`, `abc1_tail_six` | For white Gaussian noise, readings with rows of norm `≤ 1` on disjoint supports and a good radial map (identity, cap, logarithmic): the transformed components are uncorrelated (a sign flip of the samples read by one component negates that component only, and the noise law is flip-invariant), each has `E w_j² ≤ ‖a_j‖² ≤ 1`, so `E⟪u, W⟫² ≤ ‖u‖²`; with `‖Q y‖ ≤ ‖y‖`, Parseval gives `E‖Q† W‖² ≤ dim F` and Jensen `E‖Q† W‖ ≤ √(dim F)`. With `dim F ≤ 6`: `P(σ_φ ≥ √6 + √(2 log N) + √(2 log(1/p))) ≤ p` with no mean hypothesis (`abc1_tail_six`) | Lean takes `‖Q y‖ ≤ ‖y‖` and `dim F ≤ 6` instead of the written `Q_h ∈ ℝ^{3n_b×6}` with orthonormal columns (which implies both). The second-moment bound is attained (`score_sq_tight`), so `dim F` cannot be lowered |
| AA.9.1 (contraction) | `CappedScore.lean`: `norm_adjoint_le`, `norm_adjoint_sub_le`, `norm_sum_smul_le` | `‖Q†a‖ ≤ ‖a‖` and `|‖Q†a‖ − ‖Q†b‖| ≤ ‖a−b‖` whenever `‖Qy‖ ≤ ‖y‖`, which holds for pairwise orthogonal columns of norm ≤ 1 (orthonormal or zero) | — |
| AA.9.2 (influence of one block) | `influence_le`, `score_sub_le_blocks` | `|σ(v) − σ(v')| ≤ r(‖v_b‖) + r(‖v'_b‖)`; for several blocks, `√(∑_{k∈D}(r‖v_k‖ + r‖v'_k‖)²)` | Corollaries (a)-(c) of AA.9.2 (the cap bound `2c`, the logarithmic bound with `M`, unboundedness for the identity) are not formalized; (a) is the special case `m = 1` of `cap_contamination` |
| AA.9.3 (saturation bound, first claim) | `cap_score_le` | `σ_{r_c}² ≤ n_b c²` | The amplitude-free formula under full saturation is not formalized |
| AA.9.5(c) (contamination) | `cap_contamination` | With at most `m` contaminated blocks the capped score moves by at most `2c√m` | — |
| AB.A.2 (coincident events are not identifiable) | `Superposition.lean`: `coincident_pair_mem_oneEventClass`, `coincident_pair_margin_zero` | If `G(θ)` is linear in the tensor, the pair signal with `θ₁ = θ₂` lies in the one-event class and its distance to that class is 0 | The testing consequence (Theorem AB.A.1) is not formalized |

Controls (rule 40): `Controls.lean`, `Controls2.lean`, `Controls3.lean` (probabilistic
results; the negative controls bound Gaussian masses from below on explicit intervals) and
`Controls4.lean` (concentration, maximal inequality, AB.C.1 tail) and `Controls5.lean` (Stein,
sharp concentration and its tightness, sharp AB.C.1 tail) and `Controls6.lean` (second moment
`E f_s ≤ √6` and its tightness). Every result in the table has a
positive control (a concrete computation, or an instance with a nonzero `Q` showing the
hypotheses can hold together) and a negative control for each hypothesis listed in the file
headers. Exempt from negative controls, with the reason: `tailFunction_lipschitz` (each of its
hypotheses already has one in the lemma it feeds), the Lipschitz composition and maximum
lemmas, the trace identities (no hypothesis to drop), and in `Controls3.lean` the results
whose only extra hypothesis is a typing dependency (`B` symmetric for its eigenvalues). Three
hypotheses are shown NOT to be needed for truth and are kept only for the proof: `τ > 0`,
measurability (implied by the law), and `v⁺ > 0` or `v⁻ > 0` alone.

Not yet formalized:
- Other results: AB.A.3(a) station decomposition of the timing-tolerant margin; AB.C.3
  (bounded influence implies saturation); AB.C.2 (conditional tail; rotation-invariant laws
  on the sphere); AB.A.1 (Le Cam bound; total variation between Gaussians).
