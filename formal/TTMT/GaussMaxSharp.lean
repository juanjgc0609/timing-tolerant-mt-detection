/-
Copyright (c) 2026 Juan José Gordillo Córdoba. All rights reserved.
Released under Apache 2.0 license.
-/
import TTMT.GaussSharp
import TTMT.GaussMax

/-!
# Maximal inequality and the full tail of Proposition AB.C.1, sharp constant

Same statements as `GaussMax.lean`, with the sharp Gaussian concentration of `GaussSharp.lean`:
the factor `π/2` disappears and the bound is the written one.
-/

open MeasureTheory ProbabilityTheory Real Set Finset

namespace TTMT

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

/-- A 1-Lipschitz function of a standard Gaussian is sub-Gaussian with proxy `1`. -/
theorem lintegral_exp_centered_sharp {F : E → ℝ} (hF : LipschitzWith 1 F) {l : ℝ} (hl : 0 ≤ l) :
    ∫⁻ x, ENNReal.ofReal (exp (l * (F x - ∫ y, F y ∂stdGaussian E))) ∂stdGaussian E ≤
      ENNReal.ofReal (exp (l ^ 2 * 1 / 2)) := by
  set γ := stdGaussian E
  set m := ∫ y, F y ∂γ
  have hi : Integrable (fun x => exp (l * (F x - m))) γ := by
    convert (integrable_exp_lipschitz hF l).const_mul (exp (-l * m)) using 1
    funext x; rw [← exp_add]; ring_nf
  rw [← ofReal_integral_eq_lintegral_ofReal hi (ae_of_all _ fun _ => (exp_pos _).le)]
  refine ENNReal.ofReal_le_ofReal ?_
  have h := mgf_le hF hl
  have e : ∫ x, exp (l * (F x - m)) ∂γ = exp (-l * m) * ∫ x, exp (l * F x) ∂γ := by
    rw [← integral_const_mul]; congr 1; funext x; rw [← exp_add]; ring_nf
  rw [e]
  calc exp (-l * m) * ∫ x, exp (l * F x) ∂γ ≤ exp (-l * m) * exp (l * m + l ^ 2 / 2) :=
        mul_le_mul_of_nonneg_left h (exp_pos _).le
    _ = exp (l ^ 2 * 1 / 2) := by rw [← exp_add]; ring_nf

/-- **Proposition AB.C.1, full tail (sharp constant).** If each of the `N` readings `f_s` is a
1-Lipschitz function of the white noise with mean `≤ μ₀`, then the maximum `F` satisfies
`P(F ≥ μ₀ + √(2 log N) + √(2 log(1/p))) ≤ p` for `0 < p ≤ 1`, as written. -/
theorem max_lipschitz_tail_sharp {σ : Type*} (S : Finset σ) (hS : S.Nonempty) (f : σ → E → ℝ)
    (hf : ∀ s ∈ S, LipschitzWith 1 (f s)) {μ₀ : ℝ}
    (hμ₀ : ∀ s ∈ S, ∫ z, f s z ∂stdGaussian E ≤ μ₀) {p : ℝ} (hp0 : 0 < p) (hp1 : p ≤ 1) :
    (stdGaussian E).real {z | μ₀ + √(2 * log S.card) + √(2 * log (1 / p)) ≤
      S.sup' hS (fun s => f s z)} ≤ p := by
  set F : E → ℝ := fun z => S.sup' hS (fun s => f s z)
  have hF : LipschitzWith 1 F := lipschitz_sup S hS f hf
  have hEF : ∫ z, F z ∂stdGaussian E ≤ μ₀ + √(2 * log S.card) := by
    have h := integral_sup'_le (μ := stdGaussian E) S hS f
      (fun s hs => (hf s hs).continuous.measurable)
      (fun s hs => integrable_of_lipschitz (hf s hs)) (v := 1) one_pos hμ₀
      (fun s hs l hl => lintegral_exp_centered_sharp (hf s hs) hl.le)
    simpa using h
  have hlog : 0 ≤ log (1 / p) := Real.log_nonneg (by rw [le_div_iff₀ hp0]; linarith)
  set t := √(2 * log (1 / p))
  have ht : 0 ≤ t := Real.sqrt_nonneg _
  have hsub : {z | μ₀ + √(2 * log S.card) + t ≤ F z} ⊆
      {z | ∫ y, F y ∂stdGaussian E + t ≤ F z} := by
    intro z hz; simp only [Set.mem_ofPred_eq] at hz ⊢; linarith
  refine (measureReal_mono hsub).trans ((gaussian_concentration_sharp hF ht).trans (le_of_eq ?_))
  have ht2 : t ^ 2 = 2 * log (1 / p) := Real.sq_sqrt (by positivity)
  rw [ht2, show -(2 * log (1 / p)) / 2 = -log (1 / p) by ring, Real.exp_neg,
    Real.exp_log (by positivity), one_div, inv_inv]

end TTMT

namespace TTMT

section ABC1

variable {ι κ σ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [Fintype σ] [Nonempty σ]
  {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F] [CompleteSpace F]

/-- **Proposition AB.C.1 (sharp constant, as written).** White Gaussian noise `z`, readings
`A_s` with rows of norm `≤ 1` on disjoint supports, a good radial map `φ` (identity, cap or
logarithmic map), `‖Q y‖ ≤ ‖y‖`, and `E‖Q† φ(A_s z)‖ ≤ μ₀` for every reading `s` (the written
proof has `μ₀ = √6`). Then, for any data-dependent choice `sel(z)` of the reading,
`P(σ_φ ≥ μ₀ + √(2 log N) + √(2 log(1/p))) ≤ p`, `N` the number of readings. -/
theorem abc1_tail_sharp (S : σ → κ × Fin 3 → Finset ι)
    (hS : ∀ s, Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) (S s))
    (k : σ → κ × Fin 3 → ι → ℝ) (hk : ∀ s r, ∑ i ∈ S s r, k s r i ^ 2 ≤ 1)
    {r : ℝ → ℝ} (hr : GoodRadius r) (Q : F →L[ℝ] R κ) (hQ : ∀ y, ‖Q y‖ ≤ ‖y‖) {μ₀ : ℝ}
    (hμ₀ : ∀ s, ∫ z, ‖ContinuousLinearMap.adjoint Q (blockRadial r (readBlocks (S s) (k s) z))‖
      ∂stdGaussian (EuclideanSpace ℝ ι) ≤ μ₀)
    (sel : EuclideanSpace ℝ ι → σ) {p : ℝ} (hp0 : 0 < p) (hp1 : p ≤ 1) :
    (stdGaussian (EuclideanSpace ℝ ι)).real {z |
      μ₀ + √(2 * log (Fintype.card σ)) + √(2 * log (1 / p)) ≤
        ‖ContinuousLinearMap.adjoint Q (blockRadial r (readBlocks (S (sel z)) (k (sel z)) z))‖}
      ≤ p := by
  have h := max_lipschitz_tail_sharp (E := EuclideanSpace ℝ ι) univ univ_nonempty
    (fun s z => ‖ContinuousLinearMap.adjoint Q (blockRadial r (readBlocks (S s) (k s) z))‖)
    (fun s _ => readScore_lipschitz S hS k hk hr Q hQ s) (fun s _ => hμ₀ s) hp0 hp1
  rw [Finset.card_univ] at h
  refine (measureReal_mono fun z hz => ?_).trans h
  simp only [Set.mem_ofPred_eq] at hz ⊢
  exact hz.trans (read_le_tailFunction S k r Q sel z)

end ABC1

end TTMT
