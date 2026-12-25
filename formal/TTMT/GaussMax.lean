/-
The maximal inequality for sub-Gaussian variables and the full tail of Proposition AB.C.1,
with the Maurey–Pisier constant of `GaussConcentration.lean`.
-/
import TTMT.GaussConcentration
import TTMT.ReadingContraction
import TTMT.CappedScore

open MeasureTheory ProbabilityTheory Real Set Finset

namespace TTMT

/-- **Maximal inequality.** If `Y_s` (`s ∈ S`, `|S| = N`) are integrable, have means `≤ m`,
and are sub-Gaussian with variance proxy `v` (`E exp(λ(Y_s − E Y_s)) ≤ exp(λ²v/2)` for
`λ > 0`), then `E max_s Y_s ≤ m + √(2 v log N)`. No independence is needed. -/
theorem integral_sup'_le {Ω ι : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
    [IsProbabilityMeasure μ] (S : Finset ι) (hS : S.Nonempty) (Y : ι → Ω → ℝ)
    (hYm : ∀ s ∈ S, Measurable (Y s)) (hY : ∀ s ∈ S, Integrable (Y s) μ) {m v : ℝ}
    (hv : 0 < v) (hm : ∀ s ∈ S, ∫ ω, Y s ω ∂μ ≤ m)
    (hmgf : ∀ s ∈ S, ∀ l : ℝ, 0 < l →
      ∫⁻ ω, ENNReal.ofReal (exp (l * (Y s ω - ∫ ω', Y s ω' ∂μ))) ∂μ ≤
        ENNReal.ofReal (exp (l ^ 2 * v / 2))) :
    ∫ ω, S.sup' hS (fun s => Y s ω) ∂μ ≤ m + √(2 * v * log S.card) := by
  set M : Ω → ℝ := fun ω => S.sup' hS (fun s => Y s ω)
  have hMeq : M = S.sup' hS Y := by funext ω; simp [M, Finset.sup'_apply]
  have hMm : Measurable M := hMeq ▸ Finset.measurable_sup' hS hYm
  have hMi : Integrable M μ := by
    refine Integrable.mono' (integrable_finset_sum S fun s hs => (hY s hs).abs)
      hMm.aestronglyMeasurable (Filter.Eventually.of_forall fun ω => ?_)
    obtain ⟨s, hs, hMs⟩ := Finset.exists_mem_eq_sup' hS (fun s => Y s ω)
    rw [Real.norm_eq_abs]
    simp only [M, hMs]
    exact Finset.single_le_sum (f := fun s => |Y s ω|) (fun _ _ => abs_nonneg _) hs
  -- the exponential bound, for every `λ > 0`
  have key : ∀ l : ℝ, 0 < l → l * (∫ ω, M ω ∂μ - m) ≤ log S.card + l ^ 2 * v / 2 := by
    intro l hl
    have hJ := ofReal_exp_integral_le (μ := μ) (f := fun ω => l * (M ω - m))
      ((hMi.sub (integrable_const m)).const_mul l)
    rw [integral_const_mul, integral_sub hMi (integrable_const m), integral_const] at hJ
    simp only [probReal_univ, smul_eq_mul, one_mul] at hJ
    have hpt : ∀ ω, ENNReal.ofReal (exp (l * (M ω - m))) ≤
        ∑ s ∈ S, ENNReal.ofReal (exp (l * (Y s ω - ∫ ω', Y s ω' ∂μ))) := by
      intro ω
      obtain ⟨s, hs, hMs⟩ := Finset.exists_mem_eq_sup' hS (fun s => Y s ω)
      refine le_trans ?_ (Finset.single_le_sum
        (f := fun s => ENNReal.ofReal (exp (l * (Y s ω - ∫ ω', Y s ω' ∂μ))))
        (fun _ _ => by positivity) hs)
      simp only [M, hMs]
      exact ENNReal.ofReal_le_ofReal (exp_le_exp.mpr
        (mul_le_mul_of_nonneg_left (by linarith [hm s hs]) hl.le))
    have hsum : ∫⁻ ω, ∑ s ∈ S, ENNReal.ofReal (exp (l * (Y s ω - ∫ ω', Y s ω' ∂μ))) ∂μ ≤
        ∑ _s ∈ S, ENNReal.ofReal (exp (l ^ 2 * v / 2)) := by
      rw [lintegral_finset_sum' S fun s hs =>
        show AEMeasurable (fun ω => ENNReal.ofReal (exp (l * (Y s ω - ∫ ω', Y s ω' ∂μ)))) μ from
          (ENNReal.measurable_ofReal.comp (continuous_exp.measurable.comp (measurable_const.mul
            ((hYm s hs).sub measurable_const)))).aemeasurable]
      exact Finset.sum_le_sum fun s hs => hmgf s hs l hl
    have htot : ENNReal.ofReal (exp (l * (∫ ω, M ω ∂μ - m))) ≤
        ENNReal.ofReal (S.card * exp (l ^ 2 * v / 2)) := by
      refine (hJ.trans (lintegral_mono hpt)).trans (hsum.trans (le_of_eq ?_))
      rw [Finset.sum_const, nsmul_eq_mul, ENNReal.ofReal_mul (Nat.cast_nonneg _),
        ENNReal.ofReal_natCast]
    have hcard : (0 : ℝ) < S.card := Nat.cast_pos.mpr hS.card_pos
    rw [ENNReal.ofReal_le_ofReal_iff (by positivity)] at htot
    have := Real.log_le_log (exp_pos _) htot
    rwa [Real.log_exp, Real.log_mul hcard.ne' (exp_pos _).ne', Real.log_exp] at this
  -- optimize `λ`
  rcases Nat.lt_or_ge 1 S.card with h2 | h1
  · have ha : 0 < log S.card := Real.log_pos (by exact_mod_cast h2)
    set a := log S.card
    set l := √(2 * a / v)
    have hl : 0 < l := Real.sqrt_pos.mpr (by positivity)
    have hl2 : l ^ 2 = 2 * a / v := Real.sq_sqrt (by positivity)
    have hk := key l hl
    rw [hl2, show 2 * a / v * v / 2 = a by field_simp] at hk
    have hprod : l * √(2 * v * a) = 2 * a := by
      rw [← Real.sqrt_mul (by positivity), show 2 * a / v * (2 * v * a) = (2 * a) ^ 2 by
        field_simp, Real.sqrt_sq (by positivity)]
    have : l * (∫ ω, M ω ∂μ - m) ≤ l * √(2 * v * a) := by rw [hprod]; linarith
    have := le_of_mul_le_mul_left this hl
    linarith
  · have hc : S.card = 1 := le_antisymm h1 hS.card_pos
    obtain ⟨s, hs⟩ := Finset.card_eq_one.mp hc
    have hM : ∀ ω, M ω = Y s ω := by intro ω; simp [M, hs]
    rw [integral_congr_ae (Filter.Eventually.of_forall hM), hc]
    simp only [Nat.cast_one, Real.log_one, mul_zero, Real.sqrt_zero, add_zero]
    exact hm s (by simp [hs])

/-- The case `v ≤ 0` of the maximal inequality, so that `0 < v` is not needed for the
conclusion: the MGF bound then holds with every `ε > 0` in place of `v`. -/
theorem integral_sup'_le_of_nonpos {Ω ι : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
    [IsProbabilityMeasure μ] (S : Finset ι) (hS : S.Nonempty) (Y : ι → Ω → ℝ)
    (hYm : ∀ s ∈ S, Measurable (Y s)) (hY : ∀ s ∈ S, Integrable (Y s) μ) {m v : ℝ}
    (hv : v ≤ 0) (hm : ∀ s ∈ S, ∫ ω, Y s ω ∂μ ≤ m)
    (hmgf : ∀ s ∈ S, ∀ l : ℝ, 0 < l →
      ∫⁻ ω, ENNReal.ofReal (exp (l * (Y s ω - ∫ ω', Y s ω' ∂μ))) ∂μ ≤
        ENNReal.ofReal (exp (l ^ 2 * v / 2))) :
    ∫ ω, S.sup' hS (fun s => Y s ω) ∂μ ≤ m + √(2 * v * log S.card) := by
  have h0 : √(2 * v * log S.card) = 0 := by
    apply Real.sqrt_eq_zero_of_nonpos
    have : 0 ≤ log S.card := Real.log_nonneg (by exact_mod_cast hS.card_pos)
    nlinarith
  rw [h0, add_zero]
  set a := log (S.card : ℝ)
  have ha : 0 ≤ a := Real.log_nonneg (by exact_mod_cast hS.card_pos)
  have hε : ∀ ε : ℝ, 0 < ε → ∫ ω, S.sup' hS (fun s => Y s ω) ∂μ ≤ m + √(2 * ε * a) := by
    intro ε hε
    refine integral_sup'_le S hS Y hYm hY hε hm fun s hs l hl => (hmgf s hs l hl).trans ?_
    exact ENNReal.ofReal_le_ofReal (exp_le_exp.mpr (by nlinarith [sq_nonneg l]))
  by_contra hcon
  push Not at hcon
  set x := ∫ ω, S.sup' hS (fun s => Y s ω) ∂μ - m
  have hx : 0 < x := by simp only [x]; linarith
  have h := hε (x ^ 2 / (4 * (a + 1))) (by positivity)
  have hlt : √(2 * (x ^ 2 / (4 * (a + 1))) * a) < x := by
    rw [Real.sqrt_lt' hx]
    rw [show 2 * (x ^ 2 / (4 * (a + 1))) * a = x ^ 2 * (a / (2 * (a + 1))) by field_simp; ring]
    have : a / (2 * (a + 1)) < 1 := by rw [div_lt_one (by positivity)]; linarith
    nlinarith [sq_pos_of_pos hx]
  simp only [x] at hlt
  linarith

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

/-- A 1-Lipschitz function of a standard Gaussian is sub-Gaussian with proxy `π²/4`. -/
theorem lintegral_exp_centered_lipschitz {F : E → ℝ} (hF : LipschitzWith 1 F) (l : ℝ) :
    ∫⁻ x, ENNReal.ofReal (exp (l * (F x - ∫ y, F y ∂stdGaussian E))) ∂stdGaussian E ≤
      ENNReal.ofReal (exp (l ^ 2 * (π ^ 2 / 4) / 2)) := by
  refine ((lintegral_exp_centered_le hF l).trans (lintegral_exp_diff_le hF l)).trans
    (le_of_eq ?_)
  congr 2; ring

/-- **Proposition AB.C.1, full tail (Maurey–Pisier constant).** If each of the `N` readings
`f_s` is a 1-Lipschitz function of the white noise with mean `≤ μ₀`, then the maximum `F`
satisfies `P(F ≥ μ₀ + (π/2)√(2 log N) + (π/2)√(2 log(1/p))) ≤ p` for `0 < p ≤ 1`. The written
proposition has the factor `1` instead of `π/2` in both terms (sharp Gaussian concentration). -/
theorem max_lipschitz_tail {σ : Type*} (S : Finset σ) (hS : S.Nonempty) (f : σ → E → ℝ)
    (hf : ∀ s ∈ S, LipschitzWith 1 (f s)) {μ₀ : ℝ}
    (hμ₀ : ∀ s ∈ S, ∫ z, f s z ∂stdGaussian E ≤ μ₀) {p : ℝ} (hp0 : 0 < p) (hp1 : p ≤ 1) :
    (stdGaussian E).real {z | μ₀ + π / 2 * √(2 * log S.card) + π / 2 * √(2 * log (1 / p)) ≤
      S.sup' hS (fun s => f s z)} ≤ p := by
  set F : E → ℝ := fun z => S.sup' hS (fun s => f s z)
  have hF : LipschitzWith 1 F := lipschitz_sup S hS f hf
  have hEF : ∫ z, F z ∂stdGaussian E ≤ μ₀ + π / 2 * √(2 * log S.card) := by
    have h := integral_sup'_le (μ := stdGaussian E) S hS f
      (fun s hs => (hf s hs).continuous.measurable)
      (fun s hs => integrable_of_lipschitz (hf s hs)) (v := π ^ 2 / 4) (by positivity) hμ₀
      (fun s hs l _ => lintegral_exp_centered_lipschitz (hf s hs) l)
    have e : √(2 * (π ^ 2 / 4) * log S.card) = π / 2 * √(2 * log S.card) := by
      rw [show 2 * (π ^ 2 / 4) * log S.card = (π / 2) ^ 2 * (2 * log S.card) by ring,
        Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]
    rwa [e] at h
  have hlog : 0 ≤ log (1 / p) := Real.log_nonneg (by rw [le_div_iff₀ hp0]; linarith)
  set t := π / 2 * √(2 * log (1 / p))
  have ht : 0 ≤ t := by positivity
  have hsub : {z | μ₀ + π / 2 * √(2 * log S.card) + t ≤ F z} ⊆
      {z | ∫ y, F y ∂stdGaussian E + t ≤ F z} := by
    intro z hz; simp only [Set.mem_ofPred_eq] at hz ⊢; linarith
  refine (measureReal_mono hsub).trans ((gaussian_concentration hF ht).trans (le_of_eq ?_))
  have ht2 : t ^ 2 = π ^ 2 / 4 * (2 * log (1 / p)) := by
    simp only [t]; rw [mul_pow, Real.sq_sqrt (by positivity)]; ring
  rw [ht2, show -2 * (π ^ 2 / 4 * (2 * log (1 / p))) / π ^ 2 = -log (1 / p) by
    field_simp; ring, Real.exp_neg, Real.exp_log (by positivity), one_div, inv_inv]

end TTMT

namespace TTMT

section ABC1

variable {ι κ σ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [Fintype σ] [Nonempty σ]
  {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F] [CompleteSpace F]

/-- Each reading `z ↦ ‖Q† φ(A_s z)‖` is 1-Lipschitz in the white noise. -/
theorem readScore_lipschitz (S : σ → κ × Fin 3 → Finset ι)
    (hS : ∀ s, Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) (S s))
    (k : σ → κ × Fin 3 → ι → ℝ) (hk : ∀ s r, ∑ i ∈ S s r, k s r i ^ 2 ≤ 1)
    {r : ℝ → ℝ} (hr : GoodRadius r) (Q : F →L[ℝ] R κ) (hQ : ∀ y, ‖Q y‖ ≤ ‖y‖) (s : σ) :
    LipschitzWith 1 fun z : EuclideanSpace ℝ ι =>
      ‖ContinuousLinearMap.adjoint Q (blockRadial r (readBlocks (S s) (k s) z))‖ := by
  have hQt : LipschitzWith 1 (ContinuousLinearMap.adjoint Q) := by
    refine LipschitzWith.of_dist_le_mul fun a b => ?_
    rw [NNReal.coe_one, one_mul, dist_eq_norm, dist_eq_norm, ← map_sub]
    exact norm_adjoint_le Q hQ _
  have h := lipschitzWith_one_norm.comp
    (hQt.comp ((blockRadial_lipschitz hr).comp (readBlocks_lipschitz (S s) (hS s) (k s) (hk s))))
  simp only [mul_one] at h
  exact h

/-- **Proposition AB.C.1 (Maurey–Pisier constant).** White Gaussian noise `z`, readings `A_s`
with rows of norm `≤ 1` on disjoint supports, a good radial map `φ` (identity, cap or
logarithmic map), `‖Q y‖ ≤ ‖y‖`, and `E‖Q† φ(A_s z)‖ ≤ μ₀` for every reading `s` (the written
proof has `μ₀ = √6`). Then, for any data-dependent choice `sel(z)` of the reading,
`P(σ_φ ≥ μ₀ + (π/2)√(2 log N) + (π/2)√(2 log(1/p))) ≤ p`, `N` the number of readings. -/
theorem abc1_tail (S : σ → κ × Fin 3 → Finset ι)
    (hS : ∀ s, Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) (S s))
    (k : σ → κ × Fin 3 → ι → ℝ) (hk : ∀ s r, ∑ i ∈ S s r, k s r i ^ 2 ≤ 1)
    {r : ℝ → ℝ} (hr : GoodRadius r) (Q : F →L[ℝ] R κ) (hQ : ∀ y, ‖Q y‖ ≤ ‖y‖) {μ₀ : ℝ}
    (hμ₀ : ∀ s, ∫ z, ‖ContinuousLinearMap.adjoint Q (blockRadial r (readBlocks (S s) (k s) z))‖
      ∂stdGaussian (EuclideanSpace ℝ ι) ≤ μ₀)
    (sel : EuclideanSpace ℝ ι → σ) {p : ℝ} (hp0 : 0 < p) (hp1 : p ≤ 1) :
    (stdGaussian (EuclideanSpace ℝ ι)).real {z |
      μ₀ + π / 2 * √(2 * log (Fintype.card σ)) + π / 2 * √(2 * log (1 / p)) ≤
        ‖ContinuousLinearMap.adjoint Q (blockRadial r (readBlocks (S (sel z)) (k (sel z)) z))‖}
      ≤ p := by
  have h := max_lipschitz_tail (E := EuclideanSpace ℝ ι) univ univ_nonempty
    (fun s z => ‖ContinuousLinearMap.adjoint Q (blockRadial r (readBlocks (S s) (k s) z))‖)
    (fun s _ => readScore_lipschitz S hS k hk hr Q hQ s) (fun s _ => hμ₀ s) hp0 hp1
  rw [Finset.card_univ] at h
  refine (measureReal_mono fun z hz => ?_).trans h
  simp only [Set.mem_ofPred_eq] at hz ⊢
  exact hz.trans (read_le_tailFunction S k r Q sel z)

end ABC1

end TTMT
