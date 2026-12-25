/-
Controls (rule 40) for Gaussian concentration (`GaussConcentration.lean`) and the maximal
inequality and AB.C.1 tail (`GaussMax.lean`). Negative controls drop ONE hypothesis and show
the conclusion fails on an explicit configuration; positive controls instantiate the theorem.

Hypotheses with a negative control:
- `gaussian_concentration`: `F` 1-Lipschitz (`F = 10x`), `t ≥ 0` (`t = −1`).
- `integral_sup'_le`: means `≤ m` (`Y ≡ 5`), the sub-Gaussian MGF bound (`±c X`).
- `max_lipschitz_tail`: each `f_s` 1-Lipschitz (`10x`), means `≤ μ₀` (`f ≡ 5`), `p > 0`
  (`p = 0`).

Not needed for the conclusion to be true (kept for the proof), shown here or in `GaussMax`:
- `p ≤ 1` (`tail_trivial_of_one_le`); `0 < v` (`integral_sup'_le_of_nonpos`).

Positive controls: the norm on `ℝ³` (concentration), two readings on `ℝ³` (tail of the
maximum), and a one-block instance of `abc1_tail` with `Q = id` (all hypotheses discharged).

Exempt, with the reason: measurability and integrability in `integral_sup'_le` (regularity
of the given variables, implied up to a.e. modification by the MGF bound); `abc1_tail` (its
hypotheses are those of `readScore_lipschitz`, controlled through `tailFunction_lipschitz` in
`Controls.lean`/`Controls2.lean`, and those of `max_lipschitz_tail`, controlled here).
-/
import TTMT.GaussMax
import TTMT.Controls3

open MeasureTheory ProbabilityTheory Real Set Finset

namespace TTMT.Controls4

open TTMT.Controls3

/-- On `ℝ`, the standard Gaussian is `N(0,1)`. -/
theorem stdGaussian_real : stdGaussian ℝ = gaussianReal 0 1 := by
  apply Measure.ext_of_charFun
  ext t
  rw [charFun_stdGaussian, charFun_gaussianReal]
  congr 1
  simp only [Real.norm_eq_abs, NNReal.coe_one, Complex.ofReal_one, one_mul, mul_zero,
    Complex.ofReal_zero, zero_mul, zero_sub]
  push_cast
  rw [show ((|t| : ℝ) : ℂ) ^ 2 = ((t ^ 2 : ℝ) : ℂ) by rw [← Complex.ofReal_pow, sq_abs]]
  push_cast; ring

theorem integral_id_real : ∫ x, x ∂stdGaussian ℝ = 0 := by
  rw [stdGaussian_real]; simp

/-- `exp(−200/π²) ≤ exp(−12.5)` (as `π ≤ 4`). -/
theorem exp_200_le : exp (-2 * 10 ^ 2 / π ^ 2) ≤ exp (-12.5) := by
  rw [exp_le_exp]
  have h4 : π ^ 2 ≤ 16 := by nlinarith [pi_le_four, pi_pos]
  rw [div_le_iff₀ (by positivity)]
  nlinarith

/-- Mass of `[1, 2]` under `N(0,1)` exceeds `exp(−12.5)`. -/
theorem mass_12 : exp (-12.5) < (gaussianReal 0 1).real (Icc 1 2) :=
  (exp_lt_mass (a := 1) (b := 2) (by
    have := add_one_le_exp (12.5 - 2 ^ 2 / 2); norm_num at this ⊢; linarith)).trans_le
    (gaussian_Icc_ge (by norm_num) (by norm_num))

/-! ### Gaussian concentration -/

/-- Positive control: the Euclidean norm on `ℝ³` is 1-Lipschitz. -/
example : (stdGaussian (EuclideanSpace ℝ (Fin 3))).real
    {x | ∫ y, ‖y‖ ∂stdGaussian (EuclideanSpace ℝ (Fin 3)) + 1 ≤ ‖x‖} ≤ exp (-2 * 1 ^ 2 / π ^ 2) :=
  gaussian_concentration lipschitzWith_one_norm zero_le_one

/-- Negative control, 1-Lipschitz dropped: `F = 10x` on `ℝ`, `t = 10`. The event is `x ≥ 1`,
whose mass exceeds `exp(−12.5) ≥ exp(−200/π²)`. -/
theorem concentration_needs_lipschitz :
    ¬ ((stdGaussian ℝ).real {x | ∫ y, 10 * y ∂stdGaussian ℝ + 10 ≤ 10 * x} ≤
      exp (-2 * 10 ^ 2 / π ^ 2)) := by
  rw [integral_const_mul, integral_id_real, not_le]
  refine exp_200_le.trans_lt (mass_12.trans_le ?_)
  rw [stdGaussian_real]
  exact measureReal_mono fun x hx => by
    simp only [Set.mem_ofPred_eq]; linarith [hx.1]

/-- Negative control, `t ≥ 0` dropped: `F = 0`, `t = −1`; the event is everything and
`exp(−2/π²) < 1`. -/
theorem concentration_needs_nonneg :
    ¬ ((stdGaussian ℝ).real {x | ∫ _y, (0 : ℝ) ∂stdGaussian ℝ + (-1) ≤ (fun _ => (0 : ℝ)) x} ≤
      exp (-2 * (-1) ^ 2 / π ^ 2)) := by
  have : {x : ℝ | ∫ _y, (0 : ℝ) ∂stdGaussian ℝ + (-1) ≤ (fun _ => (0 : ℝ)) x} = univ :=
    eq_univ_of_forall fun x => by simp
  rw [this, probReal_univ, not_le]
  calc exp (-2 * (-1) ^ 2 / π ^ 2) < exp 0 := exp_lt_exp.mpr (by
        have := pi_pos; rw [div_lt_iff₀ (by positivity)]; nlinarith)
    _ = 1 := exp_zero

/-! ### Maximal inequality -/

/-- Negative control, means `≤ m` dropped: `Y ≡ 5`, `m = 0`, one variable. -/
theorem max_needs_mean :
    ¬ (∫ _ω, (univ : Finset Unit).sup' univ_nonempty (fun _ => (5 : ℝ)) ∂stdGaussian ℝ ≤
      0 + √(2 * 1 * log (univ : Finset Unit).card)) := by
  simp

/-- Negative control, the sub-Gaussian MGF bound dropped: `Y = ±c X` with `c = 2e⁴`, means
`0`, proxy `v = 1`, two variables. Then `E max = c E|X| ≥ c P(X ∈ [1,2]) > 2`, while the bound
is `√(2 log 2) ≤ √2 < 2`. -/
theorem max_needs_mgf :
    ¬ (∫ x, (univ : Finset Bool).sup' univ_nonempty
        (fun b => (if b then 2 * exp 4 else -(2 * exp 4)) * x) ∂stdGaussian ℝ ≤
      0 + √(2 * 1 * log (univ : Finset Bool).card)) := by
  set c := 2 * exp 4
  have hc : 0 < c := by positivity
  set M : ℝ → ℝ := fun x => (univ : Finset Bool).sup' univ_nonempty
    (fun b => (if b then c else -c) * x)
  have hM : ∀ x, M x = c * |x| := by
    intro x
    simp only [M]
    apply le_antisymm
    · refine Finset.sup'_le _ _ fun b _ => ?_
      cases b
      · simp only [Bool.false_eq_true, ↓reduceIte, neg_mul]
        nlinarith [neg_abs_le x]
      · simp only [↓reduceIte]
        nlinarith [le_abs_self x]
    · rcases le_total 0 x with h | h
      · rw [abs_of_nonneg h]
        exact Finset.le_sup' (f := fun b => (if b then c else -c) * x) (mem_univ true)
      · rw [abs_of_nonpos h]
        have := Finset.le_sup' (f := fun b => (if b then c else -c) * x) (mem_univ false)
        simp only [Bool.false_eq_true, ↓reduceIte] at this
        linarith
  have hint : Integrable (fun x : ℝ => c * |x|) (stdGaussian ℝ) := by
    rw [stdGaussian_real]
    exact ((IsGaussian.integrable_id (μ := gaussianReal 0 1)).abs).const_mul c
  have hlow : c * (gaussianReal 0 1).real (Icc 1 2) ≤ ∫ x, M x ∂stdGaussian ℝ := by
    simp_rw [hM]
    rw [stdGaussian_real] at hint ⊢
    calc c * (gaussianReal 0 1).real (Icc 1 2)
        = ∫ x, (Icc (1 : ℝ) 2).indicator (fun _ => c) x ∂gaussianReal 0 1 := by
          rw [integral_indicator_const _ measurableSet_Icc, smul_eq_mul, mul_comm]
      _ ≤ ∫ x, c * |x| ∂gaussianReal 0 1 := by
          refine integral_mono_of_nonneg (Filter.Eventually.of_forall fun x => ?_) hint
            (Filter.Eventually.of_forall fun x => ?_)
          · simp only [Pi.zero_apply]
            exact Set.indicator_nonneg (fun _ _ => hc.le) x
          · by_cases hx : x ∈ Icc (1 : ℝ) 2
            · rw [Set.indicator_of_mem hx]
              have : 1 ≤ |x| := by rw [abs_of_pos (by linarith [hx.1])]; exact hx.1
              nlinarith
            · rw [Set.indicator_of_notMem hx]; positivity
  have hm4 : exp (-4) < (gaussianReal 0 1).real (Icc 1 2) :=
    (exp_lt_mass (a := 1) (b := 2) (by
      have := quadratic_le_exp_of_nonneg (x := 4 - 2 ^ 2 / 2) (by norm_num)
      norm_num at this ⊢; linarith)).trans_le (gaussian_Icc_ge (by norm_num) (by norm_num))
  have h2 : 2 < ∫ x, M x ∂stdGaussian ℝ := by
    have : c * exp (-4) = 2 := by
      simp only [c]; rw [mul_assoc, ← exp_add]; simp
    calc (2 : ℝ) = c * exp (-4) := this.symm
      _ < c * (gaussianReal 0 1).real (Icc 1 2) := by gcongr
      _ ≤ _ := hlow
  have hb : √(2 * 1 * log (univ : Finset Bool).card) < 2 := by
    rw [Real.sqrt_lt' (by norm_num)]
    have : log (2 : ℝ) ≤ 2 - 1 := Real.log_le_sub_one_of_pos (by norm_num)
    simp only [Finset.card_univ, Fintype.card_bool, Nat.cast_ofNat]
    nlinarith
  intro h
  simp only [M] at h2
  linarith

/-! ### Tail of the maximum -/

/-- `p ≤ 1` is not needed for the tail bound to be true: for `p ≥ 1` any probability is `≤ p`. -/
theorem tail_trivial_of_one_le {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω)
    [IsProbabilityMeasure μ] (A : Set Ω) {p : ℝ} (hp : 1 ≤ p) : μ.real A ≤ p :=
  measureReal_le_one.trans hp

/-- Negative control, 1-Lipschitz dropped: one reading `f = 10x`, `μ₀ = 0`, `p = e^{−200/π²}`
(threshold exactly `10`). -/
theorem max_tail_needs_lipschitz :
    ¬ ((stdGaussian ℝ).real {x | (0 : ℝ) + π / 2 * √(2 * log (univ : Finset Unit).card) +
        π / 2 * √(2 * log (1 / exp (-2 * 10 ^ 2 / π ^ 2))) ≤
        (univ : Finset Unit).sup' univ_nonempty (fun _ => 10 * x)} ≤
      exp (-2 * 10 ^ 2 / π ^ 2)) := by
  have hpi := pi_pos
  have ht : π / 2 * √(2 * log (1 / exp (-2 * 10 ^ 2 / π ^ 2))) = 10 := by
    rw [one_div, ← exp_neg, Real.log_exp,
      show 2 * -(-2 * 10 ^ 2 / π ^ 2) = (20 / π) ^ 2 by field_simp; ring,
      Real.sqrt_sq (by positivity)]
    field_simp; norm_num
  rw [ht, not_le]
  refine exp_200_le.trans_lt (mass_12.trans_le ?_)
  rw [stdGaussian_real]
  exact measureReal_mono fun x hx => by
    simp only [Set.mem_ofPred_eq, Finset.card_univ, Fintype.card_unit, Nat.cast_one,
      Real.log_one, mul_zero, Real.sqrt_zero, mul_zero, add_zero, zero_add, sup'_const]
    linarith [hx.1]

/-- Negative control, means `≤ μ₀` dropped: `f ≡ 5`, `μ₀ = 0`, `p = 1/2`. The threshold is
`(π/2)√(2 log 2) < 5`, so the event is everything. -/
theorem max_tail_needs_mean :
    ¬ ((stdGaussian ℝ).real {_x | (0 : ℝ) + π / 2 * √(2 * log (univ : Finset Unit).card) +
        π / 2 * √(2 * log (1 / (1 / 2 : ℝ))) ≤
        (univ : Finset Unit).sup' univ_nonempty (fun _ => (5 : ℝ))} ≤ 1 / 2) := by
  have hs : √(2 * log (1 / (1 / 2 : ℝ))) ≤ 2 := by
    rw [Real.sqrt_le_left (by norm_num)]
    have : log (2 : ℝ) ≤ 2 - 1 := Real.log_le_sub_one_of_pos (by norm_num)
    norm_num; linarith
  have : {_x : ℝ | (0 : ℝ) + π / 2 * √(2 * log (univ : Finset Unit).card) +
      π / 2 * √(2 * log (1 / (1 / 2 : ℝ))) ≤
      (univ : Finset Unit).sup' univ_nonempty (fun _ => (5 : ℝ))} = univ := by
    refine eq_univ_of_forall fun x => ?_
    simp only [Set.mem_ofPred_eq, Finset.card_univ, Fintype.card_unit, Nat.cast_one,
      Real.log_one, mul_zero, Real.sqrt_zero, add_zero, zero_add, sup'_const]
    nlinarith [pi_le_four, pi_pos, Real.sqrt_nonneg (2 * log (1 / (1 / 2 : ℝ)))]
  rw [this, probReal_univ]; norm_num

/-- Negative control, `p > 0` dropped: `p = 0` (`log(1/0) = 0` in Lean), `f ≡ 0`, `μ₀ = 0`;
the event is everything. -/
theorem max_tail_needs_p_pos :
    ¬ ((stdGaussian ℝ).real {_x | (0 : ℝ) + π / 2 * √(2 * log (univ : Finset Unit).card) +
        π / 2 * √(2 * log (1 / (0 : ℝ))) ≤
        (univ : Finset Unit).sup' univ_nonempty (fun _ => (0 : ℝ))} ≤ 0) := by
  have : {_x : ℝ | (0 : ℝ) + π / 2 * √(2 * log (univ : Finset Unit).card) +
      π / 2 * √(2 * log (1 / (0 : ℝ))) ≤
      (univ : Finset Unit).sup' univ_nonempty (fun _ => (0 : ℝ))} = univ :=
    eq_univ_of_forall fun x => by simp
  rw [this, probReal_univ]; norm_num

/-- Positive control for `max_lipschitz_tail`: two readings `x ↦ ‖x‖` and `x ↦ ‖x − e‖` on
`ℝ³`, `μ₀` the larger mean, `p = 10⁻⁴`. -/
example (e : EuclideanSpace ℝ (Fin 3)) :
    (stdGaussian (EuclideanSpace ℝ (Fin 3))).real {z |
      max (∫ y, ‖y‖ ∂stdGaussian (EuclideanSpace ℝ (Fin 3)))
        (∫ y, ‖y - e‖ ∂stdGaussian (EuclideanSpace ℝ (Fin 3))) +
        π / 2 * √(2 * log (univ : Finset Bool).card) + π / 2 * √(2 * log (1 / (1e-4 : ℝ))) ≤
        (univ : Finset Bool).sup' univ_nonempty (fun b => if b then ‖z‖ else ‖z - e‖)} ≤
      1e-4 := by
  refine max_lipschitz_tail univ univ_nonempty
    (fun (b : Bool) (z : EuclideanSpace ℝ (Fin 3)) => if b then ‖z‖ else ‖z - e‖)
    (fun b _ => ?_) (fun b _ => ?_) (by norm_num) (by norm_num)
  · cases b
    · refine LipschitzWith.of_dist_le_mul fun x y => ?_
      simp only [Bool.false_eq_true, ↓reduceIte, NNReal.coe_one, one_mul, Real.dist_eq,
        dist_eq_norm]
      simpa using abs_norm_sub_norm_le (x - e) (y - e)
    · simpa using lipschitzWith_one_norm
  · cases b
    · exact le_max_right _ _
    · exact le_max_left _ _

/-- Positive control for `abc1_tail`: one station block, one sample read on component 0
(row of norm 1), the identity radius, `Q = id` (not zero), `μ₀` the mean of the reading,
`p = 10⁻⁴`. All hypotheses are discharged. -/
example : (stdGaussian (EuclideanSpace ℝ (Fin 1))).real {z |
      (∫ y, ‖ContinuousLinearMap.adjoint (ContinuousLinearMap.id ℝ (R Unit))
        (blockRadial id (readBlocks (fun r : Unit × Fin 3 => if r.2 = 0 then {0} else ∅)
          (fun _ _ => 1) y))‖ ∂stdGaussian (EuclideanSpace ℝ (Fin 1))) +
        π / 2 * √(2 * log (Fintype.card Unit)) + π / 2 * √(2 * log (1 / (1e-4 : ℝ))) ≤
      ‖ContinuousLinearMap.adjoint (ContinuousLinearMap.id ℝ (R Unit))
        (blockRadial id (readBlocks (fun r : Unit × Fin 3 => if r.2 = 0 then {0} else ∅)
          (fun _ _ => 1) z))‖} ≤ 1e-4 := by
  refine abc1_tail (σ := Unit) (fun _ r => if r.2 = 0 then {0} else ∅) (fun _ => ?_)
    (fun _ _ _ => 1) (fun _ r => ?_) goodRadius_id (ContinuousLinearMap.id ℝ (R Unit))
    (fun y => le_rfl) (fun _ => le_rfl) (fun _ => ()) (by norm_num) (by norm_num)
  · intro r _ r' _ hne
    simp only [Function.onFun]
    by_cases h : r.2 = 0
    · by_cases h' : r'.2 = 0
      · exact absurd (Prod.ext (Subsingleton.elim _ _) (h.trans h'.symm)) hne
      · simp [h']
    · simp [h]
  · by_cases h : r.2 = 0 <;> simp [h]

end TTMT.Controls4
