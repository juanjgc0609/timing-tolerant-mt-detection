/-
Copyright (c) 2026 Juan José Gordillo Córdoba. All rights reserved.
Released under Apache 2.0 license.
-/
import TTMT.GaussMaxSharp
import TTMT.Controls4

/-!
# Controls (rule 40) for the sharp constant

Covers `GaussStein.lean`, `GaussSharp.lean` and `GaussMaxSharp.lean`. A negative control drops
ONE hypothesis and shows that the conclusion fails on an explicit configuration. A positive
control instantiates the theorem.

Hypotheses with a negative control:
- `stein_real` and `stein_unit`: `g` Lipschitz (the step function `1_{x ≥ 0}`, on `E = ℝ`, `u = 1`
  for `stein_unit`).
- `mgf_le`: `F` 1-Lipschitz (`F = 10x`, `λ = 1`).
- `gaussian_concentration_sharp`: `F` 1-Lipschitz (`F = 10x`), `t ≥ 0` (`t = −1`).
- `max_lipschitz_tail_sharp`: each `f_s` 1-Lipschitz (`10x`), means `≤ μ₀` (`f ≡ 5`),
  `p > 0` (`p = 0`).

Not needed for the conclusion (kept for the proof): `‖u‖ = 1` in `stein_unit` (`stein_vec`
holds for any vector).

Tightness: for `F(x) = x` on `ℝ` the bound `mgf_le` is an equality, so the constant `1/2` of the
MGF bound cannot be improved (optimality of the tail constant is not formalized).

Positive controls: Stein for the identity on `ℝ` and for a linear functional on `ℝ³`
(`stein_vec`); the norm on `ℝ³` (concentration); two
readings on `ℝ³` (tail of the maximum); a one-block instance of `abc1_tail_sharp`.

Exempt, with the reason: `cov_exp_le` and `mgf_le_of_bounded` (intermediate steps; their
hypotheses are those of `gaussian_concentration_sharp`, which is controlled here, plus a bound
`|F| ≤ M` that `mgf_le` removes).
-/

open MeasureTheory ProbabilityTheory Real Set Finset Filter Topology

namespace TTMT.Controls5

open TTMT.Controls3 TTMT.Controls4

/-! ### Stein's identity -/

/-- Positive control: `E[X·X] = E[1]` for `X ~ N(0,1)`. -/
example : ∫ x, x * id x ∂(gaussianReal 0 1) = ∫ x, deriv id x ∂(gaussianReal 0 1) :=
  stein_real LipschitzWith.id

/-- The step function `1_{x ≥ 0}`. -/
noncomputable def step (x : ℝ) : ℝ := if 0 ≤ x then 1 else 0

lemma deriv_step (x : ℝ) : deriv step x = 0 := by
  rcases lt_trichotomy x 0 with h | rfl | h
  · have : step =ᶠ[nhds x] fun _ => 0 := by
      filter_upwards [Iio_mem_nhds h] with y hy
      simp [step, not_le.mpr (show y < 0 from hy)]
    rw [this.deriv_eq, deriv_const]
  · apply deriv_zero_of_not_differentiableAt
    intro hd
    have hc := hd.continuousAt
    have h1 : Tendsto step (nhdsWithin 0 (Iio 0)) (nhds 0) := by
      refine tendsto_const_nhds.congr' ?_
      filter_upwards [self_mem_nhdsWithin] with y hy
      simp [step, not_le.mpr (show y < 0 from hy)]
    have h2 : step 0 = 1 := by simp [step]
    have h3 := hc.tendsto.mono_left (nhdsWithin_le_nhds (s := Iio 0))
    rw [h2] at h3
    exact one_ne_zero (tendsto_nhds_unique h3 h1)
  · have : step =ᶠ[nhds x] fun _ => 1 := by
      filter_upwards [Ioi_mem_nhds h] with y hy
      simp [step, le_of_lt (show 0 < y from hy)]
    rw [this.deriv_eq, deriv_const]

/-- Negative control, Lipschitz dropped: `g = 1_{x ≥ 0}`. The right side is `0`, while
`E[X 1_{X ≥ 0}] ≥ P(X ∈ [1, 2]) > 0`. -/
theorem stein_needs_lipschitz :
    ¬ (∫ x, x * step x ∂(gaussianReal 0 1) = ∫ x, deriv step x ∂(gaussianReal 0 1)) := by
  simp only [deriv_step, integral_zero]
  intro h
  have hint : Integrable (fun x : ℝ => x * step x) (gaussianReal 0 1) := by
    refine Integrable.mono' (memLp_one_iff_integrable.mp (memLp_id_gaussianReal 1)).norm
      ?_ (ae_of_all _ fun x => ?_)
    · exact (measurable_id.mul (Measurable.ite measurableSet_Ici measurable_const
        measurable_const)).aestronglyMeasurable
    · simp only [step, norm_mul, Real.norm_eq_abs, id]
      split_ifs <;> simp
  have hle : (gaussianReal 0 1).real (Icc 1 2) ≤ ∫ x, x * step x ∂(gaussianReal 0 1) := by
    rw [← integral_indicator_one measurableSet_Icc]
    refine integral_mono ((integrable_const 1).indicator measurableSet_Icc) hint fun x => ?_
    by_cases hx : x ∈ Icc (1 : ℝ) 2
    · rw [indicator_of_mem hx]
      simp [step, show (0 : ℝ) ≤ x by linarith [hx.1], hx.1]
    · rw [indicator_of_notMem hx]
      by_cases h0 : 0 ≤ x <;> simp [step, h0]
  have := mass_12
  rw [h] at hle
  linarith [exp_pos (-12.5)]

/-- Positive control for `stein_vec`: `g = ⟪a, ·⟫` on `ℝ³`. -/
example (a v : EuclideanSpace ℝ (Fin 3)) :
    ∫ w, inner ℝ v w * (innerSL ℝ a) w ∂stdGaussian (EuclideanSpace ℝ (Fin 3)) =
      ∫ w, fderiv ℝ (innerSL ℝ a) w v ∂stdGaussian (EuclideanSpace ℝ (Fin 3)) :=
  stein_vec (innerSL ℝ a).lipschitzWith v

/-- Negative control for `stein_unit`, Lipschitz dropped: the step function on `E = ℝ`, `u = 1`. -/
theorem stein_unit_needs_lipschitz :
    ¬ (∫ w, inner ℝ (1 : ℝ) w * step w ∂stdGaussian ℝ = ∫ w, fderiv ℝ step w 1 ∂stdGaussian ℝ) := by
  have e : ∀ w : ℝ, inner ℝ (1 : ℝ) w = w := fun w => by simp
  simp only [e, fderiv_apply_one_eq_deriv, stdGaussian_real]
  exact stein_needs_lipschitz

/-! ### Sharp Gaussian concentration -/

/-- Positive control: the Euclidean norm on `ℝ³`. -/
example : (stdGaussian (EuclideanSpace ℝ (Fin 3))).real
    {x | ∫ y, ‖y‖ ∂stdGaussian (EuclideanSpace ℝ (Fin 3)) + 1 ≤ ‖x‖} ≤ exp (-1 ^ 2 / 2) :=
  gaussian_concentration_sharp lipschitzWith_one_norm zero_le_one

/-- Tightness: for `F(x) = x` on `ℝ`, `E e^{λX} = e^{λ E X + λ²/2}` exactly. -/
theorem mgf_le_tight (l : ℝ) :
    ∫ x, exp (l * x) ∂stdGaussian ℝ = exp (l * ∫ x, x ∂stdGaussian ℝ + l ^ 2 / 2) := by
  rw [integral_id_real, stdGaussian_real]
  have := congrFun (mgf_fun_id_gaussianReal (μ := 0) (v := 1)) l
  rw [mgf] at this
  rw [this]; congr 1; push_cast; ring

/-- Negative control for `mgf_le`, 1-Lipschitz dropped: `F = 10x`, `λ = 1`; the left side is
`e^{50}`, the right side `e^{1/2}`. -/
theorem mgf_le_needs_lipschitz :
    ¬ (∫ x, exp (1 * (10 * x)) ∂stdGaussian ℝ ≤
      exp (1 * ∫ x, 10 * x ∂stdGaussian ℝ + 1 ^ 2 / 2)) := by
  simp only [one_mul]
  rw [mgf_le_tight, integral_const_mul, integral_id_real, not_le, exp_lt_exp]
  norm_num

/-- Negative control, 1-Lipschitz dropped: `F = 10x` on `ℝ`, `t = 10`. -/
theorem concentration_sharp_needs_lipschitz :
    ¬ ((stdGaussian ℝ).real {x | ∫ y, 10 * y ∂stdGaussian ℝ + 10 ≤ 10 * x} ≤
      exp (-10 ^ 2 / 2)) := by
  have h := concentration_needs_lipschitz
  intro h'
  apply h
  refine h'.trans (exp_le_exp.mpr ?_)
  have := pi_pos
  rw [div_le_div_iff₀ (by norm_num) (by positivity)]
  nlinarith [two_le_pi]

/-- Negative control, `t ≥ 0` dropped: `F = 0`, `t = −1`; the event is everything. -/
theorem concentration_sharp_needs_nonneg :
    ¬ ((stdGaussian ℝ).real {x | ∫ _y, (0 : ℝ) ∂stdGaussian ℝ + (-1) ≤ (fun _ => (0 : ℝ)) x} ≤
      exp (-(-1) ^ 2 / 2)) := by
  have : {x : ℝ | ∫ _y, (0 : ℝ) ∂stdGaussian ℝ + (-1) ≤ (fun _ => (0 : ℝ)) x} = univ :=
    eq_univ_of_forall fun x => by simp
  rw [this, probReal_univ, not_le]
  calc exp (-(-1) ^ 2 / 2) < exp 0 := exp_lt_exp.mpr (by norm_num)
    _ = 1 := exp_zero

/-! ### Tail of the maximum, sharp -/

/-- Negative control, 1-Lipschitz dropped: one reading `f = 10x`, `μ₀ = 0`, `p = e^{−50}`
(threshold exactly `10`). -/
theorem max_tail_sharp_needs_lipschitz :
    ¬ ((stdGaussian ℝ).real {x | (0 : ℝ) + √(2 * log (univ : Finset Unit).card) +
        √(2 * log (1 / exp (-10 ^ 2 / 2))) ≤
        (univ : Finset Unit).sup' univ_nonempty (fun _ => 10 * x)} ≤ exp (-10 ^ 2 / 2)) := by
  have ht : √(2 * log (1 / exp (-10 ^ 2 / 2 : ℝ))) = 10 := by
    rw [one_div, ← exp_neg, Real.log_exp, show 2 * -(-10 ^ 2 / 2 : ℝ) = 10 ^ 2 by ring,
      Real.sqrt_sq (by norm_num)]
  rw [ht, not_le]
  have h50 : exp (-10 ^ 2 / 2 : ℝ) ≤ exp (-12.5) := exp_le_exp.mpr (by norm_num)
  refine h50.trans_lt (mass_12.trans_le ?_)
  rw [stdGaussian_real]
  exact measureReal_mono fun x hx => by
    simp only [Set.mem_ofPred_eq, Finset.card_univ, Fintype.card_unit, Nat.cast_one,
      Real.log_one, mul_zero, Real.sqrt_zero, add_zero, zero_add, sup'_const]
    linarith [hx.1]

/-- Negative control, means `≤ μ₀` dropped: `f ≡ 5`, `μ₀ = 0`, `p = 1/2`. -/
theorem max_tail_sharp_needs_mean :
    ¬ ((stdGaussian ℝ).real {_x | (0 : ℝ) + √(2 * log (univ : Finset Unit).card) +
        √(2 * log (1 / (1 / 2 : ℝ))) ≤
        (univ : Finset Unit).sup' univ_nonempty (fun _ => (5 : ℝ))} ≤ 1 / 2) := by
  have hs : √(2 * log (1 / (1 / 2 : ℝ))) ≤ 2 := by
    rw [Real.sqrt_le_left (by norm_num)]
    have : log (2 : ℝ) ≤ 2 - 1 := Real.log_le_sub_one_of_pos (by norm_num)
    norm_num; linarith
  have : {_x : ℝ | (0 : ℝ) + √(2 * log (univ : Finset Unit).card) +
      √(2 * log (1 / (1 / 2 : ℝ))) ≤
      (univ : Finset Unit).sup' univ_nonempty (fun _ => (5 : ℝ))} = univ := by
    refine eq_univ_of_forall fun x => ?_
    simp only [Set.mem_ofPred_eq, Finset.card_univ, Fintype.card_unit, Nat.cast_one,
      Real.log_one, mul_zero, Real.sqrt_zero, add_zero, zero_add, sup'_const]
    linarith
  rw [this, probReal_univ]; norm_num

/-- Negative control, `p > 0` dropped: `p = 0`, `f ≡ 0`, `μ₀ = 0`; the event is everything. -/
theorem max_tail_sharp_needs_p_pos :
    ¬ ((stdGaussian ℝ).real {_x | (0 : ℝ) + √(2 * log (univ : Finset Unit).card) +
        √(2 * log (1 / (0 : ℝ))) ≤
        (univ : Finset Unit).sup' univ_nonempty (fun _ => (0 : ℝ))} ≤ 0) := by
  have : {_x : ℝ | (0 : ℝ) + √(2 * log (univ : Finset Unit).card) +
      √(2 * log (1 / (0 : ℝ))) ≤
      (univ : Finset Unit).sup' univ_nonempty (fun _ => (0 : ℝ))} = univ :=
    eq_univ_of_forall fun x => by simp
  rw [this, probReal_univ]; norm_num

/-- Positive control for `max_lipschitz_tail_sharp`: two readings on `ℝ³`, `p = 10⁻⁴`. -/
example (e : EuclideanSpace ℝ (Fin 3)) :
    (stdGaussian (EuclideanSpace ℝ (Fin 3))).real {z |
      max (∫ y, ‖y‖ ∂stdGaussian (EuclideanSpace ℝ (Fin 3)))
        (∫ y, ‖y - e‖ ∂stdGaussian (EuclideanSpace ℝ (Fin 3))) +
        √(2 * log (univ : Finset Bool).card) + √(2 * log (1 / (1e-4 : ℝ))) ≤
        (univ : Finset Bool).sup' univ_nonempty (fun b => if b then ‖z‖ else ‖z - e‖)} ≤
      1e-4 := by
  refine max_lipschitz_tail_sharp univ univ_nonempty
    (fun (b : Bool) (z : EuclideanSpace ℝ (Fin 3)) => if b then ‖z‖ else ‖z - e‖)
    (fun b _ => ?_) (fun b _ => ?_) (by norm_num) (by norm_num)
  · cases b
    · refine LipschitzWith.of_dist_le_mul fun x y => ?_
      simp only [Bool.false_eq_true, ↓reduceIte, NNReal.coe_one, one_mul, dist_eq_norm]
      simpa using abs_norm_sub_norm_le (x - e) (y - e)
    · simpa using lipschitzWith_one_norm
  · cases b
    · exact le_max_right _ _
    · exact le_max_left _ _

/-- Positive control for `abc1_tail_sharp`: one station block, one sample read on component 0,
the identity radius, `Q = id`, `μ₀` the mean of the reading, `p = 10⁻⁴`. -/
example : (stdGaussian (EuclideanSpace ℝ (Fin 1))).real {z |
      (∫ y, ‖ContinuousLinearMap.adjoint (ContinuousLinearMap.id ℝ (R Unit))
        (blockRadial id (readBlocks (fun r : Unit × Fin 3 => if r.2 = 0 then {0} else ∅)
          (fun _ _ => 1) y))‖ ∂stdGaussian (EuclideanSpace ℝ (Fin 1))) +
        √(2 * log (Fintype.card Unit)) + √(2 * log (1 / (1e-4 : ℝ))) ≤
      ‖ContinuousLinearMap.adjoint (ContinuousLinearMap.id ℝ (R Unit))
        (blockRadial id (readBlocks (fun r : Unit × Fin 3 => if r.2 = 0 then {0} else ∅)
          (fun _ _ => 1) z))‖} ≤ 1e-4 := by
  refine abc1_tail_sharp (σ := Unit) (fun _ r => if r.2 = 0 then {0} else ∅) (fun _ => ?_)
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

end TTMT.Controls5
