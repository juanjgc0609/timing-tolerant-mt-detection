/-
Copyright (c) 2026 Juan José Gordillo Córdoba. All rights reserved.
Released under Apache 2.0 license.
-/
import TTMT.GaussSecondMoment
import TTMT.Controls5

/-!
# Controls (rule 40) for `E f_s ≤ √6`

Covers `GaussSecondMoment.lean`. A negative control drops ONE hypothesis and shows that the
conclusion fails on an explicit configuration (white noise on `ℝ¹`, one station block). A positive
control instantiates the theorem.

Hypotheses with a negative control:
- `integral_inner_sq_le`: rows of norm `≤ 1` (a row `2·e₀`), disjoint supports (two components
  read the same sample), good radius (`r(t) = 2t`, which breaks `r(t) ≤ t`).
- `integral_readScore_sq_le`: `‖Q y‖ ≤ ‖y‖` (`Q = 2·id`).

Tightness: with `Q = id` on `F = ℝ³` and three components reading three independent samples,
`E f² = dim F`, so the second-moment bound of `integral_readScore_sq_le` is attained.

Positive control: a one-block instance of `abc1_tail_six` (`μ₀ = √6` with no mean hypothesis).

Exempt, with the reason: `integral_readScore_le` and `abc1_tail_six` take the hypotheses of
`integral_readScore_sq_le` (controlled here) and pass them on unchanged; `finrank F ≤ 6` in
`abc1_tail_six` only feeds `√(finrank F) ≤ √6`, and the tightness control shows that the
dimension cannot be dropped from the second moment.
-/

open MeasureTheory ProbabilityTheory Real Set Finset

open scoped RealInnerProductSpace

namespace TTMT.Controls6

/-- `r(t) = c·t` acts on a vector as multiplication by `c`. -/
lemma radial_mul (c : ℝ) {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (x : E) :
    radial (fun t => c * t) x = c • x := by
  by_cases hx : x = 0
  · simp [radial, hx]
  · simp only [radial]
    rw [mul_div_assoc, div_self (norm_ne_zero_iff.mpr hx), mul_one]

lemma blockRadial_mul (c : ℝ) {κ : Type*} [Fintype κ] (v : R κ) :
    blockRadial (fun t => c * t) v = c • v := by
  ext b i
  simp only [blockRadial, PiLp.toLp_apply, radial_mul, PiLp.smul_apply]

lemma blockRadial_id' {κ : Type*} [Fintype κ] (v : R κ) : blockRadial id v = v := by
  have h : (id : ℝ → ℝ) = fun t => 1 * t := funext fun t => (one_mul t).symm
  rw [h, blockRadial_mul, one_smul]

/-- For a linear radius, `E⟪u, c·A z⟫² = c² ‖Σ_j u_j a_j‖²`. -/
lemma integral_inner_linear {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] (c : ℝ)
    (S : κ × Fin 3 → Finset ι) (k : κ × Fin 3 → ι → ℝ) (u : R κ) :
    ∫ z, ⟪u, c • readBlocks S k z⟫ ^ 2 ∂stdGaussian (EuclideanSpace ℝ ι) =
      c ^ 2 * ‖∑ j : κ × Fin 3, u j.1 j.2 • rowVec S k j‖ ^ 2 := by
  have e : ∀ z : EuclideanSpace ℝ ι, ⟪u, c • readBlocks S k z⟫ ^ 2 =
      c ^ 2 * ⟪∑ j : κ × Fin 3, u j.1 j.2 • rowVec S k j, z⟫ ^ 2 := by
    intro z
    rw [real_inner_smul_right, inner_R_eq_sum, sum_inner, mul_pow]
    congr 2
    refine sum_congr rfl fun j _ => ?_
    rw [real_inner_smul_left, ← read_eq_inner]
    rfl
  simp_rw [e]
  rw [integral_const_mul, integral_inner_sq_stdGaussian]

/-- The unit vector of component `0` of the single block. -/
noncomputable def u0 : R Unit := WithLp.toLp 2 fun _ => EuclideanSpace.single 0 1

lemma norm_u0 : ‖u0‖ ^ 2 = 1 := by
  rw [norm_R_sq]; simp [u0]; decide

/-- Reading of component `0` only: sample `0`, weight `w`. -/
def S0 : Unit × Fin 3 → Finset (Fin 1) := fun r => if r.2 = 0 then {0} else ∅

lemma sum_u0_rowVec (w : ℝ) :
    ‖∑ j : Unit × Fin 3, u0 j.1 j.2 • rowVec S0 (fun _ _ => w) j‖ ^ 2 = w ^ 2 := by
  rw [EuclideanSpace.norm_sq_eq]
  simp [u0, S0, rowVec, Fintype.sum_prod_type]

/-- Negative control, row norm `≤ 1` dropped: the row `2·e₀` gives `E⟪u, A z⟫² = 4 > 1 = ‖u‖²`. -/
theorem second_moment_needs_row_norm :
    ¬ (∫ z, ⟪u0, blockRadial id (readBlocks S0 (fun _ _ => 2) z)⟫ ^ 2
        ∂stdGaussian (EuclideanSpace ℝ (Fin 1)) ≤ ‖u0‖ ^ 2) := by
  have h := integral_inner_linear 1 S0 (fun _ _ => (2 : ℝ)) u0
  simp only [one_smul, sum_u0_rowVec] at h
  simp only [blockRadial_id', h, norm_u0]; norm_num

/-- Negative control, good radius dropped: `r(t) = 2t` (so `r(t) ≤ t` fails) gives
`E⟪u, φ(A z)⟫² = 4 > 1`. -/
theorem second_moment_needs_goodRadius :
    ¬ (∫ z, ⟪u0, blockRadial (fun t => 2 * t) (readBlocks S0 (fun _ _ => 1) z)⟫ ^ 2
        ∂stdGaussian (EuclideanSpace ℝ (Fin 1)) ≤ ‖u0‖ ^ 2) := by
  have h := integral_inner_linear 2 S0 (fun _ _ => (1 : ℝ)) u0
  simp only [sum_u0_rowVec] at h
  simp only [blockRadial_mul, h, norm_u0]; norm_num

/-- Components `0` and `1` both read sample `0` (supports not disjoint). -/
def S01 : Unit × Fin 3 → Finset (Fin 1) := fun r => if r.2 = 2 then ∅ else {0}

noncomputable def u01 : R Unit :=
  WithLp.toLp 2 fun _ => EuclideanSpace.single 0 1 + EuclideanSpace.single 1 1

/-- Negative control, disjoint supports dropped: `E⟪u, A z⟫² = 4 > 2 = ‖u‖²`. -/
theorem second_moment_needs_disjoint :
    ¬ (∫ z, ⟪u01, blockRadial id (readBlocks S01 (fun _ _ => 1) z)⟫ ^ 2
        ∂stdGaussian (EuclideanSpace ℝ (Fin 1)) ≤ ‖u01‖ ^ 2) := by
  have h := integral_inner_linear 1 S01 (fun _ _ => (1 : ℝ)) u01
  have hs : ‖∑ j : Unit × Fin 3, u01 j.1 j.2 • rowVec S01 (fun _ _ => 1) j‖ ^ 2 = 4 := by
    rw [EuclideanSpace.norm_sq_eq]
    simp [u01, S01, rowVec, Fintype.sum_prod_type, Fin.sum_univ_three]; norm_num
  have hu : ‖u01‖ ^ 2 = 2 := by
    rw [norm_R_sq]; simp [u01, Fintype.sum_prod_type, Fin.sum_univ_three]; norm_num
  simp only [one_smul, hs] at h
  simp only [blockRadial_id', h, hu]; norm_num

lemma finrank_R_unit : Module.finrank ℝ (R Unit) = 3 := by
  rw [(WithLp.linearEquiv 2 ℝ (Unit → EuclideanSpace ℝ (Fin 3))).finrank_eq]
  rw [Module.finrank_pi_fintype]
  simp

/-- Negative control, `‖Q y‖ ≤ ‖y‖` dropped: `Q = 2·id` on `F = ℝ³` gives `E f² = 4 > 3 = dim F`. -/
theorem score_sq_needs_contraction :
    ¬ (∫ z, ‖ContinuousLinearMap.adjoint ((2 : ℝ) • ContinuousLinearMap.id ℝ (R Unit))
        (blockRadial id (readBlocks S0 (fun _ _ => 1) z))‖ ^ 2
        ∂stdGaussian (EuclideanSpace ℝ (Fin 1)) ≤ Module.finrank ℝ (R Unit)) := by
  have hadj : ContinuousLinearMap.adjoint ((2 : ℝ) • ContinuousLinearMap.id ℝ (R Unit)) =
      (2 : ℝ) • ContinuousLinearMap.id ℝ (R Unit) := by
    rw [LinearIsometryEquiv.map_smulₛₗ, ContinuousLinearMap.adjoint_id]; simp
  have e : ∀ z : EuclideanSpace ℝ (Fin 1),
      ‖ContinuousLinearMap.adjoint ((2 : ℝ) • ContinuousLinearMap.id ℝ (R Unit))
        (blockRadial id (readBlocks S0 (fun _ _ => 1) z))‖ ^ 2 =
      ⟪u0, (2 : ℝ) • readBlocks S0 (fun _ _ => 1) z⟫ ^ 2 := by
    intro z
    rw [hadj, blockRadial_id', norm_R_sq, inner_R_eq_sum]
    simp [u0, S0, readBlocks, Fintype.sum_prod_type, Fin.sum_univ_three]
  have h := integral_inner_linear 2 S0 (fun _ _ => (1 : ℝ)) u0
  simp only [sum_u0_rowVec] at h
  simp only [e, h, finrank_R_unit]; norm_num

/-- Component `c` of the single block reads sample `c` (three independent samples). -/
def S3 : Unit × Fin 3 → Finset (Fin 3) := fun r => {r.2}

lemma integrable_inner_sq {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] (a : E) :
    Integrable (fun z => ⟪a, z⟫ ^ 2) (stdGaussian E) := by
  refine Integrable.mono' (((IsGaussian.memLp_two_id (μ := stdGaussian E)).integrable_norm_pow
    two_ne_zero).const_mul (‖a‖ ^ 2))
    ((continuous_const.inner continuous_id).pow 2).aestronglyMeasurable (ae_of_all _ fun z => ?_)
  rw [Real.norm_eq_abs, abs_pow, ← mul_pow]
  exact pow_le_pow_left₀ (abs_nonneg _) (abs_real_inner_le_norm _ _) 2

/-- Tightness of `integral_readScore_sq_le`: `Q = id` on `F = ℝ³`, three components reading three
independent samples, identity radius: `E f² = 3 = dim F`. -/
theorem score_sq_tight :
    ∫ z, ‖ContinuousLinearMap.adjoint (ContinuousLinearMap.id ℝ (R Unit))
        (blockRadial id (readBlocks S3 (fun _ _ => 1) z))‖ ^ 2
        ∂stdGaussian (EuclideanSpace ℝ (Fin 3)) = Module.finrank ℝ (R Unit) := by
  have e : ∀ z : EuclideanSpace ℝ (Fin 3),
      ‖ContinuousLinearMap.adjoint (ContinuousLinearMap.id ℝ (R Unit))
        (blockRadial id (readBlocks S3 (fun _ _ => 1) z))‖ ^ 2 =
      ∑ c : Fin 3, ⟪EuclideanSpace.single c (1 : ℝ), z⟫ ^ 2 := by
    intro z
    rw [ContinuousLinearMap.adjoint_id, blockRadial_id', norm_R_sq]
    simp [S3, readBlocks, Fintype.sum_prod_type, EuclideanSpace.inner_single_left]
  simp only [e]
  rw [integral_finsetSum _ fun c _ => integrable_inner_sq _]
  simp [integral_inner_sq_stdGaussian, finrank_R_unit]

/-- Positive control for `abc1_tail_six`: one station block, one sample read on component 0, the
identity radius, `Q = id` on `F = ℝ³` (`dim F = 3 ≤ 6`), `p = 10⁻⁴`; no mean hypothesis. -/
example : (stdGaussian (EuclideanSpace ℝ (Fin 1))).real {z |
      √6 + √(2 * log (Fintype.card Unit)) + √(2 * log (1 / (1e-4 : ℝ))) ≤
      ‖ContinuousLinearMap.adjoint (ContinuousLinearMap.id ℝ (R Unit))
        (blockRadial id (readBlocks S0 (fun _ _ => 1) z))‖} ≤ 1e-4 := by
  refine abc1_tail_six (σ := Unit) (fun _ => S0) (fun _ => ?_)
    (fun _ _ _ => 1) (fun _ r => ?_) goodRadius_id (ContinuousLinearMap.id ℝ (R Unit))
    (fun y => le_rfl) (by rw [finrank_R_unit]; norm_num) (fun _ => ()) (by norm_num) (by norm_num)
  · intro r _ r' _ hne
    simp only [Function.onFun, S0]
    by_cases h : r.2 = 0
    · by_cases h' : r'.2 = 0
      · exact absurd (Prod.ext (Subsingleton.elim _ _) (h.trans h'.symm)) hne
      · simp [h']
    · simp [h]
  · by_cases h : r.2 = 0 <;> simp [S0, h]

end TTMT.Controls6
