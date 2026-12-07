/-
Copyright (c) 2026 Juan José Gordillo Córdoba. All rights reserved.
Released under Apache 2.0 license.
-/
import TTMT.GaussMaxSharp

/-!
# Second moment of a reading: `E f_s ≤ √(dim F)`

For white Gaussian noise `z`, a reading `A_s` with rows of norm `≤ 1` on disjoint supports, a good
radial map `φ` and `‖Q y‖ ≤ ‖y‖`, the transformed reading `w = φ(A_s z)` has a diagonal second
moment matrix with diagonal `≤ 1`. Then `E ‖Q† w‖² ≤ dim F`, and `E ‖Q† w‖ ≤ √(dim F)`. With
`dim F = 6` (moment tensors) this is the `√6` of AA.9.5 and AB.C.1.
-/

open MeasureTheory ProbabilityTheory Real Set Finset
open scoped RealInnerProductSpace

namespace TTMT

section SecondMoment

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- Sign flip of the coordinates in `s`. -/
noncomputable def flipL (s : Finset ι) : EuclideanSpace ℝ ι ≃ₗᵢ[ℝ] EuclideanSpace ℝ ι where
  toFun z := WithLp.toLp 2 fun i => (if i ∈ s then -1 else 1) * z i
  invFun z := WithLp.toLp 2 fun i => (if i ∈ s then -1 else 1) * z i
  map_add' x y := by ext i; simp [mul_add]
  map_smul' c x := by ext i; simp only [PiLp.smul_apply, smul_eq_mul, RingHom.id_apply]; ring
  left_inv z := by ext i; dsimp only; split_ifs <;> ring
  right_inv z := by ext i; dsimp only; split_ifs <;> ring
  norm_map' z := by
    simp only [LinearEquiv.coe_mk, LinearMap.coe_mk, AddHom.coe_mk]
    rw [EuclideanSpace.norm_eq, EuclideanSpace.norm_eq]
    congr 1
    refine sum_congr rfl fun i _ => ?_
    simp only [PiLp.toLp_apply, Real.norm_eq_abs, sq_abs]
    split_ifs <;> ring

lemma flipL_apply (s : Finset ι) (z : EuclideanSpace ℝ ι) (i : ι) :
    flipL s z i = (if i ∈ s then -1 else 1) * z i := rfl

lemma stdGaussian_flip (s : Finset ι) :
    (stdGaussian (EuclideanSpace ℝ ι)).map (flipL s) = stdGaussian (EuclideanSpace ℝ ι) :=
  stdGaussian_map (flipL s)

variable {κ : Type*} [Fintype κ] [DecidableEq κ]

/-- A reading row after flipping the support of row `j`. -/
lemma read_flip {S : κ × Fin 3 → Finset ι}
    (hS : Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) S) (k : κ × Fin 3 → ι → ℝ)
    (j j' : κ × Fin 3) (z : EuclideanSpace ℝ ι) :
    ∑ i ∈ S j', k j' i * flipL (S j) z i =
      (if j' = j then -1 else 1) * ∑ i ∈ S j', k j' i * z i := by
  by_cases h : j' = j
  · subst h
    simp only [ite_true, flipL_apply, mul_sum]
    refine sum_congr rfl fun i hi => ?_
    rw [if_pos hi]; ring
  · simp only [h, ite_false, one_mul, flipL_apply]
    refine sum_congr rfl fun i hi => ?_
    have hd := hS (mem_coe.mpr (mem_univ j')) (mem_coe.mpr (mem_univ j)) h
    have : i ∉ S j := Finset.disjoint_left.mp hd hi
    rw [if_neg this, one_mul]

/-- Component `(b, c)` of the transformed reading. -/
noncomputable def wcomp (S : κ × Fin 3 → Finset ι) (k : κ × Fin 3 → ι → ℝ) (r : ℝ → ℝ)
    (z : EuclideanSpace ℝ ι) (j : κ × Fin 3) : ℝ :=
  (blockRadial r (readBlocks S k z)) j.1 j.2

lemma wcomp_eq (S : κ × Fin 3 → Finset ι) (k : κ × Fin 3 → ι → ℝ) (r : ℝ → ℝ)
    (z : EuclideanSpace ℝ ι) (j : κ × Fin 3) :
    wcomp S k r z j = (r ‖readBlocks S k z j.1‖ / ‖readBlocks S k z j.1‖) *
      ∑ i ∈ S j, k j i * z i := by
  simp [wcomp, blockRadial, radial, readBlocks]

lemma norm_readBlocks_flip {S : κ × Fin 3 → Finset ι}
    (hS : Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) S) (k : κ × Fin 3 → ι → ℝ)
    (j : κ × Fin 3) (z : EuclideanSpace ℝ ι) (b : κ) :
    ‖readBlocks S k (flipL (S j) z) b‖ = ‖readBlocks S k z b‖ := by
  rw [EuclideanSpace.norm_eq, EuclideanSpace.norm_eq]
  congr 1
  refine sum_congr rfl fun c _ => ?_
  simp only [readBlocks, PiLp.toLp_apply, Real.norm_eq_abs, sq_abs]
  rw [read_flip hS k j (b, c) z]
  split_ifs <;> ring

lemma wcomp_flip {S : κ × Fin 3 → Finset ι}
    (hS : Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) S) (k : κ × Fin 3 → ι → ℝ)
    (r : ℝ → ℝ) (j j' : κ × Fin 3) (z : EuclideanSpace ℝ ι) :
    wcomp S k r (flipL (S j) z) j' = (if j' = j then -1 else 1) * wcomp S k r z j' := by
  rw [wcomp_eq, wcomp_eq, norm_readBlocks_flip hS k j z, read_flip hS k j j' z]
  ring

/-- The row `j` of the reading as a vector of `ℝ^ι`. -/
noncomputable def rowVec (S : κ × Fin 3 → Finset ι) (k : κ × Fin 3 → ι → ℝ) (j : κ × Fin 3) :
    EuclideanSpace ℝ ι :=
  WithLp.toLp 2 fun i => if i ∈ S j then k j i else 0

omit [DecidableEq κ] in
lemma read_eq_inner (S : κ × Fin 3 → Finset ι) (k : κ × Fin 3 → ι → ℝ) (j : κ × Fin 3)
    (z : EuclideanSpace ℝ ι) : ∑ i ∈ S j, k j i * z i = ⟪rowVec S k j, z⟫ := by
  rw [PiLp.inner_apply]
  simp only [rowVec, PiLp.toLp_apply, RCLike.inner_apply, conj_trivial]
  rw [← Finset.sum_filter_add_sum_filter_not univ (· ∈ S j)]
  rw [Finset.filter_mem_eq_inter, Finset.univ_inter]
  have h0 : ∑ x ∈ univ.filter (fun x => x ∉ S j), z x * (if x ∈ S j then k j x else 0) = 0 :=
    Finset.sum_eq_zero fun x hx => by rw [if_neg (Finset.mem_filter.mp hx).2, mul_zero]
  rw [h0, add_zero]
  refine sum_congr rfl fun i hi => ?_
  rw [if_pos hi]; ring

omit [DecidableEq κ] in
lemma norm_rowVec_sq_le (S : κ × Fin 3 → Finset ι) (k : κ × Fin 3 → ι → ℝ)
    (hk : ∀ r, ∑ i ∈ S r, k r i ^ 2 ≤ 1) (j : κ × Fin 3) : ‖rowVec S k j‖ ^ 2 ≤ 1 := by
  rw [EuclideanSpace.norm_sq_eq]
  simp only [rowVec, PiLp.toLp_apply, Real.norm_eq_abs, sq_abs]
  calc ∑ i, (if i ∈ S j then k j i else 0) ^ 2 = ∑ i ∈ S j, k j i ^ 2 := by
        rw [← Finset.sum_filter_add_sum_filter_not univ (· ∈ S j), Finset.filter_mem_eq_inter,
          Finset.univ_inter]
        have h0 : ∑ x ∈ univ.filter (fun x => x ∉ S j), (if x ∈ S j then k j x else 0) ^ 2 = 0 :=
          Finset.sum_eq_zero fun x hx => by rw [if_neg (Finset.mem_filter.mp hx).2]; ring
        rw [h0, add_zero]
        exact sum_congr rfl fun i hi => by rw [if_pos hi]
    _ ≤ 1 := hk j

/-- `E⟪a, z⟫² = ‖a‖²` for white noise. -/
lemma integral_inner_sq_stdGaussian {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] (a : E) :
    ∫ z, ⟪a, z⟫ ^ 2 ∂(stdGaussian E) = ‖a‖ ^ 2 := by
  have h := covarianceBilin_apply (μ := stdGaussian E) IsGaussian.memLp_two_id a a
  have e0 : ∫ x, id x ∂(stdGaussian E) = 0 := integral_id_stdGaussian
  rw [covarianceBilin_stdGaussian, e0] at h
  simp only [sub_zero] at h
  rw [innerSL_apply_apply, real_inner_self_eq_norm_sq] at h
  rw [h]; congr 1; funext z; ring

lemma abs_wcomp_le {r : ℝ → ℝ} (hr : GoodRadius r) (S : κ × Fin 3 → Finset ι)
    (k : κ × Fin 3 → ι → ℝ) (z : EuclideanSpace ℝ ι) (j : κ × Fin 3) :
    |wcomp S k r z j| ≤ |⟪rowVec S k j, z⟫| := by
  rw [wcomp_eq, read_eq_inner, abs_mul]
  set t := ‖readBlocks S k z j.1‖
  have hρ : |r t / t| ≤ 1 := by
    rcases eq_or_lt_of_le (show 0 ≤ t from norm_nonneg _) with h | h
    · rw [← h]; simp
    · rw [abs_of_nonneg (div_nonneg (hr.nonneg _ h.le) h.le), div_le_one h]
      exact hr.le_self _ h.le
  calc |r t / t| * |⟪rowVec S k j, z⟫| ≤ 1 * |⟪rowVec S k j, z⟫| :=
        mul_le_mul_of_nonneg_right hρ (abs_nonneg _)
    _ = _ := one_mul _

lemma abs_wcomp_le_norm {r : ℝ → ℝ} (hr : GoodRadius r) (S : κ × Fin 3 → Finset ι)
    (k : κ × Fin 3 → ι → ℝ) (hk : ∀ r, ∑ i ∈ S r, k r i ^ 2 ≤ 1) (z : EuclideanSpace ℝ ι)
    (j : κ × Fin 3) : |wcomp S k r z j| ≤ ‖z‖ := by
  refine (abs_wcomp_le hr S k z j).trans ((abs_real_inner_le_norm _ _).trans ?_)
  have h1 : ‖rowVec S k j‖ ≤ 1 := by
    have := norm_rowVec_sq_le S k hk j
    nlinarith [norm_nonneg (rowVec S k j)]
  calc ‖rowVec S k j‖ * ‖z‖ ≤ 1 * ‖z‖ := mul_le_mul_of_nonneg_right h1 (norm_nonneg _)
    _ = ‖z‖ := one_mul _

lemma continuous_wcomp {r : ℝ → ℝ} (hr : GoodRadius r) {S : κ × Fin 3 → Finset ι}
    (hS : Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) S) (k : κ × Fin 3 → ι → ℝ)
    (hk : ∀ r, ∑ i ∈ S r, k r i ^ 2 ≤ 1) (j : κ × Fin 3) :
    Continuous fun z => wcomp S k r z j := by
  have hc := ((blockRadial_lipschitz (κ := κ) hr).comp (readBlocks_lipschitz S hS k hk)).continuous
  unfold wcomp
  exact (PiLp.continuous_apply 2 _ j.2).comp ((PiLp.continuous_apply 2 _ j.1).comp hc)

/-- **Cross moments vanish** (sign symmetry of each row). -/
lemma integral_wcomp_cross {r : ℝ → ℝ} (hr : GoodRadius r) {S : κ × Fin 3 → Finset ι}
    (hS : Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) S) (k : κ × Fin 3 → ι → ℝ)
    (hk : ∀ r, ∑ i ∈ S r, k r i ^ 2 ≤ 1) {j j' : κ × Fin 3} (hne : j ≠ j') :
    ∫ z, wcomp S k r z j * wcomp S k r z j' ∂stdGaussian (EuclideanSpace ℝ ι) = 0 := by
  have hc := (continuous_wcomp hr hS k hk j).mul (continuous_wcomp hr hS k hk j')
  have h := integral_map (μ := stdGaussian (EuclideanSpace ℝ ι)) (flipL (S j)).continuous.aemeasurable
    hc.aestronglyMeasurable
  rw [stdGaussian_flip] at h
  have e : ∀ z, wcomp S k r (flipL (S j) z) j * wcomp S k r (flipL (S j) z) j' =
      -(wcomp S k r z j * wcomp S k r z j') := fun z => by
    rw [wcomp_flip hS, wcomp_flip hS, if_pos rfl, if_neg hne.symm]; ring
  simp only [Pi.mul_apply, e, integral_neg] at h
  linarith

lemma integral_wcomp_sq_le {r : ℝ → ℝ} (hr : GoodRadius r) {S : κ × Fin 3 → Finset ι}
    (hS : Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) S) (k : κ × Fin 3 → ι → ℝ)
    (hk : ∀ r, ∑ i ∈ S r, k r i ^ 2 ≤ 1) (j : κ × Fin 3) :
    ∫ z, wcomp S k r z j * wcomp S k r z j ∂stdGaussian (EuclideanSpace ℝ ι) ≤ 1 := by
  set γ := stdGaussian (EuclideanSpace ℝ ι)
  have hn2 : Integrable (fun z : EuclideanSpace ℝ ι => ‖z‖ ^ 2) γ :=
    (IsGaussian.memLp_two_id (μ := γ)).integrable_norm_pow two_ne_zero
  have hi2 : Integrable (fun z => ⟪rowVec S k j, z⟫ ^ 2) γ := by
    refine Integrable.mono' (hn2.const_mul (‖rowVec S k j‖ ^ 2)) (by fun_prop)
      (ae_of_all _ fun z => ?_)
    calc ‖⟪rowVec S k j, z⟫ ^ 2‖ = |⟪rowVec S k j, z⟫| ^ 2 := by rw [Real.norm_eq_abs, abs_pow]
      _ ≤ (‖rowVec S k j‖ * ‖z‖) ^ 2 :=
          pow_le_pow_left₀ (abs_nonneg _) (abs_real_inner_le_norm _ _) 2
      _ = ‖rowVec S k j‖ ^ 2 * ‖z‖ ^ 2 := mul_pow _ _ _
  calc ∫ z, wcomp S k r z j * wcomp S k r z j ∂γ ≤ ∫ z, ⟪rowVec S k j, z⟫ ^ 2 ∂γ := by
        refine integral_mono_of_nonneg (ae_of_all _ fun z => mul_self_nonneg _) hi2
          (ae_of_all _ fun z => ?_)
        have := abs_wcomp_le hr S k z j
        show wcomp S k r z j * wcomp S k r z j ≤ ⟪rowVec S k j, z⟫ ^ 2
        calc wcomp S k r z j * wcomp S k r z j = |wcomp S k r z j| * |wcomp S k r z j| :=
              (abs_mul_abs_self _).symm
          _ ≤ |⟪rowVec S k j, z⟫| * |⟪rowVec S k j, z⟫| :=
              mul_le_mul this this (abs_nonneg _) (abs_nonneg _)
          _ = ⟪rowVec S k j, z⟫ ^ 2 := by rw [abs_mul_abs_self, sq]
    _ = ‖rowVec S k j‖ ^ 2 := integral_inner_sq_stdGaussian _
    _ ≤ 1 := norm_rowVec_sq_le S k hk j

omit [DecidableEq κ] in
lemma inner_R_eq_sum (u w : R κ) : ⟪u, w⟫ = ∑ j : κ × Fin 3, u j.1 j.2 * w j.1 j.2 := by
  rw [PiLp.inner_apply, Fintype.sum_prod_type]
  refine sum_congr rfl fun b _ => ?_
  rw [PiLp.inner_apply]
  refine sum_congr rfl fun c _ => ?_
  simp only [RCLike.inner_apply, conj_trivial]; ring

omit [DecidableEq κ] in
lemma norm_R_sq (u : R κ) : ‖u‖ ^ 2 = ∑ j : κ × Fin 3, u j.1 j.2 ^ 2 := by
  rw [PiLp.norm_sq_eq_of_L2, Fintype.sum_prod_type]
  refine sum_congr rfl fun b _ => ?_
  rw [EuclideanSpace.norm_sq_eq]
  simp only [Real.norm_eq_abs, sq_abs]

lemma integrable_wcomp_mul {r : ℝ → ℝ} (hr : GoodRadius r) {S : κ × Fin 3 → Finset ι}
    (hS : Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) S) (k : κ × Fin 3 → ι → ℝ)
    (hk : ∀ r, ∑ i ∈ S r, k r i ^ 2 ≤ 1) (j j' : κ × Fin 3) :
    Integrable (fun z => wcomp S k r z j * wcomp S k r z j') (stdGaussian (EuclideanSpace ℝ ι)) := by
  have hn2 : Integrable (fun z : EuclideanSpace ℝ ι => ‖z‖ ^ 2) (stdGaussian (EuclideanSpace ℝ ι)) :=
    (IsGaussian.memLp_two_id (μ := stdGaussian (EuclideanSpace ℝ ι))).integrable_norm_pow
      two_ne_zero
  refine Integrable.mono' hn2 ((continuous_wcomp hr hS k hk j).mul
    (continuous_wcomp hr hS k hk j')).aestronglyMeasurable (ae_of_all _ fun z => ?_)
  rw [Real.norm_eq_abs, abs_mul, sq]
  exact mul_le_mul (abs_wcomp_le_norm hr S k hk z j) (abs_wcomp_le_norm hr S k hk z j')
    (abs_nonneg _) (norm_nonneg _)

/-- **Second moments of a transformed reading.** `E⟪u, φ(A z)⟫² ≤ ‖u‖²` for every `u`. -/
theorem integral_inner_sq_le {r : ℝ → ℝ} (hr : GoodRadius r) {S : κ × Fin 3 → Finset ι}
    (hS : Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) S) (k : κ × Fin 3 → ι → ℝ)
    (hk : ∀ r, ∑ i ∈ S r, k r i ^ 2 ≤ 1) (u : R κ) :
    ∫ z, ⟪u, blockRadial r (readBlocks S k z)⟫ ^ 2 ∂stdGaussian (EuclideanSpace ℝ ι) ≤ ‖u‖ ^ 2 := by
  set γ := stdGaussian (EuclideanSpace ℝ ι)
  have e : ∀ z, ⟪u, blockRadial r (readBlocks S k z)⟫ ^ 2 =
      ∑ j : κ × Fin 3, ∑ j' : κ × Fin 3,
        (u j.1 j.2 * u j'.1 j'.2) * (wcomp S k r z j * wcomp S k r z j') := by
    intro z
    rw [inner_R_eq_sum, sq, Finset.sum_mul_sum]
    refine sum_congr rfl fun j _ => sum_congr rfl fun j' _ => ?_
    simp only [wcomp]; ring
  simp_rw [e]
  rw [integral_finsetSum _ fun j _ => integrable_finsetSum _ fun j' _ =>
    (integrable_wcomp_mul hr hS k hk j j').const_mul _]
  have hdiag : ∀ j : κ × Fin 3, ∫ z, ∑ j' : κ × Fin 3,
      (u j.1 j.2 * u j'.1 j'.2) * (wcomp S k r z j * wcomp S k r z j') ∂γ ≤ u j.1 j.2 ^ 2 := by
    intro j
    rw [integral_finsetSum _ fun j' _ => (integrable_wcomp_mul hr hS k hk j j').const_mul _]
    have hoff : ∀ j' ∈ (univ : Finset (κ × Fin 3)), j' ≠ j →
        ∫ z, (u j.1 j.2 * u j'.1 j'.2) * (wcomp S k r z j * wcomp S k r z j') ∂γ = 0 := by
      intro j' _ hne
      rw [integral_const_mul, integral_wcomp_cross hr hS k hk (Ne.symm hne), mul_zero]
    rw [Finset.sum_eq_single j hoff (fun h => absurd (Finset.mem_univ j) h)]
    rw [integral_const_mul]
    calc u j.1 j.2 * u j.1 j.2 * ∫ z, wcomp S k r z j * wcomp S k r z j ∂γ
        ≤ u j.1 j.2 * u j.1 j.2 * 1 :=
          mul_le_mul_of_nonneg_left (integral_wcomp_sq_le hr hS k hk j) (mul_self_nonneg _)
      _ = u j.1 j.2 ^ 2 := by ring
  rw [norm_R_sq]
  exact sum_le_sum fun j _ => hdiag j

end SecondMoment

section Score

variable {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ]
  {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F] [FiniteDimensional ℝ F]

omit [DecidableEq κ] in
lemma norm_readScore_le {r : ℝ → ℝ} (hr : GoodRadius r) {S : κ × Fin 3 → Finset ι}
    (hS : Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) S) (k : κ × Fin 3 → ι → ℝ)
    (hk : ∀ r, ∑ i ∈ S r, k r i ^ 2 ≤ 1) (z : EuclideanSpace ℝ ι) :
    ‖blockRadial r (readBlocks S k z)‖ ≤ ‖z‖ := by
  have h := ((blockRadial_lipschitz (κ := κ) hr).comp (readBlocks_lipschitz S hS k hk)).dist_le_mul
    z 0
  have h0 : blockRadial r (readBlocks S k (0 : EuclideanSpace ℝ ι)) = 0 := by
    ext b c
    simp [blockRadial, radial, readBlocks]
  simp only [Function.comp_apply, h0, dist_zero_right, NNReal.coe_one, one_mul, mul_one] at h
  exact h

/-- **`E f_s² ≤ dim F`.** -/
theorem integral_readScore_sq_le {r : ℝ → ℝ} (hr : GoodRadius r) {S : κ × Fin 3 → Finset ι}
    (hS : Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) S) (k : κ × Fin 3 → ι → ℝ)
    (hk : ∀ r, ∑ i ∈ S r, k r i ^ 2 ≤ 1) (Q : F →L[ℝ] R κ) (hQ : ∀ y, ‖Q y‖ ≤ ‖y‖) :
    ∫ z, ‖ContinuousLinearMap.adjoint Q (blockRadial r (readBlocks S k z))‖ ^ 2
      ∂stdGaussian (EuclideanSpace ℝ ι) ≤ Module.finrank ℝ F := by
  set γ := stdGaussian (EuclideanSpace ℝ ι)
  set W : EuclideanSpace ℝ ι → R κ := fun z => blockRadial r (readBlocks S k z)
  set b := stdOrthonormalBasis ℝ F
  have hW : Continuous W := ((blockRadial_lipschitz (κ := κ) hr).comp
    (readBlocks_lipschitz S hS k hk)).continuous
  have e : ∀ z, ‖ContinuousLinearMap.adjoint Q (W z)‖ ^ 2 = ∑ e, ⟪Q (b e), W z⟫ ^ 2 := by
    intro z
    rw [← real_inner_self_eq_norm_sq, ← b.sum_inner_mul_inner]
    refine sum_congr rfl fun e _ => ?_
    rw [ContinuousLinearMap.adjoint_inner_left, ContinuousLinearMap.adjoint_inner_right,
      real_inner_comm (W z), sq]
  have hn2 : Integrable (fun z : EuclideanSpace ℝ ι => ‖z‖ ^ 2) γ :=
    (IsGaussian.memLp_two_id (μ := γ)).integrable_norm_pow two_ne_zero
  have hi : ∀ e, Integrable (fun z => ⟪Q (b e), W z⟫ ^ 2) γ := fun e => by
    refine Integrable.mono' (hn2.const_mul (‖Q (b e)‖ ^ 2))
      ((continuous_const.inner hW).pow 2).aestronglyMeasurable (ae_of_all _ fun z => ?_)
    calc ‖⟪Q (b e), W z⟫ ^ 2‖ = |⟪Q (b e), W z⟫| ^ 2 := by rw [Real.norm_eq_abs, abs_pow]
      _ ≤ (‖Q (b e)‖ * ‖z‖) ^ 2 := pow_le_pow_left₀ (abs_nonneg _)
          ((abs_real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_left
            (norm_readScore_le hr hS k hk z) (norm_nonneg _))) 2
      _ = ‖Q (b e)‖ ^ 2 * ‖z‖ ^ 2 := mul_pow _ _ _
  calc ∫ z, ‖ContinuousLinearMap.adjoint Q (W z)‖ ^ 2 ∂γ
        = ∫ z, ∑ e, ⟪Q (b e), W z⟫ ^ 2 ∂γ := integral_congr_ae (ae_of_all _ e)
    _ = ∑ e, ∫ z, ⟪Q (b e), W z⟫ ^ 2 ∂γ := integral_finsetSum _ fun e _ => hi e
    _ ≤ ∑ e : Fin (Module.finrank ℝ F), (1 : ℝ) := by
        refine sum_le_sum fun e _ => (integral_inner_sq_le hr hS k hk _).trans ?_
        have h1 := hQ (b e)
        rw [b.orthonormal.1 e] at h1
        nlinarith [norm_nonneg (Q (b e))]
    _ = Module.finrank ℝ F := by simp

/-- **`E f_s ≤ √(dim F)`**; with `dim F = 6` (moment tensors) this is the `√6` of AA.9.5 and
AB.C.1. -/
theorem integral_readScore_le {r : ℝ → ℝ} (hr : GoodRadius r) {S : κ × Fin 3 → Finset ι}
    (hS : Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) S) (k : κ × Fin 3 → ι → ℝ)
    (hk : ∀ r, ∑ i ∈ S r, k r i ^ 2 ≤ 1) (Q : F →L[ℝ] R κ) (hQ : ∀ y, ‖Q y‖ ≤ ‖y‖) :
    ∫ z, ‖ContinuousLinearMap.adjoint Q (blockRadial r (readBlocks S k z))‖
      ∂stdGaussian (EuclideanSpace ℝ ι) ≤ √(Module.finrank ℝ F) := by
  set γ := stdGaussian (EuclideanSpace ℝ ι)
  set f : EuclideanSpace ℝ ι → ℝ :=
    fun z => ‖ContinuousLinearMap.adjoint Q (blockRadial r (readBlocks S k z))‖
  have hQt : LipschitzWith 1 (ContinuousLinearMap.adjoint Q) := by
    refine LipschitzWith.of_dist_le_mul fun a b => ?_
    rw [NNReal.coe_one, one_mul, dist_eq_norm, dist_eq_norm, ← map_sub]
    exact norm_adjoint_le Q hQ _
  have hfl : LipschitzWith 1 f := by
    have h := lipschitzWith_one_norm.comp (hQt.comp ((blockRadial_lipschitz (κ := κ) hr).comp
      (readBlocks_lipschitz S hS k hk)))
    simp only [mul_one] at h
    exact h
  have hfi : Integrable f γ := integrable_of_lipschitz hfl
  have hf2i : Integrable (fun z => f z ^ 2) γ := by
    refine Integrable.mono' ((IsGaussian.memLp_two_id (μ := γ)).integrable_norm_pow two_ne_zero)
      (hfl.continuous.pow 2).aestronglyMeasurable (ae_of_all _ fun z => ?_)
    rw [Real.norm_eq_abs, abs_pow]
    refine pow_le_pow_left₀ (abs_nonneg _) ?_ 2
    rw [abs_of_nonneg (norm_nonneg _)]
    exact (norm_adjoint_le Q hQ _).trans (norm_readScore_le hr hS k hk z)
  have hJ : (∫ z, f z ∂γ) ^ 2 ≤ ∫ z, f z ^ 2 ∂γ :=
    (Even.convexOn_pow even_two).map_integral_le (continuous_pow 2).continuousOn isClosed_univ
      (ae_of_all _ fun _ => mem_univ _) hfi hf2i
  have h2 := hJ.trans (integral_readScore_sq_le hr hS k hk Q hQ)
  calc ∫ z, f z ∂γ ≤ |∫ z, f z ∂γ| := le_abs_self _
    _ = √((∫ z, f z ∂γ) ^ 2) := (Real.sqrt_sq_eq_abs _).symm
    _ ≤ √(Module.finrank ℝ F) := Real.sqrt_le_sqrt h2

end Score

section ABC1Six

variable {ι κ σ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ] [Fintype σ]
  [Nonempty σ] {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F] [FiniteDimensional ℝ F]

/-- **Proposition AB.C.1 with `μ₀ = √6`, no mean hypothesis.** Same setting as
`abc1_tail_sharp`; the parameter space `F` has dimension `≤ 6` (moment tensors), so
`E‖Q† φ(A_s z)‖ ≤ √6` holds by `integral_readScore_le` and the bound
`P(σ_φ ≥ √6 + √(2 log N) + √(2 log(1/p))) ≤ p` needs no further assumption. -/
theorem abc1_tail_six (S : σ → κ × Fin 3 → Finset ι)
    (hS : ∀ s, Set.PairwiseDisjoint (↑(univ : Finset (κ × Fin 3))) (S s))
    (k : σ → κ × Fin 3 → ι → ℝ) (hk : ∀ s r, ∑ i ∈ S s r, k s r i ^ 2 ≤ 1)
    {r : ℝ → ℝ} (hr : GoodRadius r) (Q : F →L[ℝ] R κ) (hQ : ∀ y, ‖Q y‖ ≤ ‖y‖)
    (hF : Module.finrank ℝ F ≤ 6)
    (sel : EuclideanSpace ℝ ι → σ) {p : ℝ} (hp0 : 0 < p) (hp1 : p ≤ 1) :
    (stdGaussian (EuclideanSpace ℝ ι)).real {z |
      √6 + √(2 * log (Fintype.card σ)) + √(2 * log (1 / p)) ≤
        ‖ContinuousLinearMap.adjoint Q (blockRadial r (readBlocks (S (sel z)) (k (sel z)) z))‖}
      ≤ p :=
  abc1_tail_sharp S hS k hk hr Q hQ (fun s => (integral_readScore_le hr (hS s) (k s) (hk s) Q hQ).trans
    (Real.sqrt_le_sqrt (by exact_mod_cast hF))) sel hp0 hp1

end ABC1Six

end TTMT
