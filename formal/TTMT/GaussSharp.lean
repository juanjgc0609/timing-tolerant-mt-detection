/-
Copyright (c) 2026 Juan José Gordillo Córdoba. All rights reserved.
Released under Apache 2.0 license.
-/
import TTMT.GaussStein
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-!
# Gaussian concentration with the sharp constant

Covariance inequality by rotation and Gaussian integration by parts:
for `F` bounded and 1-Lipschitz and `λ ≥ 0`, `Cov(e^{λF}, F) ≤ λ E e^{λF}`.
-/

open MeasureTheory ProbabilityTheory Real Set Filter Topology
open scoped RealInnerProductSpace

namespace TTMT

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

/-- **Stein's identity for any vector.** -/
theorem stein_vec {g : E → ℝ} {C : NNReal} (hg : LipschitzWith C g) (v : E) :
    ∫ w, ⟪v, w⟫ * g w ∂(stdGaussian E) = ∫ w, fderiv ℝ g w v ∂(stdGaussian E) := by
  by_cases hv : v = 0
  · subst hv; simp
  have hn : 0 < ‖v‖ := norm_pos_iff.mpr hv
  set u := ‖v‖⁻¹ • v with hu_def
  have hu : ‖u‖ = 1 := by simp [u, norm_smul, hn.ne']
  have e1 : ∀ w, ⟪v, w⟫ = ‖v‖ * ⟪u, w⟫ := fun w => by
    simp only [u, inner_smul_left, conj_trivial]; field_simp
  have e2 : ∀ w, fderiv ℝ g w v = ‖v‖ * fderiv ℝ g w u := fun w => by
    simp only [u, map_smul, smul_eq_mul]; field_simp
  simp_rw [e1, e2, mul_assoc, integral_const_mul, stein_unit hg hu]

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
lemma abs_exp_sub_exp_le {a b K : ℝ} (ha : a ≤ K) (hb : b ≤ K) :
    |exp a - exp b| ≤ exp K * |a - b| := by
  wlog hab : b ≤ a generalizing a b
  · rw [abs_sub_comm, abs_sub_comm a]; exact this hb ha (le_of_not_ge hab)
  have hea := exp_le_exp.mpr hab
  rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]
  have h1 := add_one_le_exp (b - a)
  have h2 : exp b = exp a * exp (b - a) := by rw [← exp_add]; ring_nf
  have hpa := exp_pos a
  have h3 : exp a - exp b ≤ exp a * (a - b) := by nlinarith
  exact h3.trans (mul_le_mul_of_nonneg_right (exp_le_exp.mpr ha) (by linarith))

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
lemma lipschitz_expF {F : E → ℝ} (hF : LipschitzWith 1 F) {M l : ℝ} (hM : ∀ x, |F x| ≤ M)
    (hl : 0 ≤ l) :
    LipschitzWith ⟨l * exp (l * M), by positivity⟩ (fun x => exp (l * F x)) := by
  refine LipschitzWith.of_dist_le_mul fun x y => ?_
  rw [Real.dist_eq]
  have hx : l * F x ≤ l * M := mul_le_mul_of_nonneg_left (le_of_abs_le (hM x)) hl
  have hy : l * F y ≤ l * M := mul_le_mul_of_nonneg_left (le_of_abs_le (hM y)) hl
  have h := abs_exp_sub_exp_le hx hy
  have hd := hF.dist_le_mul x y
  rw [Real.dist_eq, NNReal.coe_one, one_mul] at hd
  calc |exp (l * F x) - exp (l * F y)| ≤ exp (l * M) * |l * F x - l * F y| := h
    _ = exp (l * M) * (l * |F x - F y|) := by
        rw [← mul_sub, abs_mul, abs_of_nonneg hl]
    _ ≤ exp (l * M) * (l * dist x y) := by gcongr
    _ = (l * exp (l * M)) * dist x y := by ring

omit [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E]
  [BorelSpace E] in
lemma expF_le {F : E → ℝ} {M l : ℝ} (hM : ∀ x, |F x| ≤ M) (hl : 0 ≤ l) (x : E) :
    exp (l * F x) ≤ exp (l * M) :=
  exp_le_exp.mpr (mul_le_mul_of_nonneg_left (le_of_abs_le (hM x)) hl)

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
/-- Derivative of `w ↦ e^{λF(s z + c w)}` where `F` is differentiable. -/
lemma fderiv_expF_line {F : E → ℝ} (l s c : ℝ) (z w v : E)
    (hd : DifferentiableAt ℝ F (s • z + c • w)) :
    fderiv ℝ (fun w => exp (l * F (s • z + c • w))) w v =
      c * l * exp (l * F (s • z + c • w)) * fderiv ℝ F (s • z + c • w) v := by
  have hlin : HasFDerivAt (fun w : E => s • z + c • w) (c • ContinuousLinearMap.id ℝ E) w := by
    simpa using ((ContinuousLinearMap.id ℝ E).hasFDerivAt.const_smul c).const_add (s • z)
  have hG := ((hd.hasFDerivAt.const_mul l).exp).comp w hlin
  have hG' := hG.fderiv
  simp only [Function.comp_def] at hG'
  rw [hG']
  simp only [ContinuousLinearMap.comp_apply, FunLike.coe_smul, Pi.smul_apply,
    ContinuousLinearMap.id_apply, smul_eq_mul, map_smul]
  ring

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
lemma lipschitz_affine (s c : ℝ) (z : E) : LipschitzWith ‖c‖₊ (fun w : E => s • z + c • w) := by
  refine LipschitzWith.of_dist_le_mul fun w w' => ?_
  rw [dist_eq_norm, dist_eq_norm, add_sub_add_left_eq_sub, ← smul_sub, norm_smul, coe_nnnorm]

/-- For each `θ`, `F` is differentiable at `(R_θ q).1` for Gaussian-almost every pair `q`. -/
lemma ae_diff_rot {F : E → ℝ} {C : NNReal} (hF : LipschitzWith C F) (θ : ℝ) :
    ∀ᵐ q ∂((stdGaussian E).prod (stdGaussian E)),
      DifferentiableAt ℝ F (sin θ • q.1 + cos θ • q.2) := by
  set μ2 := (stdGaussian E).prod (stdGaussian E)
  have hm : MeasurableSet {z : E | ¬ DifferentiableAt ℝ F z} :=
    (measurableSet_of_differentiableAt ℝ F).compl
  have h0 : stdGaussian E {z | ¬ DifferentiableAt ℝ F z} = 0 :=
    ae_iff.mp (ae_differentiableAt_stdGaussian hF)
  rw [ae_iff]
  calc μ2 {q | ¬ DifferentiableAt ℝ F (sin θ • q.1 + cos θ • q.2)}
      = (μ2.map (rotPair θ)) (Prod.fst ⁻¹' {z | ¬ DifferentiableAt ℝ F z}) := by
        rw [Measure.map_apply (rotPair θ).continuous.measurable (hm.preimage measurable_fst)]
        rfl
    _ = μ2 ({z | ¬ DifferentiableAt ℝ F z} ×ˢ univ) := by
        rw [stdGaussian_prod_rot, ← Set.prod_univ]
    _ = 0 := by rw [Measure.prod_prod, h0, zero_mul]

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
lemma rot_inv (θ : ℝ) (p : E × E) :
    sin θ • (rotPair θ p).1 + cos θ • (rotPair θ p).2 = p.1 := by
  rw [rotPair_apply]
  have e : sin θ • (sin θ • p.1 + cos θ • p.2) + cos θ • (cos θ • p.1 - sin θ • p.2) =
      (sin θ ^ 2 + cos θ ^ 2) • p.1 := by module
  rw [e, sin_sq_add_cos_sq, one_smul]

/-- **Covariance bound along one rotation angle.** -/
lemma rot_term_le {F : E → ℝ} (hF : LipschitzWith 1 F) {M l : ℝ} (hM : ∀ x, |F x| ≤ M)
    (hl : 0 ≤ l) {θ : ℝ} (hc : 0 ≤ cos θ) :
    ∫ p, exp (l * F p.1) * gradPair F (rotPair θ p) ∂((stdGaussian E).prod (stdGaussian E)) ≤
      cos θ * l * ∫ x, exp (l * F x) ∂(stdGaussian E) := by
  set γ := stdGaussian E
  set μ2 := γ.prod γ
  set G : E → ℝ := fun x => exp (l * F x) with hG
  set s := sin θ
  set c := cos θ
  have hGc : Continuous G := by have := hF.continuous; simp only [hG]; fun_prop
  have hGle : ∀ x, G x ≤ exp (l * M) := expF_le hM hl
  have hGpos : ∀ x, 0 < G x := fun x => exp_pos _
  have hlinc : Continuous fun q : E × E => s • q.1 + c • q.2 := by fun_prop
  set f : E × E → ℝ := fun q => G (s • q.1 + c • q.2) * gradPair F q with hf
  have hfm : Measurable f := (hGc.comp hlinc).measurable.mul (measurable_gradPair F)
  have hfrot : ∀ p, f (rotPair θ p) = G p.1 * gradPair F (rotPair θ p) := by
    intro p; simp only [hf]; rw [rot_inv]
  have hn2 : Integrable (fun q : E × E => ‖q.2‖) μ2 := by
    simpa using (integrable_const (1 : ℝ)).mul_prod (IsGaussian.integrable_id.norm (μ := γ))
  have hfi : Integrable f μ2 := by
    refine Integrable.mono' (hn2.const_mul (exp (l * M))) hfm.aestronglyMeasurable
      (ae_of_all _ fun q => ?_)
    simp only [hf, norm_mul, Real.norm_eq_abs, abs_of_pos (hGpos _)]
    exact mul_le_mul (hGle _) (abs_fderiv_apply_le hF _ _) (abs_nonneg _) (exp_pos _).le
  have hbi : Integrable (fun q : E × E => c * l * G (s • q.1 + c • q.2)) μ2 := by
    refine Integrable.mono' (integrable_const (|c * l| * exp (l * M)))
      (by fun_prop) (ae_of_all _ fun q => ?_)
    rw [Real.norm_eq_abs, abs_mul, abs_of_pos (hGpos _)]
    exact mul_le_mul_of_nonneg_left (hGle _) (abs_nonneg _)
  -- Stein in the second variable, for each first variable
  have hstep : ∀ᵐ z ∂γ, ∫ w, f (z, w) ∂γ ≤ ∫ w, c * l * G (s • z + c • w) ∂γ := by
    filter_upwards [Measure.ae_ae_of_ae_prod (ae_diff_rot hF θ)] with z hz
    set v := (InnerProductSpace.toDual ℝ E).symm (fderiv ℝ F z)
    have hv : ‖v‖ ≤ 1 := by
      simp only [v, LinearIsometryEquiv.norm_map]
      simpa using norm_fderiv_le_of_lipschitz ℝ (x₀ := z) hF
    set K : NNReal := ⟨l * exp (l * M), by positivity⟩ * ‖c‖₊
    have hgl : LipschitzWith K (fun w => G (s • z + c • w)) :=
      (lipschitz_expF hF hM hl).comp (lipschitz_affine s c z)
    have e1 : ∫ w, f (z, w) ∂γ = ∫ w, ⟪v, w⟫ * G (s • z + c • w) ∂γ := by
      congr 1; funext w
      simp only [hf, gradPair, v, InnerProductSpace.toDual_symm_apply]
      ring
    rw [e1, stein_vec hgl v]
    refine integral_mono_ae ?_ ?_ ?_
    · refine Integrable.mono' (integrable_const ((K : ℝ) * ‖v‖))
        (measurable_fderiv_apply_const ℝ _ v).aestronglyMeasurable (ae_of_all _ fun w => ?_)
      have h := norm_fderiv_le_of_lipschitz ℝ (x₀ := w) hgl
      calc ‖fderiv ℝ (fun w => G (s • z + c • w)) w v‖
          ≤ ‖fderiv ℝ (fun w => G (s • z + c • w)) w‖ * ‖v‖ := (fderiv ℝ _ w).le_opNorm v
        _ ≤ (K : ℝ) * ‖v‖ := by gcongr
    · refine Integrable.mono' (integrable_const (|c * l| * exp (l * M)))
        (by fun_prop) (ae_of_all _ fun w => ?_)
      rw [Real.norm_eq_abs, abs_mul, abs_of_pos (hGpos _)]
      exact mul_le_mul_of_nonneg_left (hGle _) (abs_nonneg _)
    · filter_upwards [hz] with w hw
      simp only [hG]
      rw [fderiv_expF_line l s c z w v hw]
      have h1 : fderiv ℝ F (s • z + c • w) v ≤ 1 :=
        (le_abs_self _).trans ((abs_fderiv_apply_le hF _ _).trans hv)
      have h2 : 0 ≤ c * l * exp (l * F (s • z + c • w)) := by positivity
      calc c * l * exp (l * F (s • z + c • w)) * fderiv ℝ F (s • z + c • w) v
          ≤ c * l * exp (l * F (s • z + c • w)) * 1 := mul_le_mul_of_nonneg_left h1 h2
        _ = c * l * exp (l * F (s • z + c • w)) := mul_one _
  calc ∫ p, G p.1 * gradPair F (rotPair θ p) ∂μ2 = ∫ q, f q ∂μ2 := by
        simp_rw [← hfrot]
        rw [← integral_map (rotPair θ).continuous.aemeasurable hfm.aestronglyMeasurable,
          stdGaussian_prod_rot]
    _ = ∫ z, ∫ w, f (z, w) ∂γ ∂γ := integral_prod f hfi
    _ ≤ ∫ z, ∫ w, c * l * G (s • z + c • w) ∂γ ∂γ :=
        integral_mono_ae hfi.integral_prod_left hbi.integral_prod_left hstep
    _ = ∫ q, c * l * G (s • q.1 + c • q.2) ∂μ2 := (integral_prod _ hbi).symm
    _ = ∫ q, c * l * G q.1 ∂μ2 := by
        have hm : Measurable fun q : E × E => c * l * G q.1 :=
          measurable_const.mul (hGc.measurable.comp measurable_fst)
        conv_rhs => rw [show μ2 = μ2.map (rotPair θ) from (stdGaussian_prod_rot θ).symm]
        rw [integral_map (rotPair θ).continuous.aemeasurable hm.aestronglyMeasurable]
        rfl
    _ = c * l * ∫ x, G x ∂γ := by
        rw [integral_fun_fst (fun x => c * l * G x), integral_const_mul]
        simp

/-- **Covariance inequality.** For `F` bounded and 1-Lipschitz and `λ ≥ 0`,
`E[e^{λF} F] − E[e^{λF}] E[F] ≤ λ E[e^{λF}]` under the standard Gaussian measure. -/
theorem cov_exp_le {F : E → ℝ} (hF : LipschitzWith 1 F) {M l : ℝ} (hM : ∀ x, |F x| ≤ M)
    (hl : 0 ≤ l) :
    ∫ x, exp (l * F x) * F x ∂(stdGaussian E) -
        (∫ x, exp (l * F x) ∂(stdGaussian E)) * ∫ x, F x ∂(stdGaussian E) ≤
      l * ∫ x, exp (l * F x) ∂(stdGaussian E) := by
  set γ := stdGaussian E
  set μ2 := γ.prod γ
  set G : E → ℝ := fun x => exp (l * F x) with hG
  have hFc := hF.continuous
  have hGc : Continuous G := by simp only [hG]; fun_prop
  have hGle : ∀ x, G x ≤ exp (l * M) := expF_le hM hl
  have hGpos : ∀ x, 0 < G x := fun x => exp_pos _
  have hFb : ∀ x, ‖F x‖ ≤ M := fun x => by rw [Real.norm_eq_abs]; exact hM x
  have hGb : ∀ x, ‖G x‖ ≤ exp (l * M) := fun x => by
    rw [Real.norm_eq_abs, abs_of_pos (hGpos x)]; exact hGle x
  have hGi : Integrable G γ := Integrable.of_bound hGc.aestronglyMeasurable _ (ae_of_all _ hGb)
  have hFi : Integrable F γ := Integrable.of_bound hFc.aestronglyMeasurable _ (ae_of_all _ hFb)
  -- S1: the covariance as an integral over pairs
  have hS1 : ∫ x, G x * F x ∂γ - (∫ x, G x ∂γ) * ∫ x, F x ∂γ =
      ∫ p, G p.1 * (F p.1 - F p.2) ∂μ2 := by
    have i1 : Integrable (fun p : E × E => G p.1 * F p.1) μ2 :=
      Integrable.of_bound (by fun_prop) (exp (l * M) * M) (ae_of_all _ fun p => by
        rw [norm_mul]; exact mul_le_mul (hGb _) (hFb _) (norm_nonneg _) (exp_pos _).le)
    have i2 : Integrable (fun p : E × E => G p.1 * F p.2) μ2 :=
      Integrable.of_bound (by fun_prop) (exp (l * M) * M) (ae_of_all _ fun p => by
        rw [norm_mul]; exact mul_le_mul (hGb _) (hFb _) (norm_nonneg _) (exp_pos _).le)
    simp_rw [mul_sub]
    rw [integral_sub i1 i2, integral_prod_mul (fun x => G x) (fun y => F y)]
    congr 1
    rw [integral_fun_fst (fun x => G x * F x)]
    simp
  -- S2: the path identity
  set K : (E × E) × ℝ → ℝ := fun q => G q.1.1 * gradPair F (rotPair q.2 q.1) with hK
  have hS2 : ∀ᵐ p ∂μ2, G p.1 * (F p.1 - F p.2) = ∫ θ in Ioc 0 (π / 2), K (p, θ) := by
    filter_upwards [ae_ae_differentiable hF] with p hp
    rw [path_identity hF p hp, intervalIntegral.integral_of_le (by positivity),
      ← integral_const_mul]
  -- S3: Fubini
  have h12 : Integrable (fun p : E × E => ‖p.1‖ + ‖p.2‖) μ2 := by
    have a := (IsGaussian.integrable_id.norm (μ := γ)).mul_prod (integrable_const (μ := γ) (1 : ℝ))
    have b := (integrable_const (μ := γ) (1 : ℝ)).mul_prod (IsGaussian.integrable_id.norm (μ := γ))
    have c := a.add b
    simp only [id, mul_one, one_mul] at c
    exact c
  have hKm : Measurable K :=
    (hGc.comp (continuous_fst.comp continuous_fst)).measurable.mul
      ((measurable_gradPair F).comp continuous_rotPair_apply.measurable)
  have hKi : Integrable K (μ2.prod ((volume : Measure ℝ).restrict (Ioc 0 (π / 2)))) := by
    refine Integrable.mono' ((h12.mul_prod (integrable_const (μ := (volume : Measure ℝ).restrict (Ioc 0 (π / 2))) (1 : ℝ))).const_mul (exp (l * M)))
      hKm.aestronglyMeasurable (ae_of_all _ fun q => ?_)
    simp only [hK, norm_mul, mul_one]
    exact mul_le_mul (hGb _) (by rw [Real.norm_eq_abs]; exact abs_gradPair_rot_le hF _ _)
      (norm_nonneg _) (exp_pos _).le
  have hS3 : ∫ p, (∫ θ in Ioc 0 (π / 2), K (p, θ)) ∂μ2 =
      ∫ θ in Ioc 0 (π / 2), (∫ p, K (p, θ) ∂μ2) :=
    integral_integral_swap (f := fun p θ => K (p, θ)) hKi
  -- S4: the bound for each angle
  have hS4 : ∫ θ in Ioc 0 (π / 2), (∫ p, K (p, θ) ∂μ2) ≤
      ∫ θ in Ioc 0 (π / 2), cos θ * l * ∫ x, G x ∂γ := by
    refine setIntegral_mono_on hKi.integral_prod_right
      ((continuous_cos.mul continuous_const).mul continuous_const).integrableOn_Ioc
      measurableSet_Ioc fun θ hθ => ?_
    have hc : 0 ≤ cos θ := cos_nonneg_of_mem_Icc ⟨by linarith [hθ.1, pi_pos], hθ.2⟩
    exact rot_term_le hF hM hl hc
  have hS5 : ∫ θ in Ioc 0 (π / 2), cos θ * l * ∫ x, G x ∂γ = l * ∫ x, G x ∂γ := by
    rw [integral_mul_const, integral_mul_const, ← intervalIntegral.integral_of_le (by positivity),
      integral_cos, sin_pi_div_two, sin_zero]
    ring
  calc ∫ x, G x * F x ∂γ - (∫ x, G x ∂γ) * ∫ x, F x ∂γ
      = ∫ p, G p.1 * (F p.1 - F p.2) ∂μ2 := hS1
    _ = ∫ p, (∫ θ in Ioc 0 (π / 2), K (p, θ)) ∂μ2 := integral_congr_ae hS2
    _ = ∫ θ in Ioc 0 (π / 2), (∫ p, K (p, θ) ∂μ2) := hS3
    _ ≤ ∫ θ in Ioc 0 (π / 2), cos θ * l * ∫ x, G x ∂γ := hS4
    _ = l * ∫ x, G x ∂γ := hS5

end TTMT
