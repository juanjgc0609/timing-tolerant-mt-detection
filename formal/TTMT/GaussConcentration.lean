/-
Gaussian concentration for Lipschitz functions (Tsirelson–Ibragimov–Sudakov type), by the
Maurey–Pisier rotation argument, on any finite-dimensional real inner product space `E` with
its standard Gaussian measure:

  if `F : E → ℝ` is 1-Lipschitz, `P(F ≥ E F + t) ≤ exp(−2t²/π²)` for `t ≥ 0`.

The constant `2/π²` is the Maurey–Pisier one; the sharp constant `1/2` needs the
Ornstein–Uhlenbeck semigroup or the Gaussian log-Sobolev inequality, not in Mathlib.
-/
import Mathlib.Probability.Distributions.Gaussian.Multivariate
import Mathlib.Analysis.Calculus.Rademacher
import Mathlib.Analysis.Calculus.FDeriv.Measurable
import Mathlib.MeasureTheory.Function.AbsolutelyContinuous
import Mathlib.MeasureTheory.Integral.IntervalIntegral.AbsolutelyContinuousFun
import Mathlib.Analysis.Convex.Integral
import Mathlib.Analysis.InnerProductSpace.Dual

open MeasureTheory ProbabilityTheory Real Set Filter

namespace TTMT

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

/-- The rotation `(x, y) ↦ (sin θ x + cos θ y, cos θ x − sin θ y)` of a pair. -/
noncomputable def rotPair (θ : ℝ) : (E × E) →L[ℝ] (E × E) :=
  (sin θ • ContinuousLinearMap.fst ℝ E E + cos θ • ContinuousLinearMap.snd ℝ E E).prod
    (cos θ • ContinuousLinearMap.fst ℝ E E - sin θ • ContinuousLinearMap.snd ℝ E E)

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
lemma rotPair_apply (θ : ℝ) (p : E × E) :
    rotPair θ p = (sin θ • p.1 + cos θ • p.2, cos θ • p.1 - sin θ • p.2) := rfl

omit [MeasurableSpace E] [BorelSpace E] in
/-- In the dual of an inner product space, a rotation of a pair of functionals preserves the
sum of squared norms. -/
lemma dual_norm_rot (L₁ L₂ : StrongDual ℝ E) {s c : ℝ} (h : s ^ 2 + c ^ 2 = 1) :
    ‖s • L₁ + c • L₂‖ ^ 2 + ‖c • L₁ - s • L₂‖ ^ 2 = ‖L₁‖ ^ 2 + ‖L₂‖ ^ 2 := by
  obtain ⟨a, rfl⟩ := (InnerProductSpace.toDual ℝ E).surjective L₁
  obtain ⟨b, rfl⟩ := (InnerProductSpace.toDual ℝ E).surjective L₂
  have e1 : s • InnerProductSpace.toDual ℝ E a + c • InnerProductSpace.toDual ℝ E b =
      InnerProductSpace.toDual ℝ E (s • a + c • b) := by simp
  have e2 : c • InnerProductSpace.toDual ℝ E a - s • InnerProductSpace.toDual ℝ E b =
      InnerProductSpace.toDual ℝ E (c • a - s • b) := by simp
  rw [e1, e2]
  simp only [LinearIsometryEquiv.norm_map]
  rw [norm_add_sq_real, norm_sub_sq_real, norm_smul, norm_smul, norm_smul, norm_smul,
    inner_smul_left, inner_smul_right, inner_smul_left, inner_smul_right]
  simp only [Real.norm_eq_abs, mul_pow, sq_abs, conj_trivial]
  linear_combination (‖a‖ ^ 2 + ‖b‖ ^ 2) * h

/-- **Rotation invariance of a pair of independent standard Gaussians.** -/
theorem stdGaussian_prod_rot (θ : ℝ) :
    ((stdGaussian E).prod (stdGaussian E)).map (rotPair θ) =
      (stdGaussian E).prod (stdGaussian E) := by
  apply Measure.ext_of_charFunDual
  ext L
  rw [charFunDual_map, charFunDual_prod, charFunDual_prod]
  simp only [charFunDual_stdGaussian]
  set L₁ := L.comp (ContinuousLinearMap.inl ℝ E E)
  set L₂ := L.comp (ContinuousLinearMap.inr ℝ E E)
  have h1 : (L.comp (rotPair θ)).comp (ContinuousLinearMap.inl ℝ E E) =
      sin θ • L₁ + cos θ • L₂ := by
    ext x
    simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply, rotPair_apply,
      smul_zero, add_zero, sub_zero, ContinuousLinearMap.add_apply,
      ContinuousLinearMap.smul_apply, smul_eq_mul, L₁, L₂, ContinuousLinearMap.inr_apply]
    have e : ((sin θ • x, cos θ • x) : E × E) = sin θ • (x, 0) + cos θ • (0, x) := by
      ext <;> simp
    rw [e, map_add, map_smul, map_smul, smul_eq_mul, smul_eq_mul]
  have h2 : (L.comp (rotPair θ)).comp (ContinuousLinearMap.inr ℝ E E) =
      cos θ • L₁ - sin θ • L₂ := by
    ext x
    simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inr_apply, rotPair_apply,
      smul_zero, zero_add, zero_sub, ContinuousLinearMap.sub_apply,
      ContinuousLinearMap.smul_apply, smul_eq_mul, L₁, L₂, ContinuousLinearMap.inl_apply]
    have e : ((cos θ • x, -(sin θ • x)) : E × E) = cos θ • (x, 0) - sin θ • (0, x) := by
      ext <;> simp
    rw [e, map_sub, map_smul, map_smul, smul_eq_mul, smul_eq_mul]
  rw [h1, h2, ← Complex.exp_add, ← Complex.exp_add]
  have := dual_norm_rot L₁ L₂ (sin_sq_add_cos_sq θ)
  congr 1
  have h' : ((‖sin θ • L₁ + cos θ • L₂‖ : ℂ) ^ 2 + (‖cos θ • L₁ - sin θ • L₂‖ : ℂ) ^ 2) =
      (‖L₁‖ : ℂ) ^ 2 + (‖L₂‖ : ℂ) ^ 2 := by exact_mod_cast this
  linear_combination (-1 / 2 : ℂ) * h'

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
/-- A 1-Lipschitz function has derivative of norm `≤ 1` everywhere (`fderiv` is `0` where it
is not differentiable). -/
lemma abs_fderiv_apply_le {F : E → ℝ} (hF : LipschitzWith 1 F) (z w : E) :
    |fderiv ℝ F z w| ≤ ‖w‖ := by
  have h := norm_fderiv_le_of_lipschitz ℝ (x₀ := z) hF
  calc |fderiv ℝ F z w| = ‖fderiv ℝ F z w‖ := (Real.norm_eq_abs _).symm
    _ ≤ ‖fderiv ℝ F z‖ * ‖w‖ := (fderiv ℝ F z).le_opNorm w
    _ ≤ 1 * ‖w‖ := by gcongr; simpa using h
    _ = ‖w‖ := one_mul _

/-- **Gaussian moment generating function of a linear functional.** -/
lemma lintegral_exp_dual_stdGaussian (L : StrongDual ℝ E) (c : ℝ) :
    ∫⁻ y, ENNReal.ofReal (exp (c * L y)) ∂(stdGaussian E) =
      ENNReal.ofReal (exp (‖L‖ ^ 2 * c ^ 2 / 2)) := by
  have hlaw : HasLaw L (gaussianReal 0 (‖L‖ ^ 2).toNNReal) (stdGaussian E) := by
    refine ⟨L.continuous.aemeasurable, ?_⟩
    rw [IsGaussian.map_eq_gaussianReal L, integral_strongDual_stdGaussian,
      variance_dual_stdGaussian]
  have hint : Integrable (fun y => exp (c * L y)) (stdGaussian E) := by
    have h := integrable_exp_mul_gaussianReal (μ := 0) (v := (‖L‖ ^ 2).toNNReal) c
    rw [← hlaw.map_eq] at h
    exact (integrable_map_measure (by fun_prop) L.continuous.aemeasurable).mp h
  rw [← ofReal_integral_eq_lintegral_ofReal hint (ae_of_all _ fun _ => (exp_pos _).le)]
  congr 1
  have := mgf_gaussianReal hlaw c
  rw [mgf] at this
  rw [this, Real.coe_toNNReal _ (by positivity)]
  ring_nf

/-! ### Null sets of Lebesgue measure are Gaussian-null -/

/-- `N(0,1)^{⊗n} ≪ Lebesgue` on `ℝⁿ`. -/
lemma pi_gaussian_ac : ∀ n : ℕ, Measure.pi (fun _ : Fin n => gaussianReal 0 1) ≪
    Measure.pi (fun _ : Fin n => (volume : Measure ℝ))
  | 0 => by rw [Measure.pi_of_empty, Measure.pi_of_empty]
  | n + 1 => by
    have e1 := measurePreserving_piFinSuccAbove (fun _ : Fin (n + 1) => gaussianReal 0 1) 0
    have e2 := measurePreserving_piFinSuccAbove
      (fun _ : Fin (n + 1) => (volume : Measure ℝ)) 0
    rw [← (e1.symm _).map_eq, ← (e2.symm _).map_eq]
    exact ((gaussianReal_absolutelyContinuous 0 one_ne_zero).prod
      (pi_gaussian_ac n)).map (MeasurableEquiv.measurable _)

/-- The coordinate map `x ↦ ∑ xᵢ bᵢ` of the standard orthonormal basis, as a continuous linear
equivalence. -/
noncomputable def coordEquiv (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [FiniteDimensional ℝ E] : (Fin (Module.finrank ℝ E) → ℝ) ≃L[ℝ] E :=
  (EuclideanSpace.equiv (Fin (Module.finrank ℝ E)) ℝ).symm.trans
    (stdOrthonormalBasis ℝ E).repr.symm.toContinuousLinearEquiv

omit [MeasurableSpace E] [BorelSpace E] in
lemma coordEquiv_apply (x : Fin (Module.finrank ℝ E) → ℝ) :
    coordEquiv E x = ∑ i, x i • stdOrthonormalBasis ℝ E i := by
  simp [coordEquiv, OrthonormalBasis.sum_repr_symm]

/-- Lebesgue measure on `E`, transported by `coordEquiv` (an additive Haar measure). -/
noncomputable def lebE (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] : Measure E :=
  (volume : Measure (Fin (Module.finrank ℝ E) → ℝ)).map (coordEquiv E)

instance : (lebE E).IsAddHaarMeasure := (coordEquiv E).isAddHaarMeasure_map _

lemma stdGaussian_ac_lebE : stdGaussian E ≪ lebE E := by
  have h : stdGaussian E =
      (Measure.pi fun _ : Fin (Module.finrank ℝ E) => gaussianReal 0 1).map (coordEquiv E) := by
    rw [stdGaussian]; congr 1; funext x; exact (coordEquiv_apply x).symm
  rw [h, lebE, MeasureTheory.volume_pi]
  exact (pi_gaussian_ac _).map (coordEquiv E).continuous.measurable

/-- **Rademacher for the Gaussian.** A Lipschitz function is differentiable at Gaussian-almost
every point. -/
lemma ae_differentiableAt_stdGaussian {F : E → ℝ} {C : NNReal} (hF : LipschitzWith C F) :
    ∀ᵐ z ∂(stdGaussian E), DifferentiableAt ℝ F z :=
  stdGaussian_ac_lebE.ae_le (hF.ae_differentiableAt (μ := lebE E))

/-! ### The rotation path `θ ↦ F(sin θ x + cos θ y)` -/

/-- `G(x, y) = DF(x) y`, with `DF = fderiv` (zero where `F` is not differentiable). -/
noncomputable def gradPair (F : E → ℝ) (q : E × E) : ℝ := fderiv ℝ F q.1 q.2

lemma measurable_gradPair (F : E → ℝ) : Measurable (gradPair F) :=
  ContinuousLinearMap.measurable_apply₂.comp
    (((measurable_fderiv ℝ F).comp measurable_fst).prodMk measurable_snd)

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
lemma lipschitz_rot_fst (p : E × E) :
    LipschitzWith (‖p.1‖₊ + ‖p.2‖₊) (fun θ : ℝ => (rotPair θ p).1) := by
  refine LipschitzWith.of_dist_le_mul fun θ θ' => ?_
  simp only [rotPair_apply, dist_eq_norm]
  have e : sin θ • p.1 + cos θ • p.2 - (sin θ' • p.1 + cos θ' • p.2) =
      (sin θ - sin θ') • p.1 + (cos θ - cos θ') • p.2 := by
    simp only [sub_smul]; abel
  rw [e]
  calc ‖(sin θ - sin θ') • p.1 + (cos θ - cos θ') • p.2‖
      ≤ ‖(sin θ - sin θ') • p.1‖ + ‖(cos θ - cos θ') • p.2‖ := norm_add_le _ _
    _ = |sin θ - sin θ'| * ‖p.1‖ + |cos θ - cos θ'| * ‖p.2‖ := by
        rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs]
    _ ≤ |θ - θ'| * ‖p.1‖ + |θ - θ'| * ‖p.2‖ := by
        exact add_le_add (mul_le_mul_of_nonneg_right (abs_sin_sub_sin_le _ _) (norm_nonneg _))
          (mul_le_mul_of_nonneg_right (abs_cos_sub_cos_le _ _) (norm_nonneg _))
    _ = ((‖p.1‖₊ + ‖p.2‖₊ : NNReal) : ℝ) * dist θ θ' := by
        rw [Real.dist_eq]; push_cast; ring

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
lemma hasDerivAt_rot_fst (p : E × E) (θ : ℝ) :
    HasDerivAt (fun θ : ℝ => (rotPair θ p).1) (rotPair θ p).2 θ := by
  simp only [rotPair_apply]
  have := ((hasDerivAt_sin θ).smul_const p.1).add ((hasDerivAt_cos θ).smul_const p.2)
  convert this using 1
  rw [neg_smul, sub_eq_add_neg]

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
/-- **Fundamental theorem of calculus along the rotation path.** -/
lemma path_identity {F : E → ℝ} (hF : LipschitzWith 1 F) (p : E × E)
    (hd : ∀ᵐ θ : ℝ, DifferentiableAt ℝ F (rotPair θ p).1) :
    F p.1 - F p.2 = ∫ θ in (0 : ℝ)..(π / 2), gradPair F (rotPair θ p) := by
  set g : ℝ → ℝ := fun θ => F (rotPair θ p).1
  have hac : AbsolutelyContinuousOnInterval g 0 (π / 2) :=
    hF.comp_absolutelyContinuousOnInterval
      (lipschitz_rot_fst p).lipschitzOnWith.absolutelyContinuousOnInterval
  have h1 := hac.integral_deriv_eq_sub
  have e0 : g 0 = F p.2 := by simp [g, rotPair_apply]
  have e1 : g (π / 2) = F p.1 := by simp [g, rotPair_apply]
  rw [e0, e1] at h1
  rw [← h1]
  refine intervalIntegral.integral_congr_ae ?_
  filter_upwards [hd] with θ hθ _
  exact (hθ.hasFDerivAt.comp_hasDerivAt θ (hasDerivAt_rot_fst p θ)).deriv

/-- For Gaussian-almost every pair, `F` is differentiable at almost every point of the path. -/
lemma ae_ae_differentiable {F : E → ℝ} {C : NNReal} (hF : LipschitzWith C F) :
    ∀ᵐ p ∂((stdGaussian E).prod (stdGaussian E)), ∀ᵐ θ : ℝ,
      DifferentiableAt ℝ F (rotPair θ p).1 := by
  set μ2 := (stdGaussian E).prod (stdGaussian E)
  have hN : MeasurableSet {z : E | DifferentiableAt ℝ F z} :=
    measurableSet_of_differentiableAt ℝ F
  have hc : Continuous fun q : (E × E) × ℝ => (rotPair q.2 q.1).1 := by
    simp only [rotPair_apply]; fun_prop
  have hS : MeasurableSet {q : (E × E) × ℝ | ¬ DifferentiableAt ℝ F (rotPair q.2 q.1).1} :=
    (hN.preimage hc.measurable).compl
  have h0 : stdGaussian E {z | ¬ DifferentiableAt ℝ F z} = 0 :=
    ae_iff.mp (ae_differentiableAt_stdGaussian hF)
  have hslice : ∀ θ : ℝ, μ2 {p | ¬ DifferentiableAt ℝ F (rotPair θ p).1} = 0 := by
    intro θ
    have hm : MeasurableSet {z : E | ¬ DifferentiableAt ℝ F z} := hN.compl
    calc μ2 {p | ¬ DifferentiableAt ℝ F (rotPair θ p).1}
        = (μ2.map (rotPair θ)) (Prod.fst ⁻¹' {z | ¬ DifferentiableAt ℝ F z}) := by
          rw [Measure.map_apply (rotPair θ).continuous.measurable (hm.preimage measurable_fst)]
          rfl
      _ = μ2 ({z | ¬ DifferentiableAt ℝ F z} ×ˢ univ) := by
          rw [stdGaussian_prod_rot, ← Set.prod_univ]
      _ = 0 := by rw [Measure.prod_prod, h0, zero_mul]
  have h : ∀ᵐ q ∂(μ2.prod (volume : Measure ℝ)), DifferentiableAt ℝ F (rotPair q.2 q.1).1 := by
    rw [ae_iff, Measure.prod_apply_symm hS]
    simp only [Set.preimage_setOf_eq]
    simp [hslice]
  exact Measure.ae_ae_of_ae_prod h

/-! ### Jensen along the path, Fubini, and the rotation -/

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
lemma continuous_rotPair_apply : Continuous fun q : (E × E) × ℝ => rotPair q.2 q.1 := by
  simp only [rotPair_apply]; fun_prop

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
lemma abs_gradPair_rot_le {F : E → ℝ} (hF : LipschitzWith 1 F) (p : E × E) (θ : ℝ) :
    |gradPair F (rotPair θ p)| ≤ ‖p.1‖ + ‖p.2‖ := by
  refine (abs_fderiv_apply_le hF _ _).trans ?_
  simp only [rotPair_apply]
  calc ‖cos θ • p.1 - sin θ • p.2‖ ≤ ‖cos θ • p.1‖ + ‖sin θ • p.2‖ := norm_sub_le _ _
    _ = |cos θ| * ‖p.1‖ + |sin θ| * ‖p.2‖ := by
        rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs]
    _ ≤ 1 * ‖p.1‖ + 1 * ‖p.2‖ :=
        add_le_add (mul_le_mul_of_nonneg_right (abs_cos_le_one _) (norm_nonneg _))
          (mul_le_mul_of_nonneg_right (abs_sin_le_one _) (norm_nonneg _))
    _ = ‖p.1‖ + ‖p.2‖ := by ring

lemma measurable_gradPair_rot (F : E → ℝ) (p : E × E) :
    Measurable fun θ : ℝ => gradPair F (rotPair θ p) :=
  (measurable_gradPair F).comp
    (continuous_rotPair_apply.comp (Continuous.prodMk_right p)).measurable

instance : IsFiniteMeasure ((volume : Measure ℝ).restrict (Ioc 0 (π / 2))) :=
  isFiniteMeasure_restrict.mpr measure_Ioc_lt_top.ne

lemma integrableOn_exp_path {F : E → ℝ} (hF : LipschitzWith 1 F) (p : E × E) (c : ℝ) :
    IntegrableOn (fun θ => exp (c * gradPair F (rotPair θ p))) (Ioc 0 (π / 2)) := by
  refine Integrable.of_bound ((continuous_exp.measurable.comp
    (measurable_const.mul (measurable_gradPair_rot F p))).aestronglyMeasurable)
    (exp (|c| * (‖p.1‖ + ‖p.2‖))) (ae_of_all _ fun θ => ?_)
  rw [Real.norm_eq_abs, abs_of_pos (exp_pos _), exp_le_exp]
  calc c * gradPair F (rotPair θ p) ≤ |c * gradPair F (rotPair θ p)| := le_abs_self _
    _ = |c| * |gradPair F (rotPair θ p)| := abs_mul _ _
    _ ≤ |c| * (‖p.1‖ + ‖p.2‖) := by gcongr; exact abs_gradPair_rot_le hF p θ

lemma integrableOn_path {F : E → ℝ} (hF : LipschitzWith 1 F) (p : E × E) (c : ℝ) :
    IntegrableOn (fun θ => c * gradPair F (rotPair θ p)) (Ioc 0 (π / 2)) := by
  refine Integrable.of_bound ((measurable_const.mul
    (measurable_gradPair_rot F p)).aestronglyMeasurable)
    (|c| * (‖p.1‖ + ‖p.2‖)) (ae_of_all _ fun θ => ?_)
  rw [Real.norm_eq_abs, abs_mul]
  gcongr; exact abs_gradPair_rot_le hF p θ

/-- **Jensen along the path.** `exp(λ(F x − F y)) ≤ (2/π) ∫₀^{π/2} exp((λπ/2) G(R_θ(x,y))) dθ`. -/
lemma jensen_path {F : E → ℝ} (hF : LipschitzWith 1 F) (p : E × E)
    (hd : ∀ᵐ θ : ℝ, DifferentiableAt ℝ F (rotPair θ p).1) (l : ℝ) :
    exp (l * (F p.1 - F p.2)) ≤
      2 / π * ∫ θ in Ioc 0 (π / 2), exp (l * (π / 2) * gradPair F (rotPair θ p)) := by
  have hvol : (volume : Measure ℝ).real (Ioc 0 (π / 2)) = π / 2 := by
    rw [Real.volume_real_Ioc_of_le (by positivity)]; ring
  have h0 : (volume : Measure ℝ) (Ioc 0 (π / 2)) ≠ 0 := by
    rw [Real.volume_Ioc]; simp [pi_pos]
  have hav := convexOn_exp.map_set_average_le continuousOn_exp isClosed_univ h0
    measure_Ioc_lt_top.ne (ae_of_all _ fun _ => mem_univ _)
    (integrableOn_path hF p (l * (π / 2))) (integrableOn_exp_path hF p (l * (π / 2)))
  rw [setAverage_eq, setAverage_eq, hvol, smul_eq_mul, smul_eq_mul] at hav
  have hpath := path_identity hF p hd
  rw [intervalIntegral.integral_of_le (by positivity)] at hpath
  have e : (π / 2)⁻¹ * ∫ θ in Ioc 0 (π / 2), l * (π / 2) * gradPair F (rotPair θ p) =
      l * (F p.1 - F p.2) := by
    rw [integral_const_mul, hpath]; field_simp
  rw [e] at hav
  simpa [Function.comp_def, inv_div] using hav

/-- The inner Gaussian bound: `E exp(c DF(X) Y) ≤ exp(c²/2)` for independent standard
Gaussians `X, Y`. -/
lemma lintegral_exp_gradPair_le {F : E → ℝ} (hF : LipschitzWith 1 F) (c : ℝ) :
    ∫⁻ q, ENNReal.ofReal (exp (c * gradPair F q)) ∂((stdGaussian E).prod (stdGaussian E)) ≤
      ENNReal.ofReal (exp (c ^ 2 / 2)) := by
  have hm : Measurable fun q => ENNReal.ofReal (exp (c * gradPair F q)) :=
    ENNReal.measurable_ofReal.comp (continuous_exp.measurable.comp
      (measurable_const.mul (measurable_gradPair F)))
  rw [lintegral_prod _ hm.aemeasurable]
  calc ∫⁻ x, ∫⁻ y, ENNReal.ofReal (exp (c * gradPair F (x, y))) ∂stdGaussian E ∂stdGaussian E
      = ∫⁻ x, ENNReal.ofReal (exp (‖fderiv ℝ F x‖ ^ 2 * c ^ 2 / 2)) ∂stdGaussian E := by
        congr 1; funext x; exact lintegral_exp_dual_stdGaussian (fderiv ℝ F x) c
    _ ≤ ∫⁻ _x, ENNReal.ofReal (exp (c ^ 2 / 2)) ∂stdGaussian E := by
        refine lintegral_mono fun x => ENNReal.ofReal_le_ofReal ?_
        rw [exp_le_exp]
        have h1 : ‖fderiv ℝ F x‖ ≤ 1 := by
          simpa using norm_fderiv_le_of_lipschitz ℝ (x₀ := x) hF
        have h2 : ‖fderiv ℝ F x‖ ^ 2 ≤ 1 := by
          nlinarith [norm_nonneg (fderiv ℝ F x)]
        have h3 : 0 ≤ c ^ 2 := sq_nonneg c
        nlinarith
    _ = ENNReal.ofReal (exp (c ^ 2 / 2)) := by simp

/-- **Maurey–Pisier.** `E exp(λ(F(X) − F(Y))) ≤ exp(λ²π²/8)` for independent standard
Gaussians `X, Y` and 1-Lipschitz `F`. -/
theorem lintegral_exp_diff_le {F : E → ℝ} (hF : LipschitzWith 1 F) (l : ℝ) :
    ∫⁻ p, ENNReal.ofReal (exp (l * (F p.1 - F p.2))) ∂((stdGaussian E).prod (stdGaussian E)) ≤
      ENNReal.ofReal (exp (l ^ 2 * π ^ 2 / 8)) := by
  set μ2 := (stdGaussian E).prod (stdGaussian E)
  set c := l * (π / 2)
  set h : E × E → ENNReal := fun q => ENNReal.ofReal (exp (c * gradPair F q))
  have hh : Measurable h := ENNReal.measurable_ofReal.comp (continuous_exp.measurable.comp
      (measurable_const.mul (measurable_gradPair F)))
  have step1 : ∀ᵐ p ∂μ2, ENNReal.ofReal (exp (l * (F p.1 - F p.2))) ≤
      ENNReal.ofReal (2 / π) * ∫⁻ θ in Ioc 0 (π / 2), h (rotPair θ p) := by
    filter_upwards [ae_ae_differentiable hF] with p hp
    rw [← ofReal_integral_eq_lintegral_ofReal (integrableOn_exp_path hF p c)
      (ae_of_all _ fun _ => (exp_pos _).le), ← ENNReal.ofReal_mul (by positivity)]
    exact ENNReal.ofReal_le_ofReal (jensen_path hF p hp l)
  have hrot : ∀ θ : ℝ, ∫⁻ p, h (rotPair θ p) ∂μ2 = ∫⁻ q, h q ∂μ2 := by
    intro θ
    rw [← lintegral_map hh (rotPair θ).continuous.measurable, stdGaussian_prod_rot]
  have hmeas2 : AEMeasurable (Function.uncurry fun (p : E × E) (θ : ℝ) => h (rotPair θ p))
      (μ2.prod ((volume : Measure ℝ).restrict (Ioc 0 (π / 2)))) :=
    (hh.comp continuous_rotPair_apply.measurable).aemeasurable
  calc ∫⁻ p, ENNReal.ofReal (exp (l * (F p.1 - F p.2))) ∂μ2
      ≤ ∫⁻ p, ENNReal.ofReal (2 / π) * (∫⁻ θ in Ioc 0 (π / 2), h (rotPair θ p)) ∂μ2 :=
        lintegral_mono_ae step1
    _ = ENNReal.ofReal (2 / π) * ∫⁻ θ in Ioc 0 (π / 2), (∫⁻ p, h (rotPair θ p) ∂μ2) := by
        rw [lintegral_const_mul' _ _ ENNReal.ofReal_ne_top, lintegral_lintegral_swap hmeas2]
    _ = ENNReal.ofReal (2 / π) * ∫⁻ _θ in Ioc 0 (π / 2), (∫⁻ q, h q ∂μ2) := by
        simp_rw [hrot]
    _ ≤ ENNReal.ofReal (2 / π) * ∫⁻ _θ in Ioc 0 (π / 2), ENNReal.ofReal (exp (c ^ 2 / 2)) := by
        gcongr; exact lintegral_exp_gradPair_le hF c
    _ = ENNReal.ofReal (exp (l ^ 2 * π ^ 2 / 8)) := by
        rw [setLIntegral_const, Real.volume_Ioc, ← ENNReal.ofReal_mul (by positivity),
          ← ENNReal.ofReal_mul (by positivity)]
        congr 1
        rw [show c ^ 2 / 2 = l ^ 2 * π ^ 2 / 8 by simp only [c]; ring]
        field_simp; ring

/-! ### From the pair to the mean, and the tail -/

lemma integrable_of_lipschitz {F : E → ℝ} (hF : LipschitzWith 1 F) :
    Integrable F (stdGaussian E) := by
  refine Integrable.mono' ((integrable_const (|F 0|)).add IsGaussian.integrable_id.norm)
    hF.continuous.aestronglyMeasurable (ae_of_all _ fun x => ?_)
  have h := hF.dist_le_mul x 0
  simp only [NNReal.coe_one, one_mul, Real.dist_eq, dist_zero_right] at h
  rw [Real.norm_eq_abs]
  simp only [Pi.add_apply, id]
  calc |F x| = |F x - F 0 + F 0| := by ring_nf
    _ ≤ |F x - F 0| + |F 0| := abs_add_le _ _
    _ ≤ ‖x‖ + |F 0| := by gcongr
    _ = |F 0| + ‖x‖ := add_comm _ _

/-- Jensen for `exp` in `ℝ≥0∞` form (the right side may be infinite). -/
lemma ofReal_exp_integral_le {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
    [IsProbabilityMeasure μ] {f : Ω → ℝ} (hf : Integrable f μ) :
    ENNReal.ofReal (exp (∫ x, f x ∂μ)) ≤ ∫⁻ x, ENNReal.ofReal (exp (f x)) ∂μ := by
  by_cases hi : Integrable (fun x => exp (f x)) μ
  · rw [← ofReal_integral_eq_lintegral_ofReal hi (ae_of_all _ fun _ => (exp_pos _).le)]
    exact ENNReal.ofReal_le_ofReal (convexOn_exp.map_integral_le continuousOn_exp isClosed_univ
      (ae_of_all _ fun _ => mem_univ _) hf hi)
  · have : ∫⁻ x, ENNReal.ofReal (exp (f x)) ∂μ = ⊤ := by
      by_contra h
      exact hi ⟨continuous_exp.comp_aestronglyMeasurable hf.aestronglyMeasurable,
        (hasFiniteIntegral_iff_ofReal (ae_of_all _ fun _ => (exp_pos _).le)).mpr
          (lt_top_iff_ne_top.mpr h)⟩
    rw [this]; exact le_top

/-- `E exp(λ(F(X) − E F)) ≤ E exp(λ(F(X) − F(Y)))` (Jensen in `Y`). -/
lemma lintegral_exp_centered_le {F : E → ℝ} (hF : LipschitzWith 1 F) (l : ℝ) :
    ∫⁻ x, ENNReal.ofReal (exp (l * (F x - ∫ y, F y ∂stdGaussian E))) ∂stdGaussian E ≤
      ∫⁻ p, ENNReal.ofReal (exp (l * (F p.1 - F p.2))) ∂((stdGaussian E).prod (stdGaussian E)) := by
  have hFm : Measurable F := hF.continuous.measurable
  have hm : Measurable fun p : E × E => ENNReal.ofReal (exp (l * (F p.1 - F p.2))) :=
    ENNReal.measurable_ofReal.comp (continuous_exp.measurable.comp
      (measurable_const.mul ((hFm.comp measurable_fst).sub (hFm.comp measurable_snd))))
  rw [lintegral_prod _ hm.aemeasurable]
  refine lintegral_mono fun x => ?_
  have split : ∀ y, ENNReal.ofReal (exp (l * (F x - F y))) =
      ENNReal.ofReal (exp (l * F x)) * ENNReal.ofReal (exp (-l * F y)) := by
    intro y
    rw [← ENNReal.ofReal_mul (exp_pos _).le, ← exp_add]; ring_nf
  simp only [split]
  rw [lintegral_const_mul' _ _ ENNReal.ofReal_ne_top]
  have hJ := ofReal_exp_integral_le ((integrable_of_lipschitz hF).const_mul (-l))
  rw [integral_const_mul] at hJ
  calc ENNReal.ofReal (exp (l * (F x - ∫ y, F y ∂stdGaussian E)))
      = ENNReal.ofReal (exp (l * F x)) * ENNReal.ofReal (exp (-l * ∫ y, F y ∂stdGaussian E)) := by
        rw [← ENNReal.ofReal_mul (exp_pos _).le, ← exp_add]; ring_nf
    _ ≤ _ := by gcongr

/-- **Gaussian concentration for Lipschitz functions (Maurey–Pisier constant).** For the
standard Gaussian measure on a finite-dimensional real inner product space and a 1-Lipschitz
`F`, `P(F ≥ E F + t) ≤ exp(−2t²/π²)` for every `t ≥ 0`. -/
theorem gaussian_concentration {F : E → ℝ} (hF : LipschitzWith 1 F) {t : ℝ} (ht : 0 ≤ t) :
    (stdGaussian E).real {x | ∫ y, F y ∂stdGaussian E + t ≤ F x} ≤ exp (-2 * t ^ 2 / π ^ 2) := by
  set m := ∫ y, F y ∂stdGaussian E
  set l := 4 * t / π ^ 2
  have hl : 0 ≤ l := by positivity
  have hM := (lintegral_exp_centered_le hF l).trans (lintegral_exp_diff_le hF l)
  have hFm : Measurable F := hF.continuous.measurable
  have hfm : AEMeasurable (fun x => ENNReal.ofReal (exp (l * (F x - m)))) (stdGaussian E) :=
    (ENNReal.measurable_ofReal.comp (continuous_exp.measurable.comp
      (measurable_const.mul (hFm.sub measurable_const)))).aemeasurable
  have hMk := mul_meas_ge_le_lintegral₀ hfm (ENNReal.ofReal (exp (l * t)))
  have hsub : {x | m + t ≤ F x} ⊆
      {x | ENNReal.ofReal (exp (l * t)) ≤ ENNReal.ofReal (exp (l * (F x - m)))} := by
    intro x hx
    simp only [Set.mem_ofPred_eq] at hx ⊢
    exact ENNReal.ofReal_le_ofReal (exp_le_exp.mpr (by nlinarith))
  have key : ENNReal.ofReal (exp (l * t)) * stdGaussian E {x | m + t ≤ F x} ≤
      ENNReal.ofReal (exp (l ^ 2 * π ^ 2 / 8)) :=
    (le_trans (by gcongr) hMk).trans hM
  have key' := ENNReal.toReal_mono ENNReal.ofReal_ne_top key
  rw [ENNReal.toReal_mul, ENNReal.toReal_ofReal (exp_pos _).le,
    ENNReal.toReal_ofReal (exp_pos _).le, ← measureReal_def] at key'
  have hexp : exp (l ^ 2 * π ^ 2 / 8) = exp (l * t) * exp (-2 * t ^ 2 / π ^ 2) := by
    rw [← exp_add]; congr 1; simp only [l]; field_simp; ring
  rw [hexp] at key'
  exact le_of_mul_le_mul_left key' (exp_pos _)

end TTMT
