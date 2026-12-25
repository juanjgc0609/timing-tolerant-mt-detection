/-
Copyright (c) 2026 Juan José Gordillo Córdoba. All rights reserved.
Released under Apache 2.0 license.
-/
import TTMT.GaussConcentration
import Mathlib.Probability.Distributions.Gaussian.Real
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Probability.Distributions.Gaussian.HasGaussianLaw.Independence
import Mathlib.Probability.Moments.CovarianceBilin

/-!
# Gaussian integration by parts (Stein's lemma)

One-dimensional Stein identity for Lipschitz functions: `E[X g(X)] = E[g'(X)]` for `X ~ N(0,1)`.
-/

open MeasureTheory ProbabilityTheory Real Set Filter Topology

namespace TTMT

/-- The standard normal density. -/
noncomputable abbrev stdPDF : ℝ → ℝ := gaussianPDFReal 0 1

lemma stdPDF_eq (x : ℝ) : stdPDF x = (√(2 * π))⁻¹ * exp (-x ^ 2 / 2) := by
  simp [stdPDF, gaussianPDFReal_def]

lemma stdPDF_neg (x : ℝ) : stdPDF (-x) = stdPDF x := by
  rw [stdPDF_eq, stdPDF_eq, neg_sq]

lemma hasDerivAt_stdPDF (x : ℝ) : HasDerivAt stdPDF (-x * stdPDF x) x := by
  have h := (((hasDerivAt_pow 2 x).neg).div_const 2).exp.const_mul (√(2 * π))⁻¹
  have e : stdPDF = fun x => (√(2 * π))⁻¹ * exp (-x ^ 2 / 2) := funext stdPDF_eq
  rw [e]
  convert h using 1
  simp only [Pi.neg_apply]
  push_cast
  ring

lemma inv_sqrt_two_pi_le_one : (√(2 * π))⁻¹ ≤ 1 := by
  apply inv_le_one_of_one_le₀
  rw [show (1 : ℝ) = √1 by simp]
  exact Real.sqrt_le_sqrt (by nlinarith [two_le_pi])

lemma exp_neg_sq_half_le (x : ℝ) : exp (-x ^ 2 / 2) * (x ^ 2 / 2) ≤ 1 := by
  have h := add_one_le_exp (x ^ 2 / 2)
  have hp := exp_pos (x ^ 2 / 2)
  rw [show -x ^ 2 / 2 = -(x ^ 2 / 2) by ring, exp_neg]
  rw [inv_mul_le_iff₀ hp]
  linarith [sq_nonneg x]

lemma abs_mul_exp_le (x : ℝ) : |x| * exp (-x ^ 2 / 2) ≤ 1 := by
  have h := add_one_le_exp (x ^ 2 / 2)
  have hp := exp_pos (x ^ 2 / 2)
  rw [show -x ^ 2 / 2 = -(x ^ 2 / 2) by ring, exp_neg, ← div_eq_mul_inv, div_le_one hp]
  have : |x| ≤ x ^ 2 / 2 + 1 := by
    nlinarith [sq_abs x, sq_nonneg (|x| - 1), abs_nonneg x]
  linarith

lemma stdPDF_nonneg (x : ℝ) : 0 ≤ stdPDF x := gaussianPDFReal_nonneg 0 1 x

lemma lipschitz_stdPDF : LipschitzWith 1 stdPDF := by
  apply lipschitzWith_of_nnnorm_deriv_le (fun x => (hasDerivAt_stdPDF x).differentiableAt)
  intro x
  rw [(hasDerivAt_stdPDF x).deriv, ← NNReal.coe_le_coe, coe_nnnorm, Real.norm_eq_abs,
    NNReal.coe_one, stdPDF_eq, abs_mul, abs_neg, abs_mul, abs_of_nonneg (exp_pos _).le,
    abs_of_nonneg (by positivity : (0 : ℝ) ≤ (√(2 * π))⁻¹)]
  calc |x| * ((√(2 * π))⁻¹ * exp (-x ^ 2 / 2))
      = (√(2 * π))⁻¹ * (|x| * exp (-x ^ 2 / 2)) := by ring
    _ ≤ 1 * 1 := mul_le_mul inv_sqrt_two_pi_le_one (abs_mul_exp_le x)
        (by positivity) zero_le_one
    _ = 1 := by ring

lemma integrable_vol_of_gauss {f : ℝ → ℝ} (hf : Integrable f (gaussianReal 0 1)) :
    Integrable fun x => stdPDF x * f x := by
  rw [gaussianReal_of_var_ne_zero _ one_ne_zero,
    integrable_withDensity_iff_integrable_smul' (measurable_gaussianPDF 0 1)
      (ae_of_all _ fun _ => gaussianPDF_lt_top)] at hf
  simpa [toReal_gaussianPDF] using hf

lemma abs_le_of_lipschitz {g : ℝ → ℝ} {C : NNReal} (hg : LipschitzWith C g) (x : ℝ) :
    |g x| ≤ |g 0| + C * |x| := by
  have := hg.dist_le_mul x 0
  rw [Real.dist_eq, Real.dist_eq, sub_zero] at this
  have h2 := abs_sub_abs_le_abs_sub (g x) (g 0)
  linarith

lemma integrable_mul_lipschitz {g : ℝ → ℝ} {C : NNReal} (hg : LipschitzWith C g) :
    Integrable (fun x => x * g x) (gaussianReal 0 1) := by
  have h1 : Integrable (fun x : ℝ => x) (gaussianReal 0 1) :=
    (memLp_one_iff_integrable.mp (memLp_id_gaussianReal 1))
  have h2 : Integrable (fun x : ℝ => x ^ 2) (gaussianReal 0 1) :=
    (memLp_id_gaussianReal 2).integrable_sq
  refine Integrable.mono' ((h1.norm.const_mul |g 0|).add (h2.const_mul (C : ℝ)))
    (continuous_id.mul hg.continuous).aestronglyMeasurable (ae_of_all _ fun x => ?_)
  simp only [norm_mul, Real.norm_eq_abs, Pi.add_apply]
  have := abs_le_of_lipschitz hg x
  calc |x| * |g x| ≤ |x| * (|g 0| + C * |x|) := mul_le_mul_of_nonneg_left this (abs_nonneg x)
    _ = |g 0| * |x| + C * x ^ 2 := by rw [← sq_abs x]; ring

lemma integrable_deriv_lipschitz {g : ℝ → ℝ} {C : NNReal} (hg : LipschitzWith C g) :
    Integrable (deriv g) (gaussianReal 0 1) :=
  Integrable.mono' (integrable_const (C : ℝ)) (measurable_deriv g).aestronglyMeasurable
    (ae_of_all _ fun _ => norm_deriv_le_of_lipschitz hg)

lemma stdPDF_le (R : ℝ) (hR : 0 < R) : stdPDF R ≤ 2 / R ^ 2 := by
  rw [stdPDF_eq]
  have h := exp_neg_sq_half_le R
  have hR2 : 0 < R ^ 2 := by positivity
  calc (√(2 * π))⁻¹ * exp (-R ^ 2 / 2) ≤ 1 * exp (-R ^ 2 / 2) :=
        mul_le_mul_of_nonneg_right inv_sqrt_two_pi_le_one (exp_pos _).le
    _ ≤ 2 / R ^ 2 := by
        rw [one_mul, le_div_iff₀ hR2]; linarith

/-- **One-dimensional Stein identity.** For `g` Lipschitz and `X ~ N(0,1)`,
`E[X g(X)] = E[g'(X)]` (with `deriv g`, which is `0` where `g` is not differentiable). -/
theorem stein_real {g : ℝ → ℝ} {C : NNReal} (hg : LipschitzWith C g) :
    ∫ x, x * g x ∂(gaussianReal 0 1) = ∫ x, deriv g x ∂(gaussianReal 0 1) := by
  rw [integral_gaussianReal_eq_integral_smul one_ne_zero,
    integral_gaussianReal_eq_integral_smul one_ne_zero]
  simp only [smul_eq_mul]
  have hA := integrable_vol_of_gauss (integrable_mul_lipschitz hg)
  have hB := integrable_vol_of_gauss (integrable_deriv_lipschitz hg)
  have tA := intervalIntegral_tendsto_integral hA tendsto_neg_atTop_atBot tendsto_id
  have tB := intervalIntegral_tendsto_integral hB tendsto_neg_atTop_atBot tendsto_id
  set bd : ℝ → ℝ := fun R => g (id R) * stdPDF (id R) - g (-R) * stdPDF (-R) with hbd
  -- integration by parts on `[-R, R]`
  have key : ∀ R : ℝ, ∫ x in -R..id R, stdPDF x * (x * g x) =
      (∫ x in -R..id R, stdPDF x * deriv g x) - bd R := by
    intro R
    have hgac := (hg.lipschitzOnWith (s := uIcc (-R) (id R))).absolutelyContinuousOnInterval
    have hφac := (lipschitz_stdPDF.lipschitzOnWith (s := uIcc (-R) (id R))).absolutelyContinuousOnInterval
    have h := hgac.integral_mul_deriv_eq_deriv_mul hφac
    have e1 : (fun x => g x * deriv stdPDF x) = fun x => -(stdPDF x * (x * g x)) := by
      funext x; rw [(hasDerivAt_stdPDF x).deriv]; ring
    have e2 : (fun x => deriv g x * stdPDF x) = fun x => stdPDF x * deriv g x := by
      funext x; ring
    rw [e1, e2, intervalIntegral.integral_neg] at h
    simp only [hbd]
    linarith
  -- the boundary term vanishes
  have tbd : Tendsto bd atTop (𝓝 0) := by
    have hb : ∀ R : ℝ, 0 < R → |bd R| ≤ 2 * (2 * |g 0| * (R ^ 2)⁻¹ + 2 * C * R⁻¹) := by
      intro R hR
      simp only [hbd, id, stdPDF_neg]
      have h1 := abs_le_of_lipschitz hg R
      have h2 := abs_le_of_lipschitz hg (-R)
      rw [abs_neg, abs_of_pos hR] at h2
      rw [abs_of_pos hR] at h1
      have hp := stdPDF_nonneg R
      have hl := stdPDF_le R hR
      have hR2 : 0 < R ^ 2 := by positivity
      have k : (|g 0| + C * R) * stdPDF R ≤ 2 * |g 0| * (R ^ 2)⁻¹ + 2 * C * R⁻¹ := by
        calc (|g 0| + C * R) * stdPDF R ≤ (|g 0| + C * R) * (2 / R ^ 2) :=
              mul_le_mul_of_nonneg_left hl (by positivity)
          _ = 2 * |g 0| * (R ^ 2)⁻¹ + 2 * C * R⁻¹ := by field_simp
      calc |g R * stdPDF R - g (-R) * stdPDF R|
          ≤ |g R| * stdPDF R + |g (-R)| * stdPDF R := by
            have := abs_sub (g R * stdPDF R) (g (-R) * stdPDF R)
            rwa [abs_mul, abs_mul, abs_of_nonneg hp] at this
        _ ≤ (|g 0| + C * R) * stdPDF R + (|g 0| + C * R) * stdPDF R :=
            add_le_add (mul_le_mul_of_nonneg_right h1 hp) (mul_le_mul_of_nonneg_right h2 hp)
        _ ≤ 2 * (2 * |g 0| * (R ^ 2)⁻¹ + 2 * C * R⁻¹) := by linarith
    have t0 : Tendsto (fun R : ℝ => 2 * (2 * |g 0| * (R ^ 2)⁻¹ + 2 * C * R⁻¹)) atTop (𝓝 0) := by
      have a : Tendsto (fun R : ℝ => (R ^ 2)⁻¹) atTop (𝓝 0) :=
        (tendsto_pow_atTop two_ne_zero).inv_tendsto_atTop
      have b : Tendsto (fun R : ℝ => R⁻¹) atTop (𝓝 0) := tendsto_inv_atTop_zero
      simpa using ((a.const_mul (2 * |g 0|)).add (b.const_mul (2 * (C : ℝ)))).const_mul (2 : ℝ)
    refine squeeze_zero_norm' ?_ t0
    filter_upwards [eventually_gt_atTop 0] with R hR
    exact hb R hR
  have t2 : Tendsto (fun R => ∫ x in -R..id R, stdPDF x * (x * g x)) atTop
      (𝓝 ((∫ x, stdPDF x * deriv g x) - 0)) := by
    simp_rw [key]; exact tB.sub tbd
  rw [sub_zero] at t2
  exact tendsto_nhds_unique tA t2

/-! ### Stein's identity on a finite-dimensional inner product space -/

section Euclid

open scoped RealInnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

/-- `w ↦ (w − ⟪u, w⟫ u, ⟪u, w⟫)`. -/
noncomputable def splitL (u : E) : E →L[ℝ] E × ℝ :=
  (ContinuousLinearMap.id ℝ E - (innerSL ℝ u).smulRight u).prod (innerSL ℝ u)

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
lemma splitL_apply (u w : E) : splitL u w = (w - ⟪u, w⟫ • u, ⟪u, w⟫) := rfl

lemma cov_inner_stdGaussian (c d : E) :
    cov[fun w => ⟪c, w⟫, fun w => ⟪d, w⟫; stdGaussian E] = ⟪c, d⟫ := by
  rw [← covarianceBilin_apply_eq_cov IsGaussian.memLp_two_id, covarianceBilin_stdGaussian]
  rfl

/-- The component along a unit vector and the orthogonal residual are independent. -/
lemma indep_split {u : E} (hu : ‖u‖ = 1) :
    IndepFun (fun w : E => w - ⟪u, w⟫ • u) (fun w : E => ⟪u, w⟫) (stdGaussian E) := by
  have h : HasGaussianLaw (fun w : E => (w - ⟪u, w⟫ • u, ⟪u, w⟫)) (stdGaussian E) := by
    have h0 := (IsGaussian.hasGaussianLaw_id (μ := stdGaussian E)).map_fun (splitL u)
    simpa [splitL_apply] using h0
  refine h.indepFun_of_covariance_inner fun x y => ?_
  have e1 : (fun w : E => ⟪x, w - ⟪u, w⟫ • u⟫) = fun w => ⟪x - ⟪x, u⟫ • u, w⟫ := by
    funext w
    simp only [inner_sub_left, inner_sub_right, inner_smul_left, inner_smul_right,
      conj_trivial, real_inner_comm]
    ring
  have e2 : (fun w : E => ⟪y, ⟪u, w⟫⟫) = fun w => ⟪y • u, w⟫ := by
    funext w
    simp only [inner_smul_left, conj_trivial, RCLike.inner_apply]
    simp [mul_comm]
  rw [e1, e2, cov_inner_stdGaussian]
  simp only [inner_sub_left, inner_smul_left, inner_smul_right, conj_trivial,
    real_inner_self_eq_norm_sq, hu, real_inner_comm]
  ring

lemma map_inner_stdGaussian {u : E} (hu : ‖u‖ = 1) :
    (stdGaussian E).map (fun w => ⟪u, w⟫) = gaussianReal 0 1 := by
  have h := IsGaussian.map_eq_gaussianReal (μ := stdGaussian E) (innerSL ℝ u)
  rw [integral_strongDual_stdGaussian, variance_dual_stdGaussian, innerSL_apply_norm, hu] at h
  simpa using h

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
lemma lipschitz_line (u r : E) (hu : ‖u‖ = 1) : LipschitzWith 1 (fun t : ℝ => t • u + r) := by
  refine LipschitzWith.of_dist_le_mul fun t t' => ?_
  rw [dist_eq_norm, Real.dist_eq, add_sub_add_right_eq_sub, ← sub_smul, norm_smul, hu,
    Real.norm_eq_abs]
  simp

lemma integrable_inner_mul_lipschitz {g : E → ℝ} {C : NNReal} (hg : LipschitzWith C g) (u : E) :
    Integrable (fun w => ⟪u, w⟫ * g w) (stdGaussian E) := by
  have h1 : Integrable (fun w : E => ‖w‖) (stdGaussian E) := IsGaussian.integrable_id.norm
  have h2 : Integrable (fun w : E => ‖w‖ ^ 2) (stdGaussian E) :=
    (IsGaussian.memLp_two_id (μ := stdGaussian E)).integrable_norm_pow two_ne_zero
  refine Integrable.mono' (((h1.const_mul (‖u‖ * |g 0|)).add (h2.const_mul (‖u‖ * C))))
    ((continuous_const.inner continuous_id).mul hg.continuous).aestronglyMeasurable
    (ae_of_all _ fun w => ?_)
  have hgw : |g w| ≤ |g 0| + C * ‖w‖ := by
    have := hg.dist_le_mul w 0
    rw [Real.dist_eq, dist_zero_right] at this
    have h2 := abs_sub_abs_le_abs_sub (g w) (g 0)
    linarith
  have hi : |⟪u, w⟫| ≤ ‖u‖ * ‖w‖ := abs_real_inner_le_norm u w
  simp only [norm_mul, Real.norm_eq_abs, Pi.add_apply]
  calc |⟪u, w⟫| * |g w| ≤ (‖u‖ * ‖w‖) * (|g 0| + C * ‖w‖) :=
        mul_le_mul hi hgw (abs_nonneg _) (by positivity)
    _ = ‖u‖ * |g 0| * ‖w‖ + ‖u‖ * C * ‖w‖ ^ 2 := by ring

/-- **Stein's identity along a unit vector.** For `g` Lipschitz on `E`, `‖u‖ = 1`, and
`W ~ stdGaussian E`: `E[⟪u, W⟫ g(W)] = E[Dg(W) u]`. -/
theorem stein_unit {g : E → ℝ} {C : NNReal} (hg : LipschitzWith C g) {u : E} (hu : ‖u‖ = 1) :
    ∫ w, ⟪u, w⟫ * g w ∂(stdGaussian E) = ∫ w, fderiv ℝ g w u ∂(stdGaussian E) := by
  set γ := stdGaussian E
  set R : E → E := fun w => w - ⟪u, w⟫ • u with hR
  set s : E → ℝ := fun w => ⟪u, w⟫ with hs
  have hRc : Continuous R := by simp only [hR]; fun_prop
  have hsc : Continuous s := by simp only [hs]; fun_prop
  have hpc : Continuous fun w => (R w, s w) := hRc.prodMk hsc
  set ν := γ.map R
  have hprod : γ.map (fun w => (R w, s w)) = ν.prod (gaussianReal 0 1) := by
    rw [← map_inner_stdGaussian hu]
    exact (indep_split hu).map_prod_eq_prod_map_map hRc.aemeasurable hsc.aemeasurable
  have hrec : ∀ w, s w • u + R w = w := fun w => by simp [hR, hs]
  set H : E × ℝ → ℝ := fun q => q.2 * g (q.2 • u + q.1) with hH
  set D : E × ℝ → ℝ := fun q => fderiv ℝ g (q.2 • u + q.1) u with hD
  have hgc := hg.continuous
  have hHc : Continuous H := by simp only [hH]; fun_prop
  have hlinc : Continuous fun q : E × ℝ => q.2 • u + q.1 := by fun_prop
  have hDm : Measurable D := (measurable_fderiv_apply_const ℝ g u).comp hlinc.measurable
  -- integrability on the product
  have hHi : Integrable H (ν.prod (gaussianReal 0 1)) := by
    rw [← hprod, integrable_map_measure hHc.aestronglyMeasurable hpc.aemeasurable]
    have := integrable_inner_mul_lipschitz hg u
    refine this.congr (ae_of_all _ fun w => ?_)
    simp only [Function.comp_apply, hH]; rw [hrec]
  have hDi : Integrable D (ν.prod (gaussianReal 0 1)) := by
    refine Integrable.mono' (integrable_const (C : ℝ)) hDm.aestronglyMeasurable
      (ae_of_all _ fun q => ?_)
    have h := norm_fderiv_le_of_lipschitz ℝ (x₀ := q.2 • u + q.1) hg
    calc ‖D q‖ ≤ ‖fderiv ℝ g (q.2 • u + q.1)‖ * ‖u‖ := (fderiv ℝ g _).le_opNorm u
      _ ≤ C * 1 := by rw [hu]; gcongr
      _ = C := mul_one _
  -- differentiability almost everywhere on the product
  have hdiff : ∀ᵐ q ∂(ν.prod (gaussianReal 0 1)), DifferentiableAt ℝ g (q.2 • u + q.1) := by
    rw [← hprod]
    have hm : MeasurableSet {q : E × ℝ | DifferentiableAt ℝ g (q.2 • u + q.1)} :=
      (measurableSet_of_differentiableAt ℝ g).preimage hlinc.measurable
    rw [ae_map_iff hpc.aemeasurable hm]
    filter_upwards [ae_differentiableAt_stdGaussian hg] with w hw
    simpa [hrec] using hw
  have hdiff2 := Measure.ae_ae_of_ae_prod hdiff
  calc ∫ w, ⟪u, w⟫ * g w ∂γ = ∫ w, H (R w, s w) ∂γ := by
        congr 1; funext w; simp only [hH]; rw [hrec]
    _ = ∫ q, H q ∂(ν.prod (gaussianReal 0 1)) := by
        rw [← hprod, integral_map hpc.aemeasurable hHc.aestronglyMeasurable]
    _ = ∫ r, ∫ a, H (r, a) ∂(gaussianReal 0 1) ∂ν := integral_prod H hHi
    _ = ∫ r, ∫ a, D (r, a) ∂(gaussianReal 0 1) ∂ν := by
        refine integral_congr_ae ?_
        filter_upwards [hdiff2] with r hr
        have hl : LipschitzWith (C * 1) (fun t : ℝ => g (t • u + r)) :=
          hg.comp (lipschitz_line u r hu)
        calc ∫ a, H (r, a) ∂(gaussianReal 0 1)
            = ∫ a, a * g (a • u + r) ∂(gaussianReal 0 1) := rfl
          _ = ∫ a, deriv (fun t : ℝ => g (t • u + r)) a ∂(gaussianReal 0 1) := stein_real hl
          _ = ∫ a, D (r, a) ∂(gaussianReal 0 1) := by
              refine integral_congr_ae ?_
              filter_upwards [hr] with a ha
              have hline : HasDerivAt (fun t : ℝ => t • u + r) u a := by
                simpa using ((hasDerivAt_id a).smul_const u).add_const r
              exact (ha.hasFDerivAt.comp_hasDerivAt a hline).deriv
    _ = ∫ q, D q ∂(ν.prod (gaussianReal 0 1)) := (integral_prod D hDi).symm
    _ = ∫ w, D (R w, s w) ∂γ := by
        rw [← hprod, integral_map hpc.aemeasurable hDm.aestronglyMeasurable]
    _ = ∫ w, fderiv ℝ g w u ∂γ := by
        congr 1; funext w; simp only [hD]; rw [hrec]

end Euclid

end TTMT
