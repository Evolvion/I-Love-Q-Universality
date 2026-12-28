import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
The signed relativistic excess. We work in areal radius, so the two
first-order equations contain 1/r. A finite set of interfaces is allowed.
No derivative is needed at an interface or at either endpoint.
-/
namespace Universality.Gap
open Set

/-- An elementary way to glue increasing functions across finitely many joins. -/
theorem grow {f : ℝ → ℝ} (joints : Finset ℝ) {a b : ℝ} (h : a < b)
    (hc : ContinuousOn f (Icc a b))
    (hpos : ∀ r ∈ Ioo a b, r ∉ joints → 0 < deriv f r) : f a < f b := by
  classical
  induction joints using Finset.induction_on generalizing a b with
  | empty =>
    have inc := strictMonoOn_of_deriv_pos (convex_Icc a b) hc (by
      rw [interior_Icc]
      exact fun r hr => hpos r hr (Finset.notMem_empty r))
    exact inc (left_mem_Icc.mpr h.le) (right_mem_Icc.mpr h.le) h
  | @insert c js _ ih =>
    by_cases hmid : c ∈ Ioo a b
    · obtain ⟨hl,hr⟩ := hmid
      apply lt_trans (b := f c)
      · apply ih hl (hc.mono (Icc_subset_Icc le_rfl hr.le))
        exact fun r h' hj => hpos r ⟨h'.1, h'.2.trans hr⟩
          (by simp [h'.2.ne, hj])
      · apply ih hr (hc.mono (Icc_subset_Icc hl.le le_rfl))
        exact fun r h' hj => hpos r ⟨hl.trans h'.1, h'.2⟩
          (by simp [h'.1.ne', hj])
    · apply ih h hc
      intro r hm hj
      have ne : r ≠ c := fun eq => hmid (eq ▸ hm)
      exact hpos r hm (by simp [ne, hj])

/-- The factor cancels the shared homogeneous term. The strict lower bound
    on the source is supplied by the separate rational sign calculation. -/
theorem positive_endpoint {R : ℝ} (hR : 0 < R) (joints : Finset ℝ)
    {E W : ℝ → ℝ} (hc : ContinuousOn (fun r => W r * E r) (Icc 0 R))
    (zero : W 0 * E 0 = 0) (hw : ∀ r ∈ Ioc 0 R, 0 < W r)
    (evolution : ∀ r ∈ Ioo 0 R, r ∉ joints → ∃ k source : ℝ,
      0 < source ∧ HasDerivAt W (-k * W r / r) r ∧
        HasDerivAt E ((k * E r + source) / r) r) :
    0 < E R := by
  have rise : W 0 * E 0 < W R * E R := by
    apply grow joints hR hc
    intro r hr hj
    obtain ⟨k,s,hs,hw',he'⟩ := evolution r hr hj
    have d : HasDerivAt (fun x => W x * E x) (W r * s / r) r :=
      (hw'.mul he').congr_deriv (by ring)
    rw [d.deriv]
    exact div_pos (mul_pos (hw r ⟨hr.1, hr.2.le⟩) hs) hr.1
  rw [zero] at rise
  exact pos_of_mul_pos_right rise (hw R ⟨hR, le_rfl⟩).le

/-- Exterior matching. Here d is the unscaled vacuum determinant vK - U hK,
    z the numerator f U + 2 c (1-c) and j the surface spin term. -/
theorem readout {η c d B z j : ℝ} (hη : 0 < η) (hc : 0 < c) (hd : 0 < d)
    (hE : 0 < 3*B + η^2*j/12 - (1+η/3)^2*z) :
    let i := η / ((6+2*η)*c^3)
    let q := 1 + 8*c^4/(5*d)*(36*B/η^2+j)
    let Λ := 8*z/(15*c^2*d)
    Λ < (q-1)*i^2 := by
  intro i q Λ
  have hχ : 0 < 1+η/3 := by positivity
  have identity : (q-1)*i^2 - Λ =
      8*(3*B + η^2*j/12 - (1+η/3)^2*z)/(15*c^2*d*(1+η/3)^2) := by
    dsimp [i,q,Λ]
    rw [show 6+2*η = 6*(1+η/3) by ring]
    field_simp
    ring
  exact sub_pos.mp (identity.symm ▸ (by positivity : 0 <
    8*(3*B + η^2*j/12 - (1+η/3)^2*z)/(15*c^2*d*(1+η/3)^2)))

end Universality.Gap
