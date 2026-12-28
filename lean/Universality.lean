import Universality.Flow
import Universality.Gap
import Universality.Layer
import Universality.Number
import Universality.Restoration
import Universality.Surface
import Mathlib.Topology.Order.IntermediateValue

/-! Public consequences. The physical inputs and the external calculations
are listed in the proof map. No numerical executable is called by Lean. -/
namespace Universality
open Set

/-- Turn separated Lambda brackets into an exact shared input. The local
    pressure of the comparison star need not vary monotonically. -/
theorem equal_tide (w : Pair) {a b Λ q₁ : ℝ} {tide quad : ℝ → ℝ}
    (ordered : a ≤ b) (smooth : ContinuousOn tide (Icc a b))
    (crossing : tide b ≤ Λ ∧ Λ ≤ tide a)
    (low : ∀ t ∈ Icc a b, 0 < quad t ∧ quad t ≤ w.smallerCap)
    (high : w.largerFloor ≤ q₁) :
    ∃ t ∈ Icc a b, tide t = Λ ∧ ∀ (estimate : ℝ × ℝ → ℝ) (M : ℝ),
      w.errorFloor < max |estimate (M,tide t)/quad t - 1| |estimate (M,Λ)/q₁ - 1| := by
  obtain ⟨t,member,eq⟩ := intermediate_value_Icc' ordered smooth crossing
  refine ⟨t,member,eq,?_⟩
  intro estimate M
  rw [eq]
  exact w.obstruction (low t member).1 (low t member).2 high _

/-- A positive, continuous integrating factor times the gap, followed
    through all regular phases and matched to the exterior. -/
theorem signed {R : ℝ} (pos : 0 < R) (joins : Finset ℝ)
    {E W : ℝ → ℝ} (cont : ContinuousOn (fun r => W r * E r) (Icc 0 R))
    (init : W 0 * E 0 = 0) (weight : ∀ r ∈ Ioc 0 R, 0 < W r)
    (law : ∀ r ∈ Ioo 0 R, r ∉ joins → ∃ k source : ℝ,
      0 < source ∧ HasDerivAt W (-k * W r / r) r ∧
        HasDerivAt E ((k * E r + source) / r) r)
    {η c d B z j : ℝ} (hη : 0 < η) (hc : 0 < c) (hd : 0 < d)
    (surface : E R = 3*B+η^2*j/12-(1+η/3)^2*z) :
    let i := η / ((6+2*η)*c^3)
    let q := 1 + 8*c^4/(5*d)*(36*B/η^2+j)
    let Λ := 8*z/(15*c^2*d)
    Λ < (q-1)*i^2 := by
  have h := Gap.positive_endpoint pos joins cont init weight law
  rw [surface] at h
  exact Gap.readout hη hc hd h

end Universality
