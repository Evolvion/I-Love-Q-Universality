import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! A seventh regular coordinate for a cold, single-current fluid.
Here r is areal radius. The weight X = μ √f cancels the gravity term
before the derivative is taken through the normalized integral. -/
namespace Universality.Number
open Real Set MeasureTheory Filter Topology
noncomputable section

def shell (n f : ℝ → ℝ) (r : ℝ) := 4*π*r^2*n r / √(f r)
def count (n f : ℝ → ℝ) (r : ℝ) := ∫ x in (0:ℝ)..r, shell n f x
def scaled (X N : ℝ → ℝ) (ρ r : ℝ) := X r*N r/(4*π*ρ*r^3)
def weight (μ f : ℝ → ℝ) (r : ℝ) := μ r * √(f r)

variable {r g α ρ H : ℝ} {μ f n : ℝ → ℝ}

/-- The two logarithmic rates have opposite g terms. -/
theorem cancel (hr : 0 < r) (hf : 0 < f r)
    (cold : HasDerivAt μ (-g*μ r/r) r)
    (gravity : HasDerivAt f (2*(g-α)*f r/r) r) :
    HasDerivAt (weight μ f) (-α*weight μ f r/r) r := by
  refine (cold.mul (gravity.sqrt hf.ne')).congr_deriv ?_
  have h := Real.sqrt_pos.mpr hf
  unfold weight
  field_simp
  rw [Real.sq_sqrt hf.le]
  ring

/-- N can be any primitive of the proper-volume source on the phase.
    This calculation never differentiates n. -/
theorem evolve {X N : ℝ → ℝ} {u : ℝ} (hr : 0 < r) (hρ : 0 < ρ)
    (dw : HasDerivAt X (-α*X r/r) r) (dn : HasDerivAt N u r)
    (firstLaw : X r*u = 4*π*ρ*r^2*H) :
    HasDerivAt (scaled X N ρ) ((H-(3+α)*scaled X N ρ r)/r) r := by
  have dv := ((hasDerivAt_id' r).pow 3).const_mul (4*π*ρ)
  refine ((dw.mul dn).fun_div dv (by change 4*π*ρ*r^3 ≠ 0; positivity)).congr_deriv ?_
  simp only [Pi.mul_apply,Pi.pow_apply,scaled,firstLaw,Nat.reduceSub,Nat.cast_ofNat]
  field_simp
  ring

/-- The actual integral has this derivative at an interior smooth point.
    The integral may traverse earlier jumps. -/
theorem coordinate {S : Set ℝ} (hr : 0 < r) (hf : 0 < f r) (hρ : 0 < ρ)
    (cold : HasDerivAt μ (-g*μ r/r) r)
    (gravity : HasDerivAt f (2*(g-α)*f r/r) r)
    (eos : μ r * n r = ρ * H)
    (integrable : IntervalIntegrable (shell n f) volume 0 r)
    (hs : IsOpen S) (hin : r ∈ S) (reg : ContinuousOn (shell n f) S) :
    HasDerivAt (scaled (weight μ f) (count n f) ρ)
      ((H-(3+α)*scaled (weight μ f) (count n f) ρ r)/r) r := by
  have dN : HasDerivAt (count n f) (shell n f r) r :=
    intervalIntegral.integral_hasDerivAt_right integrable
      (reg.stronglyMeasurableAtFilter hs r hin) (reg.continuousAt (hs.mem_nhds hin))
  apply evolve hr hρ (cancel hr hf cold gravity) dN
  have hp := Real.sqrt_pos.mpr hf
  unfold weight shell
  field_simp
  linear_combination eos

/-- Matching the section coordinate and keeping the mantle shell term
    unchanged suffices for equality of the total counts. -/
theorem outer {n₁ n₂ f₁ f₂ X : ℝ → ℝ} {R : ℝ}
    (hr : 0 < r) (hρ : 0 < ρ) (hx : 0 < X r) (ord : r ≤ R)
    (a : IntervalIntegrable (shell n₁ f₁) volume 0 r)
    (b : IntervalIntegrable (shell n₂ f₂) volume 0 r)
    (l : IntervalIntegrable (shell n₁ f₁) volume r R)
    (m : IntervalIntegrable (shell n₂ f₂) volume r R)
    (same : EqOn (shell n₁ f₁) (shell n₂ f₂) (Icc r R))
    (eq : scaled X (count n₁ f₁) ρ r = scaled X (count n₂ f₂) ρ r) :
    count n₁ f₁ R = count n₂ f₂ R := by
  have eqN : count n₁ f₁ r = count n₂ f₂ r := by
    unfold scaled at eq
    exact mul_left_cancel₀ hx.ne' ((div_left_inj' (by positivity : 4*π*ρ*r^3 ≠ 0)).mp eq)
  have tail : (∫ x in r..R, shell n₁ f₁ x) = ∫ x in r..R, shell n₂ f₂ x := by
    apply intervalIntegral.integral_congr
    rwa [uIcc_of_le ord]
  unfold count at *
  rw [← intervalIntegral.integral_add_adjacent_intervals a l,
      ← intervalIntegral.integral_add_adjacent_intervals b m, eqN,tail]

end
end Universality.Number
