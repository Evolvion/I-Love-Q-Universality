import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.MeasureTheory.Integral.IntervalIntegral.AbsolutelyContinuousFun
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Smoothing a transition. A lower sound-speed floor imposes a minimum
width. In the radial equation the large density derivative cancels exactly.
The last estimate is conditional on a uniform bound on the regular part. -/
namespace Universality.Layer
open Set MeasureTheory Filter
noncomputable section

def bridge (ref : ℝ → ℝ) (p₀ w jump left p : ℝ) :=
  ref p - (jump-left)*(1-(p-p₀)/w)

theorem endpoints (ref : ℝ → ℝ) {p₀ w jump left ρ : ℝ}
    (inner : ref p₀ = ρ+jump) (hw : 0 < w) :
    bridge ref p₀ w jump left p₀ = ρ+left ∧
    bridge ref p₀ w jump left (p₀+w) = ref (p₀+w) := by
  simp [bridge,inner,hw.ne']
  ring

theorem slope {ref : ℝ → ℝ} {p p₀ w jump left m : ℝ}
    (hr : HasDerivAt ref m p) (hm : 1 < m) (hl : left ≤ jump) (hw : 0 < w) :
    HasDerivAt (bridge ref p₀ w jump left) (m+(jump-left)/w) p ∧ 1 < m+(jump-left)/w := by
  constructor
  · have u := ((hasDerivAt_id' p).sub_const p₀).div_const w
    refine (hr.sub ((u.const_sub 1).const_mul (jump-left))).congr_deriv ?_
    ring
  · exact lt_add_of_lt_of_nonneg hm (div_nonneg (sub_nonneg.mpr hl) hw.le)

/-- Exact outer slope of the linear taper in units of εₒ. The floor
    1/20 is specific to this example, not imposed on the outer mantle. -/
def outerSlope (w : ℝ) :=
  (11/10+19/500)/((19/5)*(19/500)) + (1/10)/(w*(19/500))

theorem sly_width {w : ℝ} (hw : 0 < w) :
    1/20 ≤ 1/outerSlope w ↔ 38/175 ≤ w := by
  have pos : 0 < outerSlope w := by unfold outerSlope; positivity
  rw [le_div_iff₀ pos,outerSlope]
  field_simp
  constructor <;> intro t <;> linarith

/-- A profile-independent inequality. a carries the inner trace if
    there is a remaining jump. The pressure derivative is bounded a.e. -/
theorem cost {a b k gap : ℝ} {ρ : ℝ → ℝ} (ord : a ≤ b)
    (ac : AbsolutelyContinuousOnInterval ρ a b)
    (bound : deriv ρ ≤ᵐ[volume.restrict (Icc a b)] fun _ => k)
    (gain : gap ≤ ρ b - ρ a) : gap ≤ (b-a)*k := by
  have h := intervalIntegral.integral_mono_ae_restrict ord
    ac.intervalIntegrable_deriv intervalIntegrable_const bound
  rw [ac.integral_deriv_eq_sub, intervalIntegral.integral_const,smul_eq_mul] at h
  exact gain.trans h

def offset (g H : ℝ) := 1/(g*H)
def drift (u g H S p : ℝ) :=
  (g+4-2*p/S)*u^2 + (g*H/S+4*g+5-4*p/S)/(g*H)*u+(1+2*g)/(g^2*H*S)

theorem eliminate {W g H : ℝ → ℝ} {p S t a b : ℝ} {J : Set ℝ}
    (pg : g t ≠ 0) (ph : H t ≠ 0) (ps : S ≠ 0)
    (dg : HasDerivWithinAt g
      (a/H t*((H t+2*p)/S-1+(H t/S-2)*g t)) J t)
    (dh : HasDerivWithinAt H (-(a+b)) J t)
    (dw : HasDerivWithinAt W (b/(g t*H t^2)+
      a/H t*(H t/S+2-3/g t)*W t+a*(g t+4-2*p/S)*(W t)^2) J t) :
    HasDerivWithinAt (fun s => W s - offset (g s) (H s))
      (a*drift (W t-offset (g t) (H t)) (g t) (H t) S p) J t := by
  have du := (dg.mul dh).inv (mul_ne_zero pg ph)
  simp only [offset,one_div]
  refine (dw.sub du).congr_deriv ?_
  simp only [Pi.mul_apply,drift]
  field_simp
  ring

/-- Rapid conversion preserves the shifted state. Slow conversion has a
    smaller value of W immediately outside for the same incoming W. -/
theorem transfer {g hi ho : ℝ} (w : ℝ) (pg : 0 < g) (ho₀ : 0 < ho) (ord : ho ≤ hi) :
    let rapid := w+(1/ho-1/hi)/g
    rapid-offset g ho = w-offset g hi ∧ w ≤ rapid := by
  have hi₀ := ho₀.trans_le ord
  constructor
  · unfold offset
    field_simp
    ring
  · exact le_add_of_nonneg_right
      (div_nonneg (sub_nonneg.mpr (one_div_le_one_div_of_le ho₀ ord)) pg.le)

/-- The layer and its residual rapid jump differ from the original jump by
    at most width times the regular drift bound, in the shifted coordinate. -/
theorem thin {W g H : ℝ → ℝ} {f : ℝ → ℝ} {δ K out : ℝ} (small : 0 ≤ δ)
    (ode : ∀ t ∈ Icc (0:ℝ) 1, HasDerivWithinAt (fun s => W s - offset (g s) (H s))
      (δ*f t) (Icc 0 1) t)
    (bounded : ∀ t ∈ Ico (0:ℝ) 1, |f t| ≤ K) :
    let after := W 1 + (offset (g 1) out - offset (g 1) (H 1))
    |after - (W 0 + offset (g 1) out - offset (g 0) (H 0))| ≤ δ*K := by
  intro after
  have h := norm_image_sub_le_of_norm_deriv_le_segment_01' (C := δ*K) ode
    (fun t ht => by rw [Real.norm_eq_abs,abs_mul,abs_of_nonneg small]
                    exact mul_le_mul_of_nonneg_left (bounded t ht) small)
  rw [Real.norm_eq_abs] at h
  convert h using 2
  dsimp [after]
  ring

end
end Universality.Layer
