import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-! Local equations in log radius. The homogeneous and driven systems share
    a matrix. Project them first, then insert the physical coefficients. -/
namespace Universality.Flow
noncomputable section

def wedge (h k H K : ℝ) := h*K - k*H

theorem gauge (h k H K a : ℝ) :
    wedge h k (H+a*h) (K+a*k) = wedge h k H K := by
  unfold wedge
  ring

variable {x : ℝ} {h k H K N : ℝ → ℝ} {τ ξ μ ν X Y : ℝ}

/-- The two off-diagonal entries cancel from the determinant equation. -/
theorem driven_wedge
    (hh : HasDerivAt h (τ*h x + ξ*k x) x) (hk : HasDerivAt k (μ*h x) x)
    (hH : HasDerivAt H (τ*H x + ξ*K x + N x*X) x)
    (hK : HasDerivAt K (μ*H x + N x*Y) x) :
    HasDerivAt (fun r => wedge (h r) (k r) (H r) (K r))
      (τ*wedge (h x) (k x) (H x) (K x) + N x*(h x*Y-k x*X)) x := by
  refine ((hh.mul hK).sub (hk.mul hH)).congr_deriv ?_
  unfold wedge
  ring

/-- B is the driven determinant divided by the homogeneous amplitude and N. -/
theorem project
    (hh : HasDerivAt h (τ*h x + ξ*k x) x) (hk : HasDerivAt k (μ*h x) x)
    (hH : HasDerivAt H (τ*H x + ξ*K x + N x*X) x)
    (hK : HasDerivAt K (μ*H x + N x*Y) x)
    (hN : HasDerivAt N (ν*N x) x) (hn : h x ≠ 0) (nn : N x ≠ 0) :
    let U := k x/h x
    let B := wedge (h x) (k x) (H x) (K x) / (h x*N x)
    HasDerivAt (fun r => k r/h r) (μ-U*(τ+ξ*U)) x ∧
    HasDerivAt (fun r => wedge (h r) (k r) (H r) (K r)/(h r*N r))
      (Y-U*X-(ν+ξ*U)*B) x := by
  intro U B
  constructor
  · refine (hk.fun_div hh hn).congr_deriv ?_
    dsimp [U]
    field_simp
  · have dw := driven_wedge hh hk hH hK
    refine (dw.fun_div (hh.mul hN) (mul_ne_zero hn nn)).congr_deriv ?_
    simp only [U,B,Pi.mul_apply]
    field_simp
    ring

def tide (Z g t a d : ℝ) := 2*(1+2*Z) + t*(2*d-3+(2+a)*g-2*t)
def drag (g v a d : ℝ) := g+v*(5-d-2*g-4*a*v)
def spin (g t P v L a d : ℝ) :=
  L*(6-d+(a-2)*g-2*t-8*a*v)+24*a*v^2*(P+t/2)+6*g*(P-t/2)
def forced (g t P e B a : ℝ) :=
  (2*a*g-2*t-2-2*e)*B + (P+t/2)*(2*a*g/3) + (P-t/2)*(e^2/6)

theorem substitute {g s a t e B : ℝ} (hs : s ≠ 0) :
    let U := -s*t
    let r := 2*a*g/3
    let j := e^2/6
    let b := g*(r+j)+(r-j)/(2*s)
    let c := (1+g)*(r+j)
    c - U*b - (2*(1-a*g+e)+(-2/s)*U)*B = forced g t (1+g-U*g) e B a := by
  dsimp [forced]
  field_simp
  ring

variable {G S U E B V : ℝ → ℝ} {a d Z t P : ℝ}

theorem to_tide (hs : S x ≠ 0) (hz : G x = S x*(1+2*Z)) (ut : U x = -S x*t)
    (du : HasDerivAt U (-2*G x - U x*(1-d-2*G x-2/S x*U x)) x)
    (ds : HasDerivAt S ((2-d-a*G x)*S x) x) :
    HasDerivAt (fun r => -(U r/S r)) (tide Z (G x) t a d) x := by
  refine (du.fun_div ds hs).neg.congr_deriv ?_
  rw [ut,hz]
  unfold tide
  field_simp
  ring

theorem to_drag (he : E x ≠ 0)
    (dg : HasDerivAt G ((2-d+(a-2)*G x)*G x) x)
    (de : HasDerivAt E (a*G x*(4+E x)-E x*(3+E x)) x) :
    HasDerivAt (fun r => G r/E r) (drag (G x) (G x/E x) a d) x := by
  refine (dg.fun_div de he).congr_deriv ?_
  unfold drag
  field_simp
  ring

theorem to_spin (hg : G x ≠ 0) (he : E x ≠ 0) (hv : V x = G x/E x)
    (dg : HasDerivAt G ((2-d+(a-2)*G x)*G x) x)
    (dv : HasDerivAt V (drag (G x) (V x) a d) x)
    (db : HasDerivAt B (forced (G x) t P (E x) (B x) a) x) :
    HasDerivAt (fun r => 36*B r*V r^2/G r)
      (spin (G x) t P (V x) (36*B x*V x^2/G x) a d) x := by
  refine (((db.const_mul 36).mul (dv.pow 2)).fun_div dg hg).congr_deriv ?_
  simp only [Pi.mul_apply, Pi.pow_apply, Nat.reduceSub, pow_one, hv, spin, drag, forced]
  field_simp
  ring

/-- The normal of a differentiable comparison face in (ln Z, ln u,t,v,L). -/
structure Normal where
  z : ℝ
  u : ℝ
  t : ℝ
  v : ℝ
  l : ℝ

def speed (n : Normal) (Z u t v L q : ℝ) :=
  let g := Z*(1+3*u)
  let a := 3*(q+u)/(1+3*u)
  let d := 3*(1-q)/(1+3*u)
  let P := 1+g+t*g^2/(1+2*Z)
  n.z*((3*q-1)*(1+2*Z)) + n.u*(3*(1-q)-g*(q+u)/u) +
    n.t*tide Z g t a d + n.v*drag g v a d + n.l*spin g t P v L a d

/-- The endpoints may be rescaled by different strictly positive denominators.
    Convex interpolation applies to the original rates. -/
theorem endpoints (n : Normal) (Z u t v L q₀ q : ℝ) {a b : ℝ}
    (h : q₀ ≤ q) (k : q ≤ 1) (ha : 0 < a) (hb : 0 < b)
    (lo : 0 < a*speed n Z u t v L q₀) (hi : 0 < b*speed n Z u t v L 1) :
    0 < speed n Z u t v L q := by
  let f := speed n Z u t v L
  have hl : 0 < f q₀ := pos_of_mul_pos_right lo ha.le
  have hh : 0 < f 1 := pos_of_mul_pos_right hi hb.le
  rcases k.eq_or_lt with rfl | k
  · exact hh
  have mix : (1-q₀)*f q = (1-q)*f q₀ + (q-q₀)*f 1 := by
    dsimp only [f,speed,tide,drag,spin]
    simp only [div_eq_mul_inv]
    ring
  exact pos_of_mul_pos_right (mix.symm ▸ (add_pos_of_pos_of_nonneg
    (mul_pos (sub_pos.mpr k) hl) (mul_nonneg (sub_nonneg.mpr h) hh.le)) :
    0 < (1-q₀)*f q) (sub_nonneg.mpr (h.trans k.le))

/-- The price of checking a convex quadratic at the two ends of the drag range. -/
theorem chord (a b c l r x : ℝ) (ha : 0 ≤ a) (hl : l ≤ x) (hr : x ≤ r) :
    let f := fun y => a*y^2+b*y+c
    min (f l) (f r) - a*(r-l)^2/4 ≤ f x ∧ f x ≤ max (f l) (f r) := by
  intro f
  rcases (hl.trans hr).eq_or_lt with e | e
  · have h : x = l := by linarith
    simp [e,h]
  let m := min (f l) (f r)
  let M := max (f l) (f r)
  have bound : 0 ≤ a*(x-l)*(r-x) :=
    mul_nonneg (mul_nonneg ha (sub_nonneg.mpr hl)) (sub_nonneg.mpr hr)
  have loss : a*(x-l)*(r-x) ≤ a*(r-l)^2/4 := by
    nlinarith only [mul_nonneg ha (sq_nonneg (2*x-l-r))]
  have id : (r-x)*f l+(x-l)*f r = (r-l)*(f x + a*(x-l)*(r-x)) := by
    dsimp [f]
    ring
  have between : m ≤ f x + a*(x-l)*(r-x) ∧ f x + a*(x-l)*(r-x) ≤ M := by
    constructor
    · apply le_of_mul_le_mul_left _ (sub_pos.mpr e)
      rw [← id]
      nlinarith only [mul_le_mul_of_nonneg_left (show m ≤ f l from min_le_left ..)
        (sub_nonneg.mpr hr), mul_le_mul_of_nonneg_left (show m ≤ f r from min_le_right ..)
        (sub_nonneg.mpr hl)]
    · apply le_of_mul_le_mul_left _ (sub_pos.mpr e)
      rw [← id]
      nlinarith only [mul_le_mul_of_nonneg_left (show f l ≤ M from le_max_left ..)
        (sub_nonneg.mpr hr), mul_le_mul_of_nonneg_left (show f r ≤ M from le_max_right ..)
        (sub_nonneg.mpr hl)]
  constructor <;> linarith

end
end Universality.Flow
