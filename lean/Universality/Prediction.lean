import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! The two polynomial predictors and their error convention. -/
namespace Universality
open Real Set
noncomputable section

inductive Response where
  | inertia
  | quadrupole
  deriving DecidableEq

namespace Response

def polynomial (k : Response) (s : ℝ) : ℝ :=
  match k with
  | inertia => (239094 + 98826*s + 20513*s^2 - 2903*s^3) / 100000
  | quadrupole => (155483 + 126403*s - 1657*s^2 - 10051*s^3 + 4952*s^4) / 100000

def predict (k : Response) (Λ : ℝ) : ℝ := exp (k.polynomial ((log Λ - 11/2)/4))

def logCap : Response → ℝ
  | inertia => 548/100000
  | quadrupole => 985/100000

def tolerance : Response → ℝ
  | inertia => 55/10000
  | quadrupole => 99/10000

def allowed (k : Response) (Λ : ℝ) : Set ℝ :=
  Ioo (k.predict Λ / (1 + k.tolerance)) (k.predict Λ / (1 - k.tolerance))

theorem tolerance_range (k : Response) : 0 < k.tolerance ∧ k.tolerance < 1 := by
  cases k <;> norm_num [tolerance]

/-- The arithmetic checker returns log bounds. Round the exponential upwards
    with a rational Taylor remainder. No floating-point primitive is used. -/
theorem cap (k : Response) :
    k.logCap < k.tolerance ∧ exp k.logCap < 1 + k.tolerance := by
  constructor
  · cases k <;> norm_num [logCap,tolerance]
  have estimate := Real.exp_bound' (x := k.logCap)
    (by cases k <;> norm_num [logCap]) (by cases k <;> norm_num [logCap])
    (n := 3) (by decide)
  cases k <;> norm_num [Finset.sum_range_succ, Nat.factorial, logCap, tolerance] at * <;>
    linarith

theorem relative {k : Response} {Λ actual : ℝ} (ha : 0 < actual)
    (h : |k.polynomial ((log Λ - 11/2)/4) - log actual| ≤ k.logCap) :
    |k.predict Λ / actual - 1| < k.tolerance := by
  let δ := k.polynomial ((log Λ - 11/2)/4) - log actual
  have ratio : k.predict Λ / actual = exp δ := by
    simp [δ, predict, exp_sub, exp_log ha]
  obtain ⟨hl,hu⟩ := abs_le.mp h
  have low : -k.logCap ≤ δ := hl
  have high : exp δ < 1+k.tolerance := lt_of_le_of_lt (exp_le_exp.mpr hu) k.cap.2
  rw [ratio, abs_lt]
  exact ⟨by linarith [add_one_le_exp δ,k.cap.1], by linarith⟩

/-- Asymmetric limits for the true response under a symmetric relative tolerance. -/
theorem interval {k : Response} {Λ a : ℝ} (ha : 0 < a) :
    |k.predict Λ / a - 1| < k.tolerance ↔ a ∈ k.allowed Λ := by
  have tp := k.tolerance_range
  have hp : 0 < 1+k.tolerance := by linarith
  have hm : 0 < 1-k.tolerance := by linarith
  rw [allowed, mem_Ioo, div_lt_iff₀ hp, lt_div_iff₀ hm, abs_lt]
  constructor
  · intro h
    have H := (div_lt_iff₀ ha).mp (show k.predict Λ / a < 1+k.tolerance by linarith)
    have L := (lt_div_iff₀ ha).mp (show 1-k.tolerance < k.predict Λ / a by linarith)
    constructor <;> linarith
  · intro h
    have H := (div_lt_iff₀ ha).mpr (show k.predict Λ < (1+k.tolerance)*a by linarith)
    have L := (lt_div_iff₀ ha).mpr (show (1-k.tolerance)*a < k.predict Λ by linarith)
    constructor <;> linarith

end Response

/-- A common prediction has an unavoidable worst-case loss. The proof uses
    the triangle inequality after weighting by the two true responses. -/
theorem indistinguishable {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (p : ℝ) :
    |b-a| / (a+b) ≤ max |p/a-1| |p/b-1| := by
  let e := max |p/a-1| |p/b-1|
  have one {y : ℝ} (hy : 0 < y) (h : |p/y-1| ≤ e) : |p-y| ≤ e*y := by
    rw [show p/y-1 = (p-y)/y by field_simp, abs_div, abs_of_pos hy] at h
    exact (div_le_iff₀ hy).mp h
  apply (div_le_iff₀ (add_pos ha hb)).mpr
  calc
    |b-a| = |(p-a)-(p-b)| := by ring_nf
    _ ≤ |p-a| + |p-b| := abs_sub _ _
    _ ≤ e*a + e*b := add_le_add (one ha (le_max_left ..)) (one hb (le_max_right ..))
    _ = _ := (mul_add e a b).symm

theorem harmonic_attains {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    let p := 2*a*b/(a+b)
    max |p/a-1| |p/b-1| = |b-a|/(a+b) := by
  intro p
  have hp := add_pos ha hb
  have l : p/a-1 = (b-a)/(a+b) := by dsimp [p]; field_simp; ring
  have r : p/b-1 = -((b-a)/(a+b)) := by dsimp [p]; field_simp; ring
  rw [l, r, abs_neg, max_self, abs_div, abs_of_pos hp]

/-- The conservative endpoints from S6. Only the upper bound on the smaller
    quadrupole and the lower bound on the larger one are needed. -/
inductive Pair where
  | R
  | J

namespace Pair

def smallerCap : Pair → ℝ
  | R => 40757273/10000000
  | J => 43510354/10000000

def largerFloor : Pair → ℝ
  | R => 41666705/10000000
  | J => 44395672/10000000

def errorFloor : Pair → ℝ
  | R => 1103/100000
  | J => 1007/100000

/-- A single prediction cannot reach the indicated error for both stars.
    The interval enclosures themselves are inputs, not computed by Lean. -/
theorem obstruction (w : Pair) {a b : ℝ} (ha : 0 < a) (A : a ≤ w.smallerCap)
    (B : w.largerFloor ≤ b) (p : ℝ) :
    w.errorFloor < max |p/a-1| |p/b-1| := by
  have hb : 0 < b := lt_of_lt_of_le (by cases w <;> norm_num [largerFloor]) B
  refine lt_of_lt_of_le ?_ (indistinguishable ha hb p)
  apply (lt_div_iff₀ (add_pos ha hb)).mpr
  cases w <;> simp only [smallerCap, largerFloor, errorFloor] at A B ⊢ <;>
    linarith [le_abs_self (b-a)]

end Pair

end
end Universality
