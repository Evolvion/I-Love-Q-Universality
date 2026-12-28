import Universality.Rank
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.FDeriv.Linear
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Normed.Module.FiniteDimension
import Mathlib.LinearAlgebra.Dual.Lemmas
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-! The seven-variable case. A pressure perturbation concentrated near
a radius approximates a transported input vector. If the reachable linear
space were proper, a single covector would kill that vector throughout
an annulus. Its first six log-radius derivatives would also be killed. -/
namespace Universality.Directions
open Matrix Filter Set Topology
noncomputable section

abbrev Data := Fin 7 → ℝ
abbrev Mat := Matrix (Fin 7) (Fin 7) ℝ

theorem near {χ β d : ℝ} {M : ℝ → Mat}
    (hc : 1/18 ≤ χ) (hC : χ ≤ 1) (hb : 0 ≤ β) (hB : β ≤ 1)
    (link : -(χ^6)*d = Rank.scaled χ β)
    (jet : Tendsto (fun x => (M x).det / x^10) (𝓝[>] 0) (𝓝 d)) :
    ∀ᶠ x in 𝓝[>] (0:ℝ), (M x).det < 0 := by
  have bound := Rank.lower hc hC hb hB
  rw [← link] at bound
  have negative : d < 0 := by
    by_contra! h
    linarith [mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr
      (show 0 ≤ χ^6 by positivity)) h]
  filter_upwards [jet.eventually (gt_mem_nhds negative),
    eventually_mem_nhdsWithin] with x hx hx'
  have px : 0 < x := hx'
  exact neg_of_div_neg_left hx (by positivity)

variable {U : Set ℝ} {F : ℕ → ℝ → Data}

def rows (F : ℕ → ℝ → Data) (x : ℝ) : Mat := fun i => F i.val x

def derivatives (U : Set ℝ) (F : ℕ → ℝ → Data) :=
  ∀ j < 6, ∀ t ∈ U, ∃ v, HasDerivAt (F j) v t ∧ F (j+1) t = (2*t) • v

theorem differentiate (op : IsOpen U) (law : derivatives U F)
    (f : Data →L[ℝ] ℝ) (vanish : ∀ t ∈ U, f (F 0 t) = 0) :
    ∀ j ≤ 6, ∀ t ∈ U, f (F j t) = 0 := by
  intro j
  induction j with
  | zero => exact fun _ => vanish
  | succ j ih =>
    intro h t ht
    obtain ⟨v,d,e⟩ := law j h t ht
    have eq : f ∘ F j =ᶠ[𝓝 t] fun _ => (0:ℝ) := by
      filter_upwards [op.mem_nhds ht] with r hr
      exact ih (Nat.le_of_succ_le h) r hr
    have z := (f.hasFDerivAt.comp_hasDerivAt t d).unique
      ((hasDerivAt_const t (0:ℝ)).congr_of_eventuallyEq eq)
    rw [e,map_smul,z,smul_zero]

theorem complete {x : ℝ} (op : IsOpen U) (atx : x ∈ U)
    (law : derivatives U F) (det : (rows F x).det ≠ 0)
    (V : Submodule ℝ Data) (approx : ∀ t ∈ U, F 0 t ∈ closure (V : Set Data)) :
    V = ⊤ := by
  by_contra bad
  obtain ⟨φ,hφ,kill⟩ := V.exists_dual_map_eq_bot_of_lt_top (lt_top_iff_ne_top.mpr bad)
    (by infer_instance)
  have annihilates : ∀ t ∈ U, φ.toContinuousLinearMap (F 0 t) = 0 := by
    intro t ht
    have inV := approx t ht
    rw [V.closed_of_finiteDimensional.closure_eq] at inV
    have mem : φ (F 0 t) ∈ V.map φ := ⟨_,inV,rfl⟩
    rwa [kill,Submodule.mem_bot] at mem
  have zero := differentiate op law φ.toContinuousLinearMap annihilates
  have sur := Matrix.vecMul_surjective_iff_isUnit.mpr
    ((rows F x).isUnit_iff_isUnit_det.mpr (isUnit_iff_ne_zero.mpr det))
  apply hφ
  apply LinearMap.ext
  intro y
  obtain ⟨v,rfl⟩ := sur y
  change φ (v ᵥ* rows F x) = 0
  rw [vecMul_eq_sum,map_sum]
  exact Finset.sum_eq_zero (fun i _ => by
    have z : φ (rows F x i) = 0 := zero i.val (Nat.le_of_lt_succ i.isLt) x atx
    rw [map_smul,z,smul_zero])

/-- An invertible propagator cannot destroy pointwise full rank. -/
theorem annulus {χ β d : ℝ} {M R : ℝ → Mat}
    (hc : 1/18 ≤ χ) (hC : χ ≤ 1) (hb : 0 ≤ β) (hB : β ≤ 1)
    (link : -(χ^6)*d = Rank.scaled χ β)
    (jet : Tendsto (fun x => (M x).det / x^10) (𝓝[>] 0) (𝓝 d))
    (transport : ∀ᶠ x in 𝓝[>] (0:ℝ), (rows F x)ᵀ = R x * M x ∧ (R x).det ≠ 0) :
    ∀ᶠ x in 𝓝[>] (0:ℝ), ∀ U, IsOpen U → x ∈ U → derivatives U F →
      ∀ V : Submodule ℝ Data, (∀ t ∈ U, F 0 t ∈ closure (V : Set Data)) → V = ⊤ := by
  filter_upwards [near hc hC hb hB link jet,transport] with x hn ht
  intro U op atx law
  apply complete op atx law
  rw [← det_transpose,ht.1,det_mul]
  exact mul_ne_zero ht.2 hn.ne

end
end Universality.Directions
