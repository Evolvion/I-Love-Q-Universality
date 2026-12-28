import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.FDeriv.Prod
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.FDeriv
import Mathlib.Analysis.Normed.Module.FiniteDimension
import Mathlib.Tactic.Linarith

/-! A common law for a finite catalogue. A parameter is (width, residual
jump fraction). One vector of controls belongs to each pressure band.
The proof uses openness of the *joint* map and retains a neighbourhood
of section targets as well as an interval of layer widths. -/
namespace Universality.Catalogue
open Set Filter Topology
noncomputable section

abbrev Params := ℝ × ℝ
abbrev Rows (n : ℕ) (E : Type*) := Fin n → E

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {n : ℕ}
    {F : Params × Rows n E → Rows n E}
    {D : Params × Rows n E →L[ℝ] Rows n E} {p : Params}

/-- A star sees no perturbation if only higher-pressure bands change. -/
def shielded (F : Params × Rows n E → Rows n E) (p : Params) : Prop :=
  ∀ i, ∀ᶠ v in 𝓝 (0 : Rows n E), (∀ j ≤ i, v j = 0) → F (p,v) i = F (p,0) i

/-- Only one diagonal block at a time has to be tested. -/
def independent (D : Params × Rows n E →L[ℝ] Rows n E) : Prop :=
  ∀ (i : Fin n) (v : Rows n E), (∀ j, j ≠ i → v j = 0) → D (0,v) i = 0 → v i = 0

theorem upper_zero (h : HasFDerivAt F D (p,0)) (hp : shielded F p)
    (i : Fin n) (v : Rows n E) (hv : ∀ j ≤ i, v j = 0) : D (0,v) i = 0 := by
  let path (t : ℝ) := (p, t • v)
  have tangent : HasDerivAt path (0,v) 0 := by
    simpa [path] using (hasDerivAt_const (0:ℝ) p).prodMk ((hasDerivAt_id' (0:ℝ)).smul_const v)
  have row : HasDerivAt (fun t => F (path t) i) (D (0,v) i) 0 :=
    (ContinuousLinearMap.proj i : Rows n E →L[ℝ] E).hasFDerivAt.comp_hasDerivAt 0
      (h.comp_hasDerivAt_of_eq 0 tangent (by simp [path]))
  have lim : Tendsto (fun t : ℝ => t • v) (𝓝 0) (𝓝 0) := by
    have ht : ContinuousAt (fun t : ℝ => t • v) 0 := tangent.continuousAt.snd
    simpa using ht.tendsto
  apply HasDerivAt.unique row
  apply (hasDerivAt_const (0 : ℝ) (F (p,0) i)).congr_of_eventuallyEq
  filter_upwards [lim.eventually (hp i)] with t ht
  exact ht (fun j hj => by simp [hv j hj])

theorem no_kernel (h : HasFDerivAt F D (p,0)) (hp : shielded F p)
    (blocks : independent D) (v : Rows n E) (hv : D (0,v) = 0) : v = 0 := by
  funext i
  change v i = 0
  induction i using WellFoundedLT.induction with
  | ind i ih =>
    let w : Rows n E := fun j => if j = i then v i else 0
    have low (j) (hj : j ≤ i) : (v-w) j = 0 := by
      rcases hj.eq_or_lt with rfl | lt
      · simp [w]
      · simp [w,lt.ne,ih j lt]
    have z := upper_zero h hp i _ low
    rw [show ((0 : Params),v-w) = (0,v) - (0,w) by simp, map_sub, hv] at z
    have fixed := blocks i w (by intro j hj; simp [w,hj]) (by simpa using z)
    simpa [w] using fixed

variable [FiniteDimensional ℝ E]

/-- Every neighbourhood of acceptable laws maps to a neighbourhood of
    parameter and section pairs. No choice of a global inverse is needed. -/
theorem open_map (h : HasStrictFDerivAt F D (p,0)) (hp : shielded F p)
    (blocks : independent D) {U : Set (Params × Rows n E)} (hu : U ∈ 𝓝 (p,0)) :
    (fun x => (x.1,F x)) '' U ∈ 𝓝 (p,F (p,0)) := by
  let : CompleteSpace E := FiniteDimensional.complete ℝ E
  let A := (ContinuousLinearMap.fst ℝ Params (Rows n E)).prod D
  have inj : Function.Injective A := by
    apply (injective_iff_map_eq_zero _).mpr
    rintro ⟨r,v⟩ eq
    change (r,D (r,v)) = (0,0) at eq
    obtain ⟨rfl,z⟩ := Prod.mk.inj eq
    exact Prod.ext rfl (no_kernel h.hasFDerivAt hp blocks v z)
  have sur : A.toLinearMap.range = ⊤ :=
    LinearMap.range_eq_top.mpr (LinearMap.injective_iff_surjective.mp inj)
  have df : HasStrictFDerivAt (fun x => (x.1,F x)) A (p,0) :=
    hasStrictFDerivAt_fst.prodMk h
  have mem := image_mem_map (m := fun x => (x.1,F x)) hu
  rw [df.map_nhds_eq_of_surj sur] at mem
  exact mem

/-- Uniform in the residual jump, for this fixed number and choice of stars.
    The input U can impose an arbitrarily small bound on all controls. -/
theorem common_width {K : Set ℝ} (compact : IsCompact K)
    {target : Rows n E} {U : Set (Params × Rows n E)}
    (base : ∀ d ∈ K, F ((0,d),0) = target)
    (free : ∀ d ∈ K, U ∈ 𝓝 ((0,d),0))
    (causal : ∀ d ∈ K, shielded F (0,d))
    (regular : ∀ d ∈ K, ∃ D, HasStrictFDerivAt F D ((0,d),0) ∧ independent D) :
    ∃ r > (0:ℝ), ∀ d ∈ K, ∀ w : ℝ, 0 < w → w < r →
      ∀ y, dist y target < r → ∃ v, ((w,d),v) ∈ U ∧ F ((w,d),v) = y := by
  let image := (fun x => (x.1,F x)) '' U
  let reindex (x : ℝ × (ℝ × Rows n E)) := ((x.2.1,x.1),x.2.2)
  have cont : Continuous reindex :=
    ((continuous_fst.comp continuous_snd).prodMk continuous_fst).prodMk
      (continuous_snd.comp continuous_snd)
  have contain : K ×ˢ ({(0,target)} : Set (ℝ × Rows n E)) ⊆
      reindex ⁻¹' interior image := by
    rintro ⟨d,y⟩ ⟨hd,hy⟩
    change y = (0,target) at hy
    subst y
    obtain ⟨D,h,diag⟩ := regular d hd
    have atD := open_map h (causal d hd) diag (free d hd)
    rw [base d hd] at atD
    exact mem_interior_iff_mem_nhds.mpr atD
  obtain ⟨_,V,_,ho,hk,hz,hv⟩ := generalized_tube_lemma compact isCompact_singleton
    (isOpen_interior.preimage cont) contain
  obtain ⟨r,hr,ball⟩ := Metric.isOpen_iff.mp ho _ (hz (mem_singleton _))
  refine ⟨r,hr,?_⟩
  intro d hd w hw small y near
  have inV : (w,y) ∈ V := ball (by
    simp [Metric.mem_ball,Prod.dist_eq,abs_of_pos hw,small,near])
  have hit : ((w,d),y) ∈ image := interior_subset (hv (show (d,w,y) ∈ _ from ⟨hk hd,inV⟩))
  obtain ⟨⟨p,v⟩,ok,eq⟩ := hit
  obtain ⟨rfl,e⟩ := Prod.mk.inj eq
  exact ⟨v,ok,e⟩

omit [NormedAddCommGroup E] [NormedSpace ℝ E] [FiniteDimensional ℝ E] in
/-- Once a single catalogue has both realizations, every estimate on
    that catalogue is wrong by at least five percentage points on one. -/
theorem five_points {X : Type*} (observations : X → Rows n E) (jump : X → ℝ)
    {a b : X} (same : observations a = observations b)
    (low : jump a = 0) (high : jump b = 1/10) (estimate : Rows n E → ℝ) :
    1/20 ≤ max |estimate (observations a)-jump a| |estimate (observations b)-jump b| := by
  rw [same,low,high,sub_zero]
  let z := estimate (observations b)
  rcases le_total z (1/20) with t | t
  · exact le_max_of_le_right (by linarith [neg_le_abs (z-1/10)])
  · exact le_max_of_le_left (t.trans (le_abs_self z))

end
end Universality.Catalogue
