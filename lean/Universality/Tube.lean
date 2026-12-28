import Mathlib.MeasureTheory.Integral.IntervalIntegral.AbsolutelyContinuousFun
import Mathlib.Topology.Order.IntermediateValue

/-!
Comparison at finite families of faces. The last feasible point before a
putative violation exists by compactness. Every inactive face has slack at
that point. The active faces can all be extended simultaneously, even if the
local law has a jump. We only need one-sided, a.e. information on a short
interval after contact. A sign just a.e. on the contact set would be vacuous.
-/
namespace Universality.Tube
open Set Filter Topology MeasureTheory

variable {ι : Type*} {a b : ℝ} {D : ι → ℝ → ℝ}

def good (D : ι → ℝ → ℝ) (r : ℝ) := ∀ j, 0 ≤ D j r

/-- Only neighbours to the right of contact are used. -/
def flux (f : ℝ → ℝ) (r : ℝ) : Prop :=
  ∀ᶠ s in 𝓝[>] r, AbsolutelyContinuousOnInterval f r s ∧
    0 ≤ᵐ[volume.restrict (Icc r s)] deriv f

theorem advance {f : ℝ → ℝ} {r : ℝ} (h : flux f r) :
    ∀ᶠ s in 𝓝[>] r, f r ≤ f s := by
  filter_upwards [h, eventually_mem_nhdsWithin] with s h₁ hs
  have h₂ := intervalIntegral.integral_nonneg_of_ae_restrict
    (mem_Ioi.mp hs).le h₁.2
  rw [h₁.1.integral_deriv_eq_sub] at h₂
  exact sub_nonneg.mp h₂

/-- The state need only be feasible at the contact itself. -/
structure Panel (D : ι → ℝ → ℝ) (a b : ℝ) : Prop where
  continuous : ∀ j, ContinuousOn (D j) (Icc a b)
  inward : ∀ r ∈ Ico a b, good D r → ∀ j, D j r = 0 → flux (D j) r

theorem Panel.extend [Finite ι] (p : Panel D a b)
    {r : ℝ} (hr : r ∈ Ico a b) (h : good D r) :
    ∀ᶠ s in 𝓝[>] r, good D s := by
  apply eventually_all.mpr
  intro j
  rcases (h j).eq_or_lt with hz | hp
  · exact (advance (p.inward r hr h j hz.symm)).mono (fun _ hs => (h j).trans hs)
  · have c : ContinuousWithinAt (D j) (Ioi r) r :=
      (p.continuous j r (Ico_subset_Icc_self hr)).mono_of_mem_nhdsWithin
        (Icc_mem_nhdsGT_of_mem hr)
    exact (c.eventually (lt_mem_nhds hp)).mono fun _ hs => le_of_lt hs

theorem Panel.encloses [Finite ι] (p : Panel D a b) (init : good D a)
    {s : ℝ} (hs : s ∈ Icc a b) : good D s := by
  let K := {r | r ∈ Icc a s ∧ good D r}
  have compact : IsCompact K := by
    have closed : IsClosed K := isClosed_Icc.isClosed_le
      (f := fun _ => (0 : ι → ℝ)) (g := fun r j => D j r)
      continuousOn_const (continuousOn_pi.mpr fun j =>
        (p.continuous j).mono (Icc_subset_Icc_right hs.2))
    exact isCompact_Icc.of_isClosed_subset closed (fun _ hr => hr.1)
  have ne : K.Nonempty := ⟨a, ⟨le_rfl,hs.1⟩,init⟩
  obtain ⟨r,⟨⟨har,hrs⟩,ok⟩,greatest⟩ := compact.exists_isMaxOn ne continuousOn_id
  rcases hrs.eq_or_lt with eq | lt
  · exact eq ▸ ok
  have more := p.extend (r := r) ⟨har,lt.trans_le hs.2⟩ ok
  obtain ⟨t,ht,valid⟩ := ((eventually_mem_set.mpr (Ioc_mem_nhdsGT lt)).and more).exists
  have ht' : t ∈ K := ⟨⟨har.trans ht.1.le,ht.2⟩,valid⟩
  exact False.elim (ht.1.not_ge (greatest ht'))

/-- A panel can change the number of faces or the coordinates of the tide.
    This interface records the required inclusion at the join. -/
inductive Route : Prop → Prop → Prop where
  | step {ι : Type*} [Finite ι] {D : ι → ℝ → ℝ} {a b : ℝ} {P Q : Prop}
      (ord : a ≤ b) (p : Panel D a b)
      (enter : P → good D a) (leave : good D b → Q) : Route P Q
  | join {P Q S : Prop} : Route P Q → Route Q S → Route P S

theorem propagate {P Q : Prop} (r : Route P Q) : P → Q := by
  induction r with
  | step ord p enter leave =>
    exact fun h => leave (p.encloses (enter h) ⟨ord, le_rfl⟩)
  | join _ _ one two => exact two ∘ one

end Universality.Tube
