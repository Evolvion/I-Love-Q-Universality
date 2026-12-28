import Universality.Prediction
import Universality.Tube

/-! Exterior matching and the forward theorem, conditional on the panel
and surface certificates. Each window is checked at the *same* tide. -/
namespace Universality.Surface
open Set Real
noncomputable section

/-- D is the vacuum determinant after division by c^4. -/
structure Slice where
  A : ℝ
  t : ℝ
  D : ℝ
  Ap : 0 < A
  Dp : 0 < D

namespace Slice
variable (s : Slice)

def c := s.A/(1+2*s.A)
def lambda := 8*(2*(1-s.c)-(1-2*s.c)*s.t)/(15*s.c^5*s.D)
def inertia (v : ℝ) := s.A/((6*v+2*s.A)*s.c^3)
def quad (l : ℝ) := 1+8*(l/s.A+1-s.t*(1+s.c))/(5*s.D)

theorem compactness (h : s.A ∈ Icc (1/8) (9/16)) :
    s.c ∈ Icc (1/10) (9/34) := by
  have ha := s.Ap
  have den : 0 < 1+2*s.A := by positivity
  rw [c,mem_Icc,le_div_iff₀ den,div_le_iff₀ den]
  constructor <;> linarith [h.1,h.2]

/-- Change from the unscaled formula to the coordinates of the last panel. -/
theorem match_exterior {v B : ℝ} (hv : 0 < v) :
    let η := s.A/v
    let l := 36*B*v^2/s.A
    let d := s.c^4*s.D
    let u := -s.c*s.t
    s.lambda = 8*((1-2*s.c)*u+2*s.c*(1-s.c))/(15*s.c^2*d) ∧
    s.inertia v = η/((6+2*η)*s.c^3) ∧
    s.quad l = 1+8*s.c^4/(5*d)*(36*B/η^2+1+u*(1+1/s.c)) := by
  have ha := s.Ap
  have hd := s.Dp
  have hc : 0 < s.c := by unfold c; positivity
  dsimp only [lambda,inertia,quad]
  refine ⟨?_,?_,?_⟩ <;> field_simp <;> ring

theorem drag_order : AntitoneOn s.inertia (Ioi 0) := by
  intro a ha b hb le
  have pos := s.Ap
  have hc : 0 < s.c := by unfold c; positivity
  change 0 < a at ha
  unfold inertia
  exact div_le_div_of_nonneg_left pos.le (by positivity)
    (mul_le_mul_of_nonneg_right (by linarith) (pow_nonneg hc.le _))

theorem spin_order : Monotone s.quad := by
  intro a b le
  unfold quad
  have e := div_le_div_of_nonneg_right le s.Ap.le
  exact add_le_add le_rfl (div_le_div_of_nonneg_right
    (mul_le_mul_of_nonneg_left (by linarith) (by norm_num)) (by have := s.Dp; positivity))

end Slice

/-- Both endpoint tests include positivity. In particular a finite value of
    Lean's totalized real log does not authorize a nonpositive response. -/
def tested (k : Response) (Λ x : ℝ) :=
  0 < x ∧ |k.polynomial ((log Λ - 11/2)/4) - log x| ≤ k.logCap

theorem between {k : Response} {Λ a x b : ℝ} (ha : tested k Λ a) (hb : tested k Λ b)
    (h : x ∈ Icc a b) : x ∈ k.allowed Λ ∧ |k.predict Λ / x - 1| < k.tolerance := by
  have A := (Response.interval ha.1).mp (Response.relative ha.1 ha.2)
  have B := (Response.interval hb.1).mp (Response.relative hb.1 hb.2)
  have inside : x ∈ k.allowed Λ := ⟨A.1.trans_le h.1, h.2.trans_lt B.2⟩
  exact ⟨inside, (Response.interval (ha.1.trans_le h.1)).mpr inside⟩

/-- Statements proved on the last polynomial panel by the external verifier.
    No ordering of the l endpoints on unvisited slices is assumed. -/
structure Ends (s : Slice) where
  loV : ℝ
  hiV : ℝ
  loL : ℝ
  hiL : ℝ
  pos : 0 < loV
  tide : 0 < s.lambda
  iLow : tested .inertia s.lambda (s.inertia hiV)
  iHigh : tested .inertia s.lambda (s.inertia loV)
  qLow : tested .quadrupole s.lambda (s.quad loL)
  qHigh : tested .quadrupole s.lambda (s.quad hiL)

def enclosed {s : Slice} (e : Ends s) (v l : ℝ) :=
  v ∈ Icc e.loV e.hiV ∧ l ∈ Icc e.loL e.hiL

theorem forward {entry : Prop} {s : Slice} (e : Ends s) {v l : ℝ}
    (chain : Tube.Route entry (enclosed e v l)) (centre : entry) :
    0 < s.lambda ∧
    |Response.inertia.predict s.lambda / s.inertia v - 1| < 55/10000 ∧
    |Response.quadrupole.predict s.lambda / s.quad l - 1| < 99/10000 := by
  obtain ⟨⟨a,b⟩,⟨c,d⟩⟩ := Tube.propagate chain centre
  have hv := e.pos.trans_le a
  exact ⟨e.tide, (between e.iLow e.iHigh
    ⟨s.drag_order hv (hv.trans_le b) b, s.drag_order e.pos hv a⟩).2,
    (between e.qLow e.qHigh ⟨s.spin_order c, s.spin_order d⟩).2⟩

end
end Universality.Surface
