import Universality.Catalogue
import Universality.Directions

/-! Composition of the rank certificate and the open mapping argument.
    An input impulse is transported all the way to the common section.
    Derivatives of the physical section map and localization of smooth
    perturbations are inputs to this formal statement. -/
namespace Universality.Restoration
open Directions Catalogue Set Filter Topology
noncomputable section

/-- Each column here is a function of positive central coordinate x.
    The propagator includes the change to a fixed-pressure section. -/
structure Jet where
  χ : ℝ
  β : ℝ
  d : ℝ
  M : ℝ → Mat
  R : ℝ → Mat
  F : ℕ → ℝ → Data
  chi : χ ∈ Icc (1/18) 1
  beta : β ∈ Icc 0 1
  coefficient : -(χ^6)*d = Rank.scaled χ β
  series : Tendsto (fun x => (M x).det / x^10) (𝓝[>] 0) (𝓝 d)
  regular : ∀ᶠ x in 𝓝[>] (0:ℝ),
    (rows F x).transpose = R x * M x ∧ (R x).det ≠ 0

variable {E : Type*} [AddCommGroup E] [Module ℝ E]

/-- E can be the entire space of smooth inputs supported in the band.
    Only the finite-dimensional response space needs a topology. -/
def localizes (j : Jet) (B : E →ₗ[ℝ] Data) : Prop :=
  ∀ᶠ x in 𝓝[>] (0:ℝ), ∃ U, IsOpen U ∧ x ∈ U ∧ derivatives U j.F ∧
    ∀ t ∈ U, j.F 0 t ∈ closure (B.range : Set Data)

theorem block (j : Jet) {B : E →ₗ[ℝ] Data} (h : localizes j B) :
    ∃ L : Data →ₗ[ℝ] E, B.comp L = LinearMap.id := by
  have full := annulus j.chi.1 j.chi.2 j.beta.1 j.beta.2 j.coefficient j.series j.regular
  obtain ⟨x,yes,U,op,atx,der,mem⟩ := (full.and h).exists
  exact B.exists_rightInverse_of_surjective (yes U op atx der B.range mem)

variable {n : ℕ}
abbrev Bank (n : ℕ) := Rows n Data

def diagonal (D : Params × Bank n →L[ℝ] Bank n) (i : Fin n) : Data →ₗ[ℝ] Data :=
  (LinearMap.proj i).comp (D.toLinearMap.comp
    (LinearMap.inr ℝ Params (Bank n) |>.comp (LinearMap.single ℝ (fun _ : Fin n => Data) i)))

theorem triangular {D : Params × Bank n →L[ℝ] Bank n}
    (unit : ∀ i, diagonal D i = LinearMap.id) : independent D := by
  intro i v h hz
  have single : Pi.single i (v i) = v := by
    funext k
    by_cases eq : k = i
    · simp [eq]
    · simp [eq,h k eq]
  have z : diagonal D i (v i) = 0 := by
    change D (0,Pi.single i (v i)) i = 0
    rwa [single]
  simpa [unit i] using z

abbrev Choice (n : ℕ) (E : Type*) [AddCommGroup E] [Module ℝ E] :=
  Fin n → Data →ₗ[ℝ] E

/-- Select seven controls per band from the full response space. For the
    selected controls, one common vector restores all section values, for
    every sufficiently small width and any remaining jump in [0,1/10]. -/
theorem hide
    (T : Fin n → E →ₗ[ℝ] Data) (inputs : ∀ i, ∃ j, localizes j (T i))
    (F : Choice n E → Params × Bank n → Bank n)
    (U : Choice n E → Set (Params × Bank n))
    (y : Bank n)
    (base : ∀ L d, d ∈ Icc (0:ℝ) (1/10) → F L ((0,d),0) = y)
    (admissible : ∀ L d, d ∈ Icc (0:ℝ) (1/10) → U L ∈ 𝓝 ((0,d),0))
    (bands : ∀ L d, d ∈ Icc (0:ℝ) (1/10) → shielded (F L) (0,d))
    (physics : ∀ L d, d ∈ Icc (0:ℝ) (1/10) →
      ∃ D, HasStrictFDerivAt (F L) D ((0,d),0) ∧ ∀ i, diagonal D i = (T i).comp (L i)) :
    ∃ (L : Choice n E) (r : ℝ), 0 < r ∧ ∀ w ∈ Ioo (0:ℝ) r, ∀ d ∈ Icc (0:ℝ) (1/10),
      ∃ v, ((w,d),v) ∈ U L ∧ F L ((w,d),v) = y := by
  have choose (i : Fin n) : ∃ L : Data →ₗ[ℝ] E, (T i).comp L = LinearMap.id := by
    obtain ⟨j,h⟩ := inputs i
    exact block j h
  obtain ⟨L,unit⟩ := Classical.axiomOfChoice choose
  have diag (d : ℝ) (hd : d ∈ Icc 0 (1/10)) :
      ∃ D, HasStrictFDerivAt (F L) D ((0,d),0) ∧ independent D := by
    obtain ⟨D,s,l⟩ := physics L d hd
    exact ⟨D,s,triangular (fun i => (l i).trans (unit i))⟩
  obtain ⟨r,hr,h⟩ := common_width isCompact_Icc (base L) (admissible L) (bands L) diag
  exact ⟨L,r,hr,fun w hw d hd => h d hd w hw.1 hw.2 y (by simpa using hr)⟩

end
end Universality.Restoration
