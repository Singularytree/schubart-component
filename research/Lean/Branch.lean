import Mathlib.Topology.Algebra.Ring.Real
import Mathlib.Topology.Connected.Clopen
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

open Topology Set Filter
namespace Schubart

-- A local isolated-zero dichotomy on a connected continuation.
theorem propagation {X : Type*} [TopologicalSpace X] [PreconnectedSpace X]
    (good : Set X)
    (seed : good.Nonempty)
    (dichotomy : ∀ x : X, goodᶜ ∈ 𝓝 x ∨ good ∈ 𝓝[≠] x) :
    ∀ x : X, good ∈ 𝓝[≠] x := by
  let U := interior goodᶜ
  have closedU : IsClosed U := by
    apply isOpen_compl_iff.mp
    apply isOpen_iff_mem_nhds.mpr
    intro x hx
    rcases dichotomy x with hall | hp
    · exact (hx (mem_interior_iff_mem_nhds.mpr hall)).elim
    · obtain ⟨V,hV,hsub⟩ := mem_nhdsWithin_iff_exists_mem_nhds_inter.mp hp
      refine mem_of_superset hV ?_
      intro y hy
      by_cases h : y = x
      · exact h.symm ▸ hx
      · exact fun hbad => (interior_subset hbad) (hsub ⟨hy,h⟩)
  have emptyU : U = ∅ := by
    rcases isClopen_iff.mp (show IsClopen U from ⟨closedU,isOpen_interior⟩) with he | hu
    · exact he
    · obtain ⟨x,hx⟩ := seed
      have h : x ∈ U := by rw [hu]; exact mem_univ _
      exact ((interior_subset h) hx).elim
  intro x
  rcases dichotomy x with ha | hp
  · have h : x ∈ U := mem_interior_iff_mem_nhds.mpr ha
    rw [emptyU] at h
    exact h.elim
  · exact hp

theorem transfer {X : Type*} [TopologicalSpace X] [PreconnectedSpace X]
    (good stable : Set X) (seed : good.Nonempty)
    (dichotomy : ∀ x : X, goodᶜ ∈ 𝓝 x ∨ good ∈ 𝓝[≠] x)
    (x : X) [NeBot (𝓝[≠] x)] (hs : stable ∈ 𝓝 x)
    (tube : Set X) (ht : tube ∈ 𝓝 x) :
    ∃ y ∈ tube, y ≠ x ∧ y ∈ stable ∧ y ∈ good := by
  have g : ∀ᶠ y in 𝓝[≠] x, y ∈ good := propagation good seed dichotomy x
  have s : ∀ᶠ y in 𝓝[≠] x, y ∈ stable := nhdsWithin_le_nhds hs
  have t : ∀ᶠ y in 𝓝[≠] x, y ∈ tube := nhdsWithin_le_nhds ht
  have h : ∀ᶠ y in 𝓝[≠] x, y ≠ x := self_mem_nhdsWithin
  exact (t.and (h.and (s.and g))).exists

-- Rational bounds widened from the interval output. Column factors are signed.
theorem seed_det (a b c d r s t : ℝ)
    (ha : 1.318 < a) (hb : 2.478 < b) (hc : 1.938 < c)
    (hd : d < -0.424) (hr : 0.0814 < r) (hs : s ≠ 0) (ht : t ≠ 0) :
    (a*s*(d*t)-b*t*(c*s))*r ≠ 0 := by
  have h : a*d-b*c < -5.35 := by
    nlinarith [mul_pos (sub_pos.mpr ha) (sub_pos.mpr hd),
      mul_pos (sub_pos.mpr hb) (sub_pos.mpr hc)]
  rw [show (a*s*(d*t)-b*t*(c*s))*r = (a*d-b*c)*s*t*r by ring]
  exact mul_ne_zero (mul_ne_zero (mul_ne_zero (by linarith) hs) ht) (by linarith)

#print axioms propagation
#print axioms transfer
#print axioms seed_det

-- Palindromic characteristic polynomial reduced to t = lambda + 1/lambda.
theorem spectral_test (a b : ℝ)
    (left : 0 < 4 - 2*a + b) (mid : b < 0) (right : 0 < 4 + 2*a + b) :
    ∃ r s : ℝ, (-2 < r ∧ r < 0) ∧ (0 < s ∧ s < 2) ∧
      ∀ x : ℝ, x^4 + a*x^3 + (b+2)*x^2 + a*x + 1 =
        (x^2-r*x+1)*(x^2-s*x+1) := by
  let f : ℝ → ℝ := fun x => x*x + a*x + b
  have hc : Continuous f :=
    ((continuous_id.mul continuous_id).add (continuous_const.mul continuous_id)).add continuous_const
  have hn : f 0 < 0 := by simp [f,mid]
  have hl : 0 < f (-2) := by unfold f; linarith
  have hr : 0 < f 2 := by unfold f; linarith
  obtain ⟨r,rr,er⟩ := intermediate_value_Ioo' (by norm_num : (-2:ℝ) ≤ 0)
    hc.continuousOn (show (0:ℝ) ∈ Ioo (f 0) (f (-2)) from ⟨hn,hl⟩)
  obtain ⟨s,ss,es⟩ := intermediate_value_Ioo (by norm_num : (0:ℝ) ≤ 2)
    hc.continuousOn (show (0:ℝ) ∈ Ioo (f 0) (f 2) from ⟨hn,hr⟩)
  have h : r - s ≠ 0 := sub_ne_zero.mpr (ne_of_lt (lt_trans rr.2 ss.1))
  unfold f at er es
  have hz : (r-s)*(r+s+a)=0 := by nlinarith
  have ha : a = -(r+s) := by linarith [((mul_eq_zero.mp hz).resolve_left h)]
  have hb : b = r*s := by rw [ha] at er; nlinarith
  refine ⟨r,s,rr,ss,?_⟩
  intro x
  rw [ha,hb]
  ring

theorem fold_unique (f : ℝ → ℝ) (I : Set ℝ)
    (mono : StrictMonoOn f I ∨ StrictAntiOn f I)
    {x y : ℝ} (hx : x ∈ I) (hy : y ∈ I) (fx : f x = 0) (fy : f y = 0) :
    x = y := by
  rcases mono with ho|ho
  · exact ho.injOn hx hy (fx.trans fy.symm)
  · exact ho.injOn hx hy (fx.trans fy.symm)

#print axioms spectral_test
#print axioms fold_unique
end Schubart
