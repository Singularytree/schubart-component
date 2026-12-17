import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.Topology.Connected.Clopen
import Mathlib.Data.Real.Basic

open Set Function
namespace Schubart
variable {E : Type*} [AddCommGroup E] [Module ℝ E]

-- Exact finite telescoping with variable linear divided differences.
noncomputable def factor (H : E → E) (A : E → E →ₗ[ℝ] E) :
    ℕ → E → E →ₗ[ℝ] E
  | 0, _ => 0
  | n+1, z => LinearMap.id + (factor H A n (H z)).comp (A z)

theorem residual (H : E → E) (A : E → E →ₗ[ℝ] E) (n : ℕ) (z : E)
    (diff : ∀ i < n, let w := H^[i] z
                     H (H w) - H w = A w (H w - w)) :
    H^[n] z - z = factor H A n z (H z - z) := by
  induction n generalizing z with
  | zero => simp [factor]
  | succ n ih =>
    have d : H (H z) - H z = A z (H z - z) := diff 0 (Nat.zero_lt_succ n)
    have t := ih (H z) (fun i hi => by
      simpa only [Function.iterate_succ_apply] using diff (i+1) (Nat.succ_lt_succ hi))
    rw [Function.iterate_succ_apply, factor, LinearMap.add_apply,
      LinearMap.id_apply, LinearMap.comp_apply, ← d, ← t]
    exact (sub_add_sub_cancel (H^[n] (H z)) (H z) z).symm.trans (add_comm _ _)

theorem no_shortening (H : E → E) (A : E → E →ₗ[ℝ] E) (n : ℕ) (z : E)
    (diff : ∀ i < n, let w := H^[i] z
                     H (H w) - H w = A w (H w - w))
    (inj : Injective (factor H A n z)) (fixpoint : H^[n] z = z) :
    H z = z := by
  have t := residual H A n z diff
  rw [fixpoint, sub_self] at t
  exact sub_eq_zero.mp (inj (t.symm.trans (map_zero _).symm))

theorem rank_factor [FiniteDimensional ℝ E] {D : Type*}
    (T : D → E) (S : E →ₗ[ℝ] E)
    (rank : Surjective (fun d => S (T d))) :
    Bijective S ∧ Surjective T := by
  have hs : Surjective S := by
    intro x
    obtain ⟨d,h⟩ := rank x
    exact ⟨T d,h⟩
  have hi : Injective S := LinearMap.injective_iff_surjective.mpr hs
  refine ⟨⟨hi,hs⟩, ?_⟩
  intro x
  obtain ⟨d,h⟩ := rank (S x)
  exact ⟨d, hi h⟩

-- A surjective parity block and an independent transverse block give full rank.
theorem fold_rank {U V X Y : Type*}
    (B : U → X) (C : V → Y) (F : U × V → X × Y)
    (blocks : ∀ u v, F (u,v) = (B u,C v))
    (hu : Surjective B) (hv : Surjective C) : Surjective F := by
  rintro ⟨x,y⟩
  obtain ⟨u,rfl⟩ := hu x
  obtain ⟨v,rfl⟩ := hv y
  exact ⟨(u,v),blocks u v⟩

theorem primitive_transfer {X : Type*} [TopologicalSpace X] [PreconnectedSpace X]
    (short : Set X) (op : IsOpen short) (cl : IsClosed short)
    (x : X) (primitive : x ∉ short) : short = ∅ := by
  rcases isClopen_iff.mp (show IsClopen short from ⟨cl,op⟩) with he | hu
  · exact he
  · rw [hu] at primitive
    exact (primitive (mem_univ _)).elim
#print axioms residual
#print axioms no_shortening
#print axioms rank_factor
#print axioms fold_rank
#print axioms primitive_transfer
end Schubart
