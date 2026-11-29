import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-!
Sign identity used in the cancellation step of the residual ideal operator
(equation `ideal-inclusion-exclusion` of the companion paper):
for nonempty finite sets `U`, `V`,
  (∑_{∅ ≠ A ⊆ U} (-1)^|A|) * (∑_{∅ ≠ B ⊆ V} (-1)^|B|) = 1,
so the comparison coefficients `-(-1)^(|A|+|B|)` sum to `-1`.
-/

open Finset

variable {α β : Type*} [DecidableEq α] [DecidableEq β]

/-- Sum of `(-1)^|A|` over nonempty subsets of a nonempty finite set is `-1`. -/
theorem sum_nonempty_subsets_neg_one_pow (U : Finset α) (hU : U.Nonempty) :
    ∑ A ∈ U.powerset.erase ∅, (-1 : ℤ) ^ A.card = -1 := by
  have h := Finset.sum_powerset_neg_one_pow_card (x := U)
  have hne : U ≠ ∅ := Finset.nonempty_iff_ne_empty.mp hU
  simp only [hne, ↓reduceIte] at h
  have hmem : (∅ : Finset α) ∈ U.powerset := Finset.empty_mem_powerset U
  have := Finset.add_sum_erase U.powerset (fun A => (-1 : ℤ) ^ A.card) hmem
  simp only [Finset.card_empty, pow_zero] at this
  linarith

/-- The comparison signs `-(-1)^(|A|+|B|)` over nonempty `A ⊆ U`, `B ⊆ V` sum to `-1`. -/
theorem comparison_signs (U : Finset α) (V : Finset β) (hU : U.Nonempty) (hV : V.Nonempty) :
    ∑ A ∈ U.powerset.erase ∅, ∑ B ∈ V.powerset.erase ∅,
        -((-1 : ℤ) ^ (A.card + B.card)) = -1 := by
  have h1 := sum_nonempty_subsets_neg_one_pow U hU
  have h2 := sum_nonempty_subsets_neg_one_pow V hV
  have : ∑ A ∈ U.powerset.erase ∅, ∑ B ∈ V.powerset.erase ∅,
        -((-1 : ℤ) ^ (A.card + B.card))
      = -((∑ A ∈ U.powerset.erase ∅, (-1 : ℤ) ^ A.card) *
          (∑ B ∈ V.powerset.erase ∅, (-1 : ℤ) ^ B.card)) := by
    rw [Finset.sum_mul_sum, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun A _ => ?_
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun B _ => ?_
    rw [pow_add]
  rw [this, h1, h2]
  norm_num


