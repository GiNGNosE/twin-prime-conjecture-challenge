import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-!
Telescoping identity behind the "lifespan" expansion of one prime in the transference proof
(equation `prefix-ghost` of the companion paper): for any numbers `x 0, …, x (a-1)`,

  ∏_{i < a} (1 - x i) = 1 - ∑_{j < a} x j * ∏_{j < i < a} (1 - x i).

In the application `x i = η_i * H_i` (damping loss at visit `i` times the indicator of a hit).
-/

open Finset

theorem prefix_telescope {R : Type*} [CommRing R] (x : ℕ → R) (a : ℕ) :
    ∏ i ∈ range a, (1 - x i)
      = 1 - ∑ j ∈ range a, x j * ∏ i ∈ Ico (j + 1) a, (1 - x i) := by
  induction a with
  | zero => simp
  | succ a ih =>
    rw [Finset.prod_range_succ, ih, Finset.sum_range_succ]
    have hlast : ∏ i ∈ Ico (a + 1) (a + 1), (1 - x i) = 1 := by simp
    rw [hlast, mul_one]
    have hstep : ∀ j ∈ range a,
        x j * ∏ i ∈ Ico (j + 1) (a + 1), (1 - x i)
          = (x j * ∏ i ∈ Ico (j + 1) a, (1 - x i)) * (1 - x a) := by
      intro j hj
      have hle : j + 1 ≤ a := Nat.succ_le_of_lt (Finset.mem_range.mp hj)
      rw [Finset.prod_Ico_succ_top hle]
      ring
    rw [Finset.sum_congr rfl hstep, ← Finset.sum_mul]
    ring


