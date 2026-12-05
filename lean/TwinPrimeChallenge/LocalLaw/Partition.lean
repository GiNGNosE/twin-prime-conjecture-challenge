import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Finset.Pi
import Mathlib.Data.Finset.Card
import Mathlib.Data.Fintype.Basic
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Pi
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Field.Basic
import Mathlib.Algebra.CharZero.Defs
import Mathlib.Data.Fintype.BigOperators

/-!
# The partition identity (Lemma 3.1 of `paper/`, Lemma P of `docs/43`), combinatorial part

An integer `u` is represented here only by the family `S i` of its marked prime divisors in
band `i`.  Removing one chosen prime from each band of a `K`-element set `T` of bands gives the
family `remove S T c` (the marked prime divisors of `h = u / a`, when `u` is clean).  The weight
attached to this choice is computed from the data of `h`, exactly as `γ_T(h)` in the lemma, and
the theorem says that the weights of all choices add up to `1` when at least `K` bands are hit,
and to `0` otherwise.

Not formalised: the translation between integers and these families (that for a clean `u` the
marked prime divisors of `u / a` are those of `u` with the primes of `a` removed).
-/

open Finset

namespace TwinPrimeChallenge.Partition

variable {ι : Type*} {𝕜 : Type*} [Field 𝕜] [CharZero 𝕜]

/-- The weights `∏ 1/w_i` cancel the number `∏ w_i` of choices, and the `K`-subsets are counted
by the binomial coefficient. -/
theorem partition_core (H : Finset ι) (w : ι → ℕ) (hw : ∀ i ∈ H, w i ≠ 0) (K : ℕ)
    (hK : K ≤ H.card) :
    ∑ T ∈ H.powersetCard K,
      ((∏ i ∈ T, (w i : 𝕜)) * (∏ i ∈ T, ((w i : 𝕜))⁻¹) * ((H.card.choose K : 𝕜))⁻¹) = 1 := by
  have hc : ((H.card.choose K : ℕ) : 𝕜) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hK).ne'
  have h1 : ∀ T ∈ H.powersetCard K,
      (∏ i ∈ T, (w i : 𝕜)) * (∏ i ∈ T, ((w i : 𝕜))⁻¹) * ((H.card.choose K : 𝕜))⁻¹
        = ((H.card.choose K : 𝕜))⁻¹ := by
    intro T hT
    rw [← Finset.prod_mul_distrib]
    have : ∏ i ∈ T, ((w i : 𝕜) * ((w i : 𝕜))⁻¹) = 1 := by
      apply Finset.prod_eq_one
      intro i hi
      have hiH : i ∈ H := (Finset.mem_powersetCard.mp hT).1 hi
      exact mul_inv_cancel₀ (by exact_mod_cast hw i hiH)
    rw [this, one_mul]
  rw [Finset.sum_congr rfl h1, Finset.sum_const, Finset.card_powersetCard, nsmul_eq_mul,
    mul_inv_cancel₀ hc]

variable [DecidableEq ι] {α : Type*} [DecidableEq α]

/-- The bands that contain a marked prime divisor. -/
def hits [Fintype ι] (S : ι → Finset α) : Finset ι := univ.filter fun i => (S i).Nonempty

/-- The family of marked prime divisors after removing the chosen prime `c i` from band `i`,
for every `i ∈ T`. -/
def remove (S : ι → Finset α) (T : Finset ι) (c : ∀ i ∈ T, α) : ι → Finset α :=
  fun i => if h : i ∈ T then (S i).erase (c i h) else S i

/-- The weight `γ_T(h)` of the lemma (without the factor `Φ_T(h)`), computed from the family of
`h = u / a`: the product over `i ∈ T` of `1 / (ω_i(h) + 1)`, divided by the number of
`K`-subsets of `hits(h) ∪ T`. -/
noncomputable def weight [Fintype ι] (𝕜 : Type*) [Field 𝕜] (S : ι → Finset α) (T : Finset ι) (K : ℕ)
    (c : ∀ i ∈ T, α) : 𝕜 :=
  (∏ i ∈ T, ((((remove S T c i).card + 1 : ℕ) : 𝕜))⁻¹) *
    ((((hits (remove S T c) ∪ T).card.choose K : ℕ) : 𝕜))⁻¹

theorem remove_card (S : ι → Finset α) (T : Finset ι) (c : ∀ i ∈ T, α)
    (hc : c ∈ T.pi S) {i : ι} (hi : i ∈ T) :
    (remove S T c i).card + 1 = (S i).card := by
  have hmem : c i hi ∈ S i := Finset.mem_pi.mp hc i hi
  have hrem : remove S T c i = (S i).erase (c i hi) := by simp [remove, hi]
  rw [hrem]
  exact Finset.card_erase_add_one hmem

theorem hits_remove [Fintype ι] (S : ι → Finset α) (T : Finset ι) (c : ∀ i ∈ T, α)
    (hT : T ⊆ hits S) : hits (remove S T c) ∪ T = hits S := by
  ext j
  by_cases hj : j ∈ T
  · have : j ∈ hits S := hT hj
    simp [hj, this]
  · have hrem : remove S T c j = S j := by simp [remove, hj]
    simp [hits, hrem, hj]

/-- **Partition identity, covered case.**  If at least `K` bands are hit, the weights of all
pairs (a `K`-set `T` of hit bands, a choice of one marked prime divisor in each band of `T`)
add up to `1`. -/
theorem partition_identity [Fintype ι] (S : ι → Finset α) (K : ℕ) (hK : K ≤ (hits S).card) :
    ∑ T ∈ (hits S).powersetCard K, ∑ c ∈ T.pi S, weight 𝕜 S T K c = 1 := by
  have key : ∀ T ∈ (hits S).powersetCard K, ∑ c ∈ T.pi S, weight 𝕜 S T K c
      = (∏ i ∈ T, ((S i).card : 𝕜)) * (∏ i ∈ T, (((S i).card : 𝕜))⁻¹)
          * ((((hits S).card.choose K : ℕ) : 𝕜))⁻¹ := by
    intro T hT
    have hTsub : T ⊆ hits S := (Finset.mem_powersetCard.mp hT).1
    have hw : ∀ c ∈ T.pi S, weight 𝕜 S T K c
        = (∏ i ∈ T, (((S i).card : 𝕜))⁻¹) * ((((hits S).card.choose K : ℕ) : 𝕜))⁻¹ := by
      intro c hc
      unfold weight
      rw [hits_remove S T c hTsub]
      congr 1
      apply Finset.prod_congr rfl
      intro i hi
      rw [remove_card S T c hc hi]
    rw [Finset.sum_congr rfl hw, Finset.sum_const, Finset.card_pi, nsmul_eq_mul, Nat.cast_prod,
      mul_assoc]
  rw [Finset.sum_congr rfl key]
  have hpos : ∀ i ∈ hits S, (S i).card ≠ 0 := by
    intro i hi
    have : (S i).Nonempty := (Finset.mem_filter.mp hi).2
    exact Finset.card_ne_zero.mpr this
  exact partition_core (hits S) (fun i => (S i).card) hpos K hK

omit [CharZero 𝕜] in
/-- **Partition identity, uncovered case.**  If fewer than `K` bands are hit there is no
admissible `T`, and the sum is `0`. -/
theorem partition_identity_uncovered [Fintype ι] (S : ι → Finset α) (K : ℕ)
    (hK : (hits S).card < K) :
    ∑ T ∈ (hits S).powersetCard K, ∑ c ∈ T.pi S, weight 𝕜 S T K c = 0 := by
  rw [Finset.powersetCard_eq_empty.mpr hK, Finset.sum_empty]

end TwinPrimeChallenge.Partition
