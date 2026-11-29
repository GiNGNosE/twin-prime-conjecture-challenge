/-
  P2Reduction.lean — algebraic core of the Type II reduction, `u - 2` version.
  Core Lean 4 only (no Mathlib).

  Setting: `u = e * h` (u = p + 2), and the number tested for primality is `u - 2 = m * n`.
  Two factorisations with the same `(e, n)`:
      m * n = e * h - 2,      m' * n = e * h' - 2.
  Claims formalised here:
    1. `coprime_of_odd`     : if `e` is odd then `gcd e n = 1`.
    2. `forward`            : there is a unique integer `k` with
                              m' - m = e * k,  h' - h = k * n,  m * h' - m' * h = -2 * k.
    3. `backward`           : conversely, from  m * h' - m' * h = -2 * k,  m' - m = e * k,
                              `gcd k m = 1`, `k ≠ 0`  one recovers `n` with both factorisations.
  These are the `u - 2` analogues of (ti:determinant-forward) and (ti:determinant-reverse)
  in the manuscript's Type II section (there for `2u + 1`).
-/

namespace P2

/-- If `m n = e h - 2` and `e` is odd, then `e` and `n` are coprime. -/
theorem coprime_of_odd (m n e h : Int) (h1 : m * n = e * h - 2) (hodd : e % 2 = 1) :
    Int.gcd e n = 1 := by
  have hge : ((Int.gcd e n : Nat) : Int) ∣ e := Int.gcd_dvd_left e n
  have hgn : ((Int.gcd e n : Nat) : Int) ∣ n := Int.gcd_dvd_right e n
  -- the gcd divides `e * h - m * n = 2`
  have hg2 : ((Int.gcd e n : Nat) : Int) ∣ 2 := by
    obtain ⟨a, ha⟩ := hge
    obtain ⟨b, hb⟩ := hgn
    refine ⟨a * h - m * b, ?_⟩
    have : (2 : Int) = e * h - m * n := by omega
    rw [this]
    generalize (Int.gcd e n : Int) = g at ha hb
    subst ha hb
    grind
  have hg2' : Int.gcd e n ∣ 2 := Int.natCast_dvd_natCast.mp hg2
  have hle : Int.gcd e n ≤ 2 := Nat.le_of_dvd (by decide) hg2'
  have hpos : Int.gcd e n ≠ 0 := by
    intro h0
    rw [h0] at hg2'
    exact absurd (Nat.eq_zero_of_zero_dvd hg2') (by decide)
  -- the gcd is 1 or 2, and 2 is impossible because `e` is odd
  have hne2 : Int.gcd e n ≠ 2 := by
    intro h2
    rw [h2] at hge
    obtain ⟨a, ha⟩ := hge
    omega
  omega

/-- Forward change of variables. -/
theorem forward (m m' n e h h' : Int)
    (h1 : m * n = e * h - 2) (h2 : m' * n = e * h' - 2)
    (he : e ≠ 0) (hcop : Int.gcd e n = 1) :
    ∃ k : Int, m' - m = e * k ∧ h' - h = k * n ∧ m * h' - m' * h = -2 * k := by
  have key : n * (m' - m) = e * (h' - h) := by grind
  have hdvd : e ∣ n * (m' - m) := ⟨h' - h, key⟩
  have hdvd' : e ∣ (m' - m) := by
    have h3 := (Int.dvd_gcd_mul_iff_dvd_mul (k := e) (n := n) (m := m' - m)).mpr hdvd
    rw [hcop] at h3
    simpa using h3
  obtain ⟨k, hk⟩ := hdvd'
  have hkn : h' - h = k * n := by
    have : e * (h' - h) = e * (k * n) := by
      rw [← key, hk]; grind
    exact Int.eq_of_mul_eq_mul_left he this
  refine ⟨k, hk, hkn, ?_⟩
  grind

/-- Uniqueness of `k`. -/
theorem k_unique (m m' e k k' : Int) (he : e ≠ 0)
    (hk : m' - m = e * k) (hk' : m' - m = e * k') : k = k' := by
  have : e * k = e * k' := by rw [← hk, ← hk']
  exact Int.eq_of_mul_eq_mul_left he this

/-- Backward change of variables: from the pair of factorisations
`z' = m' * h`, `z = m * h'` with `z = z' - 2 * k` one recovers `n`. -/
theorem backward (m m' e h h' k : Int)
    (hdet : m * h' - m' * h = -2 * k) (hk : m' - m = e * k)
    (hk0 : k ≠ 0) (hcop : Int.gcd k m = 1) :
    ∃ n : Int, h' - h = k * n ∧ m * n = e * h - 2 ∧ m' * n = e * h' - 2 := by
  have key : m * (h' - h) = k * (e * h - 2) := by grind
  have hdvd : k ∣ m * (h' - h) := ⟨e * h - 2, key⟩
  have hdvd' : k ∣ (h' - h) := by
    have h3 := (Int.dvd_gcd_mul_iff_dvd_mul (k := k) (n := m) (m := h' - h)).mpr hdvd
    rw [hcop] at h3
    simpa using h3
  obtain ⟨n, hn⟩ := hdvd'
  have h1 : m * n = e * h - 2 := by
    have : k * (m * n) = k * (e * h - 2) := by
      rw [← key, hn]; grind
    exact Int.eq_of_mul_eq_mul_left hk0 this
  refine ⟨n, hn, h1, ?_⟩
  grind

end P2




