import Std

namespace CycleBlocks

private theorem finiteLowerBound (f : Nat → Int) (k : Nat) :
    ∃ b : Int, ∀ r < k, b ≤ f r := by
  induction k with
  | zero => exact ⟨0, by omega⟩
  | succ k ih =>
    obtain ⟨b, hb⟩ := ih
    refine ⟨min b (f k), ?_⟩
    intro r hr
    by_cases h : r = k
    · subst r; exact Int.min_le_right .. 
    · exact Int.le_trans (Int.min_le_left ..) (hb r (by omega))

/-- For cumulative integer costs whose increments are periodic, a finite
nonpositive-cost forward block at every position rules out positive net
cost over a period. Blocks can have different lengths and can wrap. -/
theorem periodDrift (f : Nat → Int) (k : Nat) (hk : 0 < k) (d : Int)
    (period : ∀ n, f (n+k) = f n + d)
    (blocks : ∀ n, ∃ e, n < e ∧ f e ≤ f n) : d ≤ 0 := by
  classical
  apply Int.le_of_not_gt
  intro hd
  let next (n : Nat) := (blocks n).choose
  have spec (n : Nat) : n < next n ∧ f (next n) ≤ f n := (blocks n).choose_spec
  let walk : Nat → Nat := Nat.rec 0 (fun _ n => next n)
  have walks (t : Nat) : t ≤ walk t ∧ f (walk t) ≤ f 0 := by
    induction t with
    | zero => exact ⟨Nat.le_refl _, Int.le_refl _⟩
    | succ t ih =>
      change t+1 ≤ next (walk t) ∧ f (next (walk t)) ≤ f 0
      have hs := spec (walk t)
      omega
  obtain ⟨b,hb⟩ := finiteLowerBound f k
  have grows (q r : Nat) (hr : r < k) : b + (q : Int) ≤ f (r+q*k) := by
    induction q with
    | zero => simpa using hb r hr
    | succ q ih =>
      rw [Nat.succ_mul, ← Nat.add_assoc, period]
      omega
  let q := (f 0-b).toNat+1
  let z := walk (q*k)
  have wz : q*k ≤ z ∧ f z ≤ f 0 := walks (q*k)
  have hq : q ≤ z/k := (Nat.le_div_iff_mul_le hk).2 wz.1
  have hg := grows (z/k) (z%k) (Nat.mod_lt z hk)
  rw [Nat.mul_comm (z/k) k, Nat.mod_add_div] at hg
  dsimp [q] at hq
  omega

#print axioms periodDrift
end CycleBlocks
