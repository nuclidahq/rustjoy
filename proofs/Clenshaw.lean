/-!
# Formal Proof of Clenshaw's Algorithm (`csevl` in `src/rustjoy/mathm.rs`)

Zero-dependency Lean 4 proof that the Clenshaw backward recurrence in `rustjoy`'s
`csevl` computes the exact Chebyshev series (SLATEC `dcsevl` convention):

  b0 - b2 = c_0 * T_0(x) + 2 * Σ_{k=1}^{n-1} c_k * T_k(x)

Over ℝ (or any field of characteristic ≠ 2), dividing by 2 yields:

  (b0 - b2) / 2 = (c_0 / 2) * T_0(x) + Σ_{k=1}^{n-1} c_k * T_k(x).

We also prove that the imperative loop order in `csevl` (`i = 1..=n`,
`ni = n + 1 - i`) produces the exact same `(b0, b1, b2)` state.

Verify with: `lean proofs/Clenshaw.lean`
-/

/-- Minimal commutative ring typeclass (satisfied by ℝ, ℚ, ℤ, etc.). -/
class CommRing (R : Type u) extends Add R, Sub R, Mul R, Neg R where
  zero : R
  one : R
  add_assoc : ∀ a b c : R, (a + b) + c = a + (b + c)
  add_comm : ∀ a b : R, a + b = b + a
  zero_add : ∀ a : R, zero + a = a
  add_zero : ∀ a : R, a + zero = a
  neg_add_cancel : ∀ a : R, -a + a = zero
  sub_eq_add_neg : ∀ a b : R, a - b = a + -b
  mul_assoc : ∀ a b c : R, (a * b) * c = a * (b * c)
  mul_comm : ∀ a b : R, a * b = b * a
  one_mul : ∀ a : R, one * a = a
  mul_one : ∀ a : R, a * one = a
  zero_mul : ∀ a : R, zero * a = zero
  mul_zero : ∀ a : R, a * zero = zero
  left_distrib : ∀ a b c : R, a * (b + c) = a * b + a * c
  right_distrib : ∀ a b c : R, (a + b) * c = a * c + b * c

instance {R : Type u} [CommRing R] : OfNat R 0 := ⟨CommRing.zero⟩
instance {R : Type u} [CommRing R] : OfNat R 1 := ⟨CommRing.one⟩

namespace Clenshaw

variable {R : Type u} [CommRing R]

private theorem zero_add (a : R) : 0 + a = a := CommRing.zero_add a
private theorem add_zero (a : R) : a + 0 = a := CommRing.add_zero a
private theorem neg_add_cancel (a : R) : -a + a = 0 := CommRing.neg_add_cancel a
private theorem one_mul (a : R) : 1 * a = a := CommRing.one_mul a
private theorem mul_one (a : R) : a * 1 = a := CommRing.mul_one a
private theorem zero_mul (a : R) : 0 * a = 0 := CommRing.zero_mul a
private theorem mul_zero (a : R) : a * 0 = 0 := CommRing.mul_zero a

def two (R : Type u) [CommRing R] : R := (1 : R) + 1

private theorem mul_neg (a b : R) : a * (-b) = -(a * b) := by
  have h1 : a * (-b) + a * b = 0 := by
    rw [← CommRing.left_distrib, neg_add_cancel, mul_zero]
  have h2 : (a * (-b) + a * b) + -(a * b) = 0 + -(a * b) := by rw [h1]
  rw [CommRing.add_assoc, CommRing.add_comm (a * b), neg_add_cancel,
      add_zero, zero_add] at h2
  exact h2

private theorem neg_mul (a b : R) : (-a) * b = -(a * b) := by
  rw [CommRing.mul_comm, mul_neg, CommRing.mul_comm]

private theorem sub_zero (a : R) : a - 0 = a := by
  have h0 : -(0 : R) = 0 := by
    have := neg_add_cancel (0 : R)
    rw [add_zero] at this
    exact this
  rw [CommRing.sub_eq_add_neg, h0, add_zero]

private theorem left_distrib_sub (a b c : R) : a * (b - c) = a * b - a * c := by
  rw [CommRing.sub_eq_add_neg, CommRing.left_distrib, mul_neg, ← CommRing.sub_eq_add_neg]

private theorem right_distrib_sub (a b c : R) : (a - b) * c = a * c - b * c := by
  rw [CommRing.sub_eq_add_neg, CommRing.right_distrib, neg_mul, ← CommRing.sub_eq_add_neg]

private theorem two_mul (a : R) : two R * a = a + a := by
  unfold two
  rw [CommRing.right_distrib, one_mul]

private theorem add_sub_assoc (a b c : R) : (a + b) - c = a + (b - c) := by
  rw [CommRing.sub_eq_add_neg, CommRing.sub_eq_add_neg, CommRing.add_assoc]

private theorem sub_add_comm (a b c : R) : (a - b) + c = (a + c) - b := by
  rw [CommRing.sub_eq_add_neg, CommRing.sub_eq_add_neg, CommRing.add_assoc,
      CommRing.add_comm (-b) c, ← CommRing.add_assoc]

private theorem sub_sub_comm (a b c : R) : (a - b) - c = (a - c) - b := by
  rw [CommRing.sub_eq_add_neg, CommRing.sub_eq_add_neg, CommRing.sub_eq_add_neg,
      CommRing.sub_eq_add_neg, CommRing.add_assoc, CommRing.add_comm (-b) (-c),
      ← CommRing.add_assoc]

/-- Chebyshev polynomial of the first kind `T_k(x)`. -/
def T (x : R) : Nat → R
  | 0 => 1
  | 1 => x
  | k + 2 => two R * x * T x (k + 1) - T x k

/-- Exact Chebyshev tail sum `Σ_{j=0}^{m-1} c(offset + j) * T_{offset + j}(x)`. -/
def chebTail (x : R) (c : Nat → R) (offset : Nat) : Nat → R
  | 0 => 0
  | m + 1 => c offset * T x offset + chebTail x c (offset + 1) m

/-- Backward Clenshaw recurrence state `(b_offset, b_{offset+1}, b_{offset+2})`
    for `m` terms starting at `offset` (reading `c (offset + m - 1)` down to `c offset`). -/
def csevlState (x : R) (c : Nat → R) (offset : Nat) : Nat → R × R × R
  | 0 => (0, 0, 0)
  | m + 1 =>
    let (b1, b2, _) := csevlState x c (offset + 1) m
    let b0 := two R * x * b1 - b2 + c offset
    (b0, b1, b2)

/-- Forward-iteration loop matching `csevl` in `src/rustjoy/mathm.rs`:
    `for i in 1..=n { b2 = b1; b1 = b0; b0 = 2*x*b1 - b2 + cs[n - i]; }` -/
def csevlLoop (x : R) (c : Nat → R) : Nat → R × R × R
  | 0 => (0, 0, 0)
  | n => go n (0, 0, 0)
where
  go : Nat → R × R × R → R × R × R
  | 0, st => st
  | k + 1, (b0, b1, _) =>
    let b2' := b1
    let b1' := b0
    let b0' := two R * x * b1' - b2' + c k
    go k (b0', b1', b2')

/-- Key Clenshaw invariant: for any `offset ≥ 0` and `m ≥ 0`, if
    `(b0, b1, _) = csevlState x c (offset + 1) m`, then
    `b0 * T_{offset + 1}(x) - b1 * T_{offset}(x) = Σ_{j=0}^{m-1} c(offset + 1 + j) * T_{offset + 1 + j}(x)`. -/
theorem clenshaw_invariant (x : R) (c : Nat → R) :
    ∀ (m offset : Nat),
      let (b0, b1, _) := csevlState x c (offset + 1) m
      b0 * T x (offset + 1) - b1 * T x offset = chebTail x c (offset + 1) m
  | 0, offset => by
    simp only [csevlState, chebTail, zero_mul, sub_zero]
  | m + 1, offset => by
    simp only [csevlState, chebTail]
    have ih := clenshaw_invariant x c m (offset + 1)
    rcases hst : csevlState x c (offset + 1 + 1) m with ⟨b1, b2, b3⟩
    rw [hst] at ih
    simp only at ih ⊢
    rw [CommRing.right_distrib, right_distrib_sub]
    rw [sub_add_comm, CommRing.add_comm (two R * x * b1 * T x (offset + 1)) (c (offset + 1) * T x (offset + 1))]
    rw [add_sub_assoc, add_sub_assoc]
    congr 1
    rw [← ih]
    have hT : T x (offset + 2) = two R * x * T x (offset + 1) - T x offset := rfl
    rw [hT, left_distrib_sub]
    have hmul : two R * x * b1 * T x (offset + 1) = b1 * (two R * x * T x (offset + 1)) := by
      calc two R * x * b1 * T x (offset + 1)
          = (two R * x) * (b1 * T x (offset + 1)) := CommRing.mul_assoc _ _ _
        _ = (two R * x) * (T x (offset + 1) * b1) := by rw [CommRing.mul_comm b1]
        _ = ((two R * x) * T x (offset + 1)) * b1 := (CommRing.mul_assoc _ _ _).symm
        _ = b1 * (two R * x * T x (offset + 1)) := CommRing.mul_comm _ _
    rw [hmul, sub_sub_comm]

/-- Main theorem (SLATEC `dcsevl` / `rustjoy::mathm::csevl`):
    For any `n = m + 1 ≥ 1`, if `(b0, _, b2) = csevlState x c 0 (m + 1)`, then
      `b0 - b2 = c 0 * T_0(x) + 2 * Σ_{k=1}^{m} c k * T_k(x)`.
    Over ℝ (dividing by 2):
      `(b0 - b2) / 2 = (c 0 / 2) * T_0(x) + Σ_{k=1}^{m} c k * T_k(x)`. -/
theorem csevl_correct (x : R) (c : Nat → R) (m : Nat) :
    let (b0, _, b2) := csevlState x c 0 (m + 1)
    b0 - b2 = c 0 * T x 0 + two R * chebTail x c 1 m := by
  simp only [csevlState]
  have hinv := clenshaw_invariant x c m 0
  rcases hst : csevlState x c 1 m with ⟨b1, b2, b3⟩
  rw [hst] at hinv
  simp only [T, mul_one] at hinv ⊢
  rw [← hinv, left_distrib_sub]
  have h2xb : two R * x * b1 = two R * (b1 * x) := by
    rw [CommRing.mul_assoc, CommRing.mul_comm x b1]
  have h2b2 : two R * b2 = b2 + b2 := two_mul b2
  rw [h2xb, h2b2, sub_add_comm, CommRing.add_comm (two R * (b1 * x)) (c 0),
      add_sub_assoc, add_sub_assoc]
  congr 1
  rw [CommRing.sub_eq_add_neg, CommRing.sub_eq_add_neg, CommRing.sub_eq_add_neg,
      CommRing.add_assoc]
  congr 1
  have hneg : (-b2 + -b2) + (b2 + b2) = 0 := by
    calc (-b2 + -b2) + (b2 + b2)
        = -b2 + (-b2 + (b2 + b2)) := CommRing.add_assoc _ _ _
      _ = -b2 + ((-b2 + b2) + b2) := by rw [← CommRing.add_assoc (-b2) b2 b2]
      _ = -b2 + (0 + b2) := by rw [neg_add_cancel]
      _ = -b2 + b2 := by rw [zero_add]
      _ = 0 := neg_add_cancel b2
  have hneg2 : ((-b2 + -b2) + (b2 + b2)) + -(b2 + b2) = 0 + -(b2 + b2) := by rw [hneg]
  rw [CommRing.add_assoc, CommRing.add_comm (b2 + b2), neg_add_cancel,
      add_zero, zero_add] at hneg2
  exact hneg2

/-- Single Clenshaw step as in `csevl`: `(b0, b1, _) ↦ (2*x*b0 - b1 + ck, b0, b1)`. -/
def csevlStep (x : R) (ck : R) : R × R × R → R × R × R
  | (b0, b1, _) => (two R * x * b0 - b1 + ck, b0, b1)

private theorem csevlLoop_go_snoc (x : R) :
    ∀ (k : Nat) (c : Nat → R) (st : R × R × R),
      csevlLoop.go x c (k + 1) st =
        csevlStep x (c 0) (csevlLoop.go x (fun j => c (j + 1)) k st)
  | 0, _, (_, _, _) => rfl
  | k + 1, c, (b0, b1, b2) => by
    simp only [csevlLoop.go]
    exact csevlLoop_go_snoc x k c (two R * x * b0 - b1 + c (k + 1), b0, b1)

private theorem csevlLoop_go_eq_state (x : R) :
    ∀ (m : Nat) (c : Nat → R),
      csevlLoop.go x c m (0, 0, 0) = csevlState x c 0 m
  | 0, _ => rfl
  | m + 1, c => by
    rw [csevlLoop_go_snoc, csevlLoop_go_eq_state x m (fun j => c (j + 1))]
    have hshift : ∀ (k o : Nat) (f : Nat → R),
        csevlState x (fun j => f (j + 1)) o k = csevlState x f (o + 1) k := by
      intro k
      induction k with
      | zero => intro _ _; rfl
      | succ k ih =>
        intro o f
        simp only [csevlState, ih (o + 1) f]
    rw [hshift m 0 c]
    simp only [csevlState, csevlStep]

/-- Corollary: the exact imperative forward loop in `src/rustjoy/mathm.rs`
    satisfies `b0 - b2 = c 0 * T_0(x) + 2 * Σ_{k=1}^{m} c k * T_k(x)`. -/
theorem csevlLoop_correct (x : R) (c : Nat → R) (m : Nat) :
    let (b0, _, b2) := csevlLoop x c (m + 1)
    b0 - b2 = c 0 * T x 0 + two R * chebTail x c 1 m := by
  have heq : csevlLoop x c (m + 1) = csevlState x c 0 (m + 1) :=
    csevlLoop_go_eq_state x (m + 1) c
  rw [heq]
  exact csevl_correct x c m

end Clenshaw
