import Std
/- Finite comparisons in the paper. One list entry per observation.
   Predictions on sorted inputs are encoded by a cut (true) or a tie
   (false) at each strictly increasing boundary. -/
namespace Marks

def loss (actual predicted : Ordering) : Nat :=
  if actual == .eq || actual == predicted then 0 else
  if predicted == .eq then 1 else 2

theorem tied_input (a b x : Nat) (f : Nat → Nat) :
    loss (compare a b) (compare (f x) (f x)) =
      if a = b then 0 else 1 := by
  simp [loss]

def total : List (Nat × Nat) → Nat
  | [] => 0
  | (a,b) :: rest =>
    (rest.map fun (c,d) => loss (compare a c) (compare b d)).sum + total rest

-- Every deterministic rule must leave equal inputs tied.
def forced : List (Nat × Nat) → Nat
  | [] => 0
  | (a,b) :: rest =>
    (rest.map fun (c,d) => if b = d ∧ a ≠ c then 1 else 0).sum + forced rest

def predict (f : Nat → Nat) (p : Nat × Nat) := (p.1, f p.2)

theorem unavoidable (f : Nat → Nat) (xs : List (Nat × Nat)) :
    forced xs ≤ total (xs.map (predict f)) := by
  induction xs with
  | nil => exact Nat.le_refl 0
  | cons p ps ih =>
    obtain ⟨a,b⟩ := p
    simp only [forced, List.map_cons, predict, total]
    apply Nat.add_le_add _ ih
    clear ih
    induction ps with
    | nil => exact Nat.le_refl 0
    | cons q qs iq =>
      obtain ⟨c,d⟩ := q
      simp only [List.map_cons, List.sum_cons, predict]
      apply Nat.add_le_add _ iq
      by_cases h : b = d
      · subst d
        by_cases e : a = c <;> simp [loss, e]
      · simp [h]

def marks := List.range 10 |>.map (· + 1)
def result := marks.map fun i => if i < 8 then 0 else 1
def changed := [0,0,0,0,0,0,1,0,1,1]

-- Equal adjacent inputs are already grouped, so one bit per gap suffices.
def extend (r : Nat) : List Bool → List Nat
  | [] => [r]
  | b :: bs => r :: extend (if b then r+1 else r) bs

def masks : Nat → List (List Bool)
  | 0 => [[]]
  | n+1 => (masks n).flatMap fun m => [false :: m, true :: m]

def costs (ys : List Nat) :=
  (masks 9).map fun bs => total (ys.zip (extend 0 bs))

theorem baselines :
    total (result.zip (List.replicate 10 0)) = 21 ∧
    total (marks.zip (List.replicate 10 0)) = 45 ∧
    total (changed.zip (List.replicate 10 0)) = 21 := by decide

theorem perfect : total (result.zip result) = 0 := by decide

-- A binary predictor permits just two weak orders.
theorem reverse (a b : Nat) (h : a ≤ b) :
    total (marks.zip (result.map fun r => if r = 0 then a else b)) ≥ 24 := by
  rcases Nat.eq_or_lt_of_le h with hab | hab
  · subst b
    simp [marks, result, List.range_succ, total, loss]
  · simp [marks, result, List.range_succ, total, loss, Nat.compare_eq_ite_lt, hab]

theorem attained : total (marks.zip result) = 24 := by decide

theorem changed_minimum :
    (costs changed).length = 512 ∧
    (costs changed).min? = some 1 := by native_decide
end Marks
