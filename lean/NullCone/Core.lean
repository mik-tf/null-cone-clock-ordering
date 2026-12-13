/-! Null-cone clock bound: core algebra over Rat, zero Mathlib. -/
namespace NullCone

theorem sq_nonneg (x : Rat) : 0 ≤ x * x := by
  rcases Rat.le_total (a := 0) (b := x) with h | h
  · exact Rat.mul_nonneg h h
  · have h' : 0 ≤ -x := by grind
    have := Rat.mul_nonneg h' h'
    grind

/-- A cell: r = 1/w, weight w, value x. -/
structure Cell where
  r : Rat
  w : Rat
  x : Rat
  rpos : 0 < r
  rw : r * w = 1

def sumR : List Cell → Rat
  | [] => 0
  | c :: l => c.r + sumR l
def sumX : List Cell → Rat
  | [] => 0
  | c :: l => c.x + sumX l
def sumQ : List Cell → Rat
  | [] => 0
  | c :: l => c.w * (c.x * c.x) + sumQ l

/-- Cross terms of one cell against a list. -/
def cross (t : Cell) : List Cell → Rat
  | [] => 0
  | u :: l => (t.r * u.r) * ((t.w * t.x - u.w * u.x) * (t.w * t.x - u.w * u.x)) + cross t l
/-- Sum over pairs j<k. -/
def pairs : List Cell → Rat
  | [] => 0
  | t :: l => cross t l + pairs l

theorem cross_nonneg (t : Cell) : ∀ l, 0 ≤ cross t l
  | [] => by simp only [cross]; grind
  | u :: l => by
    have h0 : 0 < t.r * u.r := Rat.mul_pos t.rpos u.rpos
    have h1 := Rat.mul_nonneg (Rat.le_of_lt h0)
      (sq_nonneg (t.w * t.x - u.w * u.x))
    have := cross_nonneg t l
    simp only [cross]; grind

theorem pairs_nonneg : ∀ l, 0 ≤ pairs l
  | [] => by simp only [pairs]; grind
  | t :: l => by
    have := cross_nonneg t l
    have := pairs_nonneg l
    simp only [pairs]; grind

theorem cross_id (t : Cell) : ∀ l : List Cell,
    t.r * sumQ l + sumR l * (t.w * (t.x * t.x)) - 2 * t.x * sumX l = cross t l
  | [] => by simp only [sumQ, sumR, sumX, cross]; grind
  | u :: l => by
    have ih := cross_id t l
    have h1 := t.rw
    have h2 := u.rw
    simp only [sumQ, sumR, sumX, cross]
    grind

/-- Lagrange-type identity (weighted Cauchy-Schwarz defect). -/
theorem cs_identity : ∀ l : List Cell,
    sumR l * sumQ l - sumX l * sumX l = pairs l
  | [] => by simp only [sumQ, sumR, sumX, pairs]; grind
  | t :: l => by
    have ih := cs_identity l
    have h := cross_id t l
    have h1 := t.rw
    simp only [sumQ, sumR, sumX, pairs]
    grind

/-- Weighted Cauchy-Schwarz: (sum x)^2 <= (sum 1/w)(sum w x^2). -/
theorem weighted_cs (l : List Cell) : sumX l * sumX l ≤ sumR l * sumQ l := by
  have := cs_identity l; have := pairs_nonneg l; grind

end NullCone
