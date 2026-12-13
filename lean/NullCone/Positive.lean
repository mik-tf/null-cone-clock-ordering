import NullCone.Core
/-! Positive side: the exact algebraic steps of Lemma 1, Theorem 1 and Corollary 3
(finite spectral model, rational arithmetic, no analysis). -/
namespace NullCone

/-- A spectral atom: probability weight p >= 0 at spectral value a. -/
structure Atom where
  p : Rat
  a : Rat
  pnn : 0 ≤ p

def eP : List Atom → Rat
  | [] => 0
  | t :: l => t.p + eP l
def eA : List Atom → Rat
  | [] => 0
  | t :: l => t.p * t.a + eA l
def eA2 : List Atom → Rat
  | [] => 0
  | t :: l => t.p * (t.a * t.a) + eA2 l
def eG (g : Rat → Rat) : List Atom → Rat
  | [] => 0
  | t :: l => t.p * g t.a + eG g l
def eDev (m : Rat) : List Atom → Rat
  | [] => 0
  | t :: l => t.p * ((t.a - m) * (t.a - m)) + eDev m l

/-- Lemma 1 (tangent inequality), spectral form: if g lies above its tangent at c,
then <g(A)> >= g(c) (1 + <A> - c) in every probability state. -/
theorem tangent_expect (g : Rat → Rat) (c : Rat)
    (hg : ∀ a, g c * (1 + a - c) ≤ g a) :
    ∀ l : List Atom, eP l = 1 → g c * (1 + eA l - c) ≤ eG g l
  | [] , h => by simp only [eP] at h; grind
  | t :: l, h => by
    have key := hg t.a
    have h1 := Rat.mul_le_mul_of_nonneg_left key t.pnn
    have hp : eP l = 1 - t.p := by simp only [eP] at h; grind
    have hp' : 0 ≤ eP l := by
      have : ∀ l : List Atom, 0 ≤ eP l := by
        intro l; induction l with
        | nil => simp only [eP]; grind
        | cons t l ih => simp only [eP]; have := t.pnn; grind
      exact this l
    -- generalised tangent without normalisation
    have gen : ∀ l : List Atom,
        g c * (eP l + eA l - c * eP l) ≤ eG g l := by
      intro l
      induction l with
      | nil => simp only [eP, eA, eG]; grind
      | cons t l ih =>
        have h1 := Rat.mul_le_mul_of_nonneg_left (hg t.a) t.pnn
        simp only [eP, eA, eG]
        grind
    have := gen (t :: l)
    simp only [eP] at h
    simp only [eA, eG] at *
    have e : g c * ((t.p + eP l) + (t.p * t.a + eA l) - c * (t.p + eP l))
        = g c * (1 + (t.p * t.a + eA l) - c) := by rw [h]; grind
    grind

/-- Variance is nonnegative: <A>^2 <= <A^2> in a probability state. -/
theorem mean_sq_le : ∀ l : List Atom, eP l = 1 → eA l * eA l ≤ eA2 l := by
  intro l h
  have dev : ∀ m, ∀ l : List Atom, eDev m l = eA2 l - 2 * m * eA l + m * m * eP l := by
    intro m l
    induction l with
    | nil => simp only [eDev, eA2, eA, eP]; grind
    | cons t l ih => simp only [eDev, eA2, eA, eP]; grind
  have nn : ∀ m, ∀ l : List Atom, 0 ≤ eDev m l := by
    intro m l
    induction l with
    | nil => simp only [eDev]; grind
    | cons t l ih =>
      have := Rat.mul_nonneg t.pnn (sq_nonneg (t.a - m))
      simp only [eDev]; grind
  have h1 := dev (eA l) l
  have h2 := nn (eA l) l
  rw [h] at h1
  grind

/-- Theorem 1 / Corollary 3 algebra.  Hypotheses: the tangent+Cauchy-Schwarz
inequalities have produced  T >= A + sum w_k d_k^2  (d_k = ||Delta_k psi||), and
the length expectation satisfies 0 <= L <= sum d_k.  Conclusion: W (T - A) >= L^2
where W = sum 1/w_k, i.e. T >= A + L^2 / W = G_c(L). -/
theorem clock_expectation_bound (cells : List Cell) (T A L : Rat)
    (hT : A + sumQ cells ≤ T) (hL0 : 0 ≤ L) (hL : L ≤ sumX cells) :
    L * L ≤ sumR cells * (T - A) := by
  have cs := weighted_cs cells
  have hR : 0 ≤ sumR cells := by
    have : ∀ l : List Cell, 0 ≤ sumR l := by
      intro l; induction l with
      | nil => simp only [sumR]; grind
      | cons t l ih => simp only [sumR]; have := t.rpos; grind
    exact this cells
  have h1 : L * L ≤ sumX cells * sumX cells := by
    have := Rat.mul_le_mul_of_nonneg_left hL hL0
    have := Rat.mul_le_mul_of_nonneg_left hL (Rat.le_trans hL0 hL)
    grind
  have h2 := Rat.mul_le_mul_of_nonneg_left (show sumQ cells ≤ T - A by grind) hR
  grind

end NullCone
