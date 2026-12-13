import NullCone.Core
/-! Negative side: an exact finite-dimensional rational witness that the family of
operator bounds T >= G_i(L) does NOT give the envelope bound T >= max_i G_i (L),
the mechanism behind the failure of the operator inequality tau >= F(ell).
Everything is exact rational arithmetic checked by the kernel. -/
namespace NullCone

/-- Symmetric 2x2 rational matrix [[a,b],[b,c]]. -/
structure Sym2 where
  a : Rat
  b : Rat
  c : Rat

def Sym2.form (m : Sym2) (x y : Rat) : Rat := m.a * (x * x) + 2 * m.b * (x * y) + m.c * (y * y)

/-- Positive semidefinite: nonnegative quadratic form. -/
def Sym2.PSD (m : Sym2) : Prop := ∀ x y, 0 ≤ m.form x y

/-- Operator inequality  m1 <= m2  as PSD of the difference. -/
def Sym2.sub (m n : Sym2) : Sym2 := ⟨m.a - n.a, m.b - n.b, m.c - n.c⟩
def Sym2.le (m n : Sym2) : Prop := (n.sub m).PSD

/-- Diagonal matrix. -/
def diag2 (u v : Rat) : Sym2 := ⟨u, 0, v⟩

/-- Spectral points of ell (eigenvalues 0 and 4), the two tangent bounds
G_1(x) = 1 + x^2/16, G_2(x) = x^2/4 (A_1 = 1, W_1 = 16; A_2 = 0, W_2 = 4). -/
def G1 (x : Rat) : Rat := 1 + x * x / 16
def G2 (x : Rat) : Rat := x * x / 4
def Fenv (x : Rat) : Rat := if G1 x ≤ G2 x then G2 x else G1 x

def l1 : Rat := 0
def l2 : Rat := 4

/-- The witness: tau restricted to the 2-dim block spanned by the two ell-eigenvectors. -/
def T : Sym2 := ⟨2, 7/5, 5⟩

theorem G1vals : G1 l1 = 1 ∧ G1 l2 = 2 := by
  simp only [G1, l1, l2]; grind
theorem G2vals : G2 l1 = 0 ∧ G2 l2 = 4 := by
  simp only [G2, l1, l2]; grind
theorem Fvals : Fenv l1 = 1 ∧ Fenv l2 = 4 := by
  have a := G1vals; have b := G2vals
  constructor
  · have n : ¬ (G1 l1 ≤ G2 l1) := by grind
    simp only [Fenv, n, ↓reduceIte]; exact a.1
  · have n : G1 l2 ≤ G2 l2 := by grind
    simp only [Fenv, n, ↓reduceIte]; exact b.2

/-- T >= G_1(ell) as operators (exact). -/
theorem T_ge_G1 : (diag2 (G1 l1) (G1 l2)).le T := by
  intro x y
  have h := sq_nonneg (x + 7/5 * y)
  have h2 := sq_nonneg y
  have e : (T.sub (diag2 (G1 l1) (G1 l2))).form x y
      = (x + 7/5 * y) * (x + 7/5 * y) + (3 - 49/25) * (y * y) := by
    have a1 : G1 l1 = 1 := G1vals.1
    have a2 : G1 l2 = 2 := G1vals.2
    simp only [Sym2.form, Sym2.sub, diag2, T, a1, a2]; grind
  rw [e]; grind

/-- T >= G_2(ell) as operators (exact). -/
theorem T_ge_G2 : (diag2 (G2 l1) (G2 l2)).le T := by
  intro x y
  have h := sq_nonneg (y + 7/5 * x)
  have h2 := sq_nonneg x
  have e : (T.sub (diag2 (G2 l1) (G2 l2))).form x y
      = (y + 7/5 * x) * (y + 7/5 * x) + (2 - 49/25) * (x * x) := by
    have a1 : G2 l1 = 0 := G2vals.1
    have a2 : G2 l2 = 4 := G2vals.2
    simp only [Sym2.form, Sym2.sub, diag2, T, a1, a2]; grind
  rw [e]; grind

/-- ... but the envelope operator inequality T >= F(ell) is FALSE, with the explicit
witness vector (1, -1): <v, (T - F(ell)) v> = 2 - 14/5 = -4/5 < 0. -/
theorem T_not_ge_F : ¬ (diag2 (Fenv l1) (Fenv l2)).le T := by
  intro h
  have := h 1 (-1)
  have a1 : Fenv l1 = 1 := Fvals.1
  have a2 : Fenv l2 = 4 := Fvals.2
  simp only [Sym2.form, Sym2.sub, diag2, T, a1, a2] at this
  grind

/-- Exact value of the form on the witness vector. -/
theorem witness_value :
    (T.sub (diag2 (Fenv l1) (Fenv l2))).form 1 (-1) = -4/5 := by
  have a1 : Fenv l1 = 1 := Fvals.1
  have a2 : Fenv l2 = 4 := Fvals.2
  simp only [Sym2.form, Sym2.sub, diag2, T, a1, a2]; grind

/-- Necessary condition (the paper's 2x2 obstruction): PSD forces b^2 <= a c. -/
theorem psd_offdiag (m : Sym2) (h : m.PSD) (ha : 0 < m.a) : m.b * m.b ≤ m.a * m.c := by
  have := h m.b (-m.a)
  simp only [Sym2.form] at this
  have e : m.a * (m.b * m.b) + 2 * m.b * (m.b * -m.a) + m.c * (-m.a * -m.a)
      = m.a * (m.a * m.c - m.b * m.b) := by grind
  rw [e] at this
  by_cases hc : m.b * m.b ≤ m.a * m.c
  · exact hc
  · have h3 : m.a * m.c - m.b * m.b < 0 := by grind
    have := Rat.mul_pos ha (show 0 < m.b * m.b - m.a * m.c by grind)
    grind

end NullCone
