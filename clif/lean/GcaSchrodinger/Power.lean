/-
記事「n乗の和を作る規則」：`x^n = 1, z^n = 1, zx = ωxz`（ω は 1 の原始 n 乗根）のもとで
`(ax+bz)^n = a^n + b^n`。記事では証明を省略している。

証明の筋：`BA = qAB` なら `(A+B)^N = ∑ c(i,j) A^i B^j`（i+j = N）と展開でき、
係数 `c(i,j)` は q 二項係数で、`c(i+1,j)(1-q^{i+1}) = c(i,j)(1-q^{i+j+1})` を満たす。
`i+j+1 = n` のとき右辺は 0、`q^{i+1} ≠ 1` なので途中の係数はすべて 0 になる。
-/
import GcaSchrodinger.Algebra

set_option autoImplicit false
open scoped Real
set_option linter.unusedSectionVars false
set_option linter.unusedSimpArgs false

open Finset

namespace GCA.Abstract

variable {K R : Type*} [Field K] [Ring R] [Algebra K R]

/-- 展開の係数（q 二項係数）。`qc q i j` は `A^i B^j` の係数。 -/
def qc (q : K) : ℕ → ℕ → K
  | 0, _ => 1
  | _ + 1, 0 => 1
  | i + 1, j + 1 => q ^ (j + 1) * qc q i (j + 1) + qc q (i + 1) j

@[simp] lemma qc_zero_left (q : K) (j : ℕ) : qc q 0 j = 1 := by
  cases j <;> simp [qc]

@[simp] lemma qc_zero_right (q : K) (i : ℕ) : qc q i 0 = 1 := by
  cases i <;> simp [qc]

lemma qc_succ_succ (q : K) (i j : ℕ) :
    qc q (i + 1) (j + 1) = q ^ (j + 1) * qc q i (j + 1) + qc q (i + 1) j := by
  rw [qc]

lemma qc_succ_left (q : K) (i j : ℕ) :
    qc q (i + 1) j = q ^ j * qc q i j + (if j = 0 then 0 else qc q (i + 1) (j - 1)) := by
  cases j with
  | zero => simp
  | succ j => rw [qc_succ_succ]; simp

/-- 入れ替えの規則の繰り返し：`B^j A = q^j A B^j`。 -/
lemma comm_pow {A B : R} {q : K} (h : B * A = q • (A * B)) (j : ℕ) :
    B ^ j * A = q ^ j • (A * B ^ j) := by
  induction j with
  | zero => simp
  | succ j ih =>
    rw [pow_succ, mul_assoc, h, mul_smul_comm, ← mul_assoc, ih, smul_mul_assoc, smul_smul,
      mul_assoc, ← pow_succ, pow_succ q, mul_comm (q ^ j)]

lemma tail_eq (A B : R) (q : K) (N : ℕ) :
    qc q 0 (N + 1) • (A ^ 0 * B ^ (N + 1)) +
      ∑ p ∈ antidiagonal N,
        (if p.2 = 0 then 0 else qc q (p.1 + 1) (p.2 - 1)) • (A ^ (p.1 + 1) * B ^ p.2)
    = ∑ p ∈ antidiagonal N, qc q p.1 p.2 • (A ^ p.1 * B ^ (p.2 + 1)) := by
  cases N with
  | zero => simp
  | succ M =>
    rw [Finset.Nat.sum_antidiagonal_succ', Finset.Nat.sum_antidiagonal_succ]
    simp

/-- 展開：`BA = qAB` なら `(A+B)^N = ∑_{i+j=N} c(i,j) A^i B^j`。 -/
theorem expand (A B : R) (q : K) (h : B * A = q • (A * B)) (N : ℕ) :
    (A + B) ^ N = ∑ p ∈ antidiagonal N, qc q p.1 p.2 • (A ^ p.1 * B ^ p.2) := by
  induction N with
  | zero => simp
  | succ N ih =>
    have hterm : ∀ p : ℕ × ℕ, (qc q p.1 p.2 • (A ^ p.1 * B ^ p.2)) * (A + B)
        = (qc q p.1 p.2 * q ^ p.2) • (A ^ (p.1 + 1) * B ^ p.2)
          + qc q p.1 p.2 • (A ^ p.1 * B ^ (p.2 + 1)) := by
      intro p
      rw [smul_mul_assoc, mul_add, smul_add]
      congr 1
      · rw [mul_assoc, comm_pow h p.2, mul_smul_comm, ← mul_assoc, ← pow_succ, smul_smul]
      · rw [mul_assoc, ← pow_succ]
    have hsplit : ∀ p : ℕ × ℕ, qc q (p.1 + 1) p.2 • (A ^ (p.1 + 1) * B ^ p.2)
        = (qc q p.1 p.2 * q ^ p.2) • (A ^ (p.1 + 1) * B ^ p.2)
          + (if p.2 = 0 then 0 else qc q (p.1 + 1) (p.2 - 1)) • (A ^ (p.1 + 1) * B ^ p.2) := by
      intro p; rw [← add_smul, qc_succ_left, mul_comm (q ^ p.2)]
    rw [pow_succ, ih, Finset.sum_mul, Finset.sum_congr rfl (fun p _ => hterm p),
      Finset.sum_add_distrib, Finset.Nat.sum_antidiagonal_succ]
    dsimp only
    rw [Finset.sum_congr rfl (fun p _ => hsplit p), Finset.sum_add_distrib, ← tail_eq A B q N]
    abel

/-- `C(i,j)` と対になる関係（`j` を増やす側）。 -/
lemma qc_rel' (q : K) (j : ℕ)
    (hC : ∀ i, qc q (i + 1) j * (1 - q ^ (i + 1)) = qc q i j * (1 - q ^ (i + j + 1))) :
    ∀ i, qc q i (j + 1) * (1 - q ^ (j + 1)) = qc q i j * (1 - q ^ (i + j + 1)) := by
  intro i
  induction i with
  | zero => simp
  | succ i ih =>
    rw [qc_succ_succ]
    linear_combination q ^ (j + 1) * ih - q ^ (j + 1) * hC i

/-- `c(i+1,j)(1-q^{i+1}) = c(i,j)(1-q^{i+j+1})`。 -/
lemma qc_rel (q : K) (j : ℕ) :
    ∀ i, qc q (i + 1) j * (1 - q ^ (i + 1)) = qc q i j * (1 - q ^ (i + j + 1)) := by
  induction j with
  | zero => intro i; simp
  | succ j ih =>
    intro i
    rw [qc_succ_succ]
    linear_combination ih i - qc_rel' q j ih i

/-- `q` が 1 の原始 n 乗根なら、`i+1+j = n`, `j > 0` のとき途中の係数 `c(i+1,j)` は 0。 -/
lemma qc_vanish {q : K} {n : ℕ} (hq : IsPrimitiveRoot q n) (i j : ℕ) (hj : 0 < j)
    (hij : i + 1 + j = n) : qc q (i + 1) j = 0 := by
  have h := qc_rel q j i
  have hn : q ^ (i + j + 1) = 1 := by rw [show i + j + 1 = n by omega]; exact hq.pow_eq_one
  rw [hn, sub_self, mul_zero] at h
  have hne : q ^ (i + 1) ≠ 1 := hq.pow_ne_one_of_pos_of_lt (by omega) (by omega)
  exact (mul_eq_zero.mp h).resolve_right (sub_ne_zero.mpr (Ne.symm hne))

/-- `BA = qAB`、`q` が 1 の原始 n 乗根なら `(A+B)^n = A^n + B^n`。 -/
theorem add_pow_n (A B : R) {q : K} {n : ℕ} (h : B * A = q • (A * B)) (hq : IsPrimitiveRoot q n)
    (hn : 0 < n) : (A + B) ^ n = A ^ n + B ^ n := by
  rw [expand A B q h n, Finset.sum_eq_add (n, 0) (0, n)]
  · simp
  · intro h0; simp only [Prod.mk.injEq] at h0; omega
  · rintro ⟨i, j⟩ hmem ⟨h1, h2⟩
    rw [Finset.mem_antidiagonal] at hmem
    simp only at hmem
    have hi : i ≠ 0 := by rintro rfl; exact h2 (Prod.ext rfl (by simp only at hmem ⊢; omega))
    have hj : j ≠ 0 := by rintro rfl; exact h1 (Prod.ext (by simp only at hmem ⊢; omega) rfl)
    obtain ⟨i', rfl⟩ : ∃ i', i = i' + 1 := ⟨i - 1, by omega⟩
    simp only
    rw [qc_vanish hq i' j (by omega) (by omega), zero_smul]
  · intro h0; simp at h0
  · intro h0; simp at h0

/-- **n 次の一般化クリフォード代数**：`x^n = 1, z^n = 1, zx = ωxz`（ω は 1 の原始 n 乗根）なら
`(ax+bz)^n = a^n + b^n`。 -/
theorem gca_pow_n (x z : R) {ω : K} {n : ℕ} (hn : 0 < n) (hω : IsPrimitiveRoot ω n)
    (hx : x ^ n = 1) (hz : z ^ n = 1) (hzx : z * x = ω • (x * z)) (a b : K) :
    (a • x + b • z) ^ n = algebraMap K R (a ^ n + b ^ n) := by
  have h : (b • z) * (a • x) = ω • ((a • x) * (b • z)) := by
    rw [smul_mul_smul_comm, hzx, smul_smul, smul_mul_smul_comm, smul_smul, mul_comm b a,
      mul_comm ω]
  rw [add_pow_n _ _ h hω hn, smul_pow, smul_pow, hx, hz, map_add, Algebra.algebraMap_eq_smul_one,
    Algebra.algebraMap_eq_smul_one]

end GCA.Abstract

namespace GCA

variable {n : ℕ} [NeZero n]

/-- n 準位系の X, Z で：`(aX + bZ)^n = a^n + b^n`。 -/
theorem XZ_pow_n (a b : ℂ) :
    (a • (X : Module.End ℂ (V n)) + b • Z) ^ n = algebraMap ℂ _ (a ^ n + b ^ n) :=
  GCA.Abstract.gca_pow_n X Z (NeZero.pos n) ω_isPrimitiveRoot X_pow_n Z_pow_n ZX_eq a b

end GCA
