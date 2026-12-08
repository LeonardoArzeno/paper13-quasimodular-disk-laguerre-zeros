/-
# Formas quase-modulares de peso misto no disco de Poincaré — Bloco I (03/12/2026)

Instruções: `costura_adelica/INSTRUCOES_CLAUDE_QUASIMODULAR_DISCO_HIPERBOLICO.md`.

O que este arquivo prova (zero `sorry`, axiomas padrão):

  I.1 Geometria de Cayley (`τ = i(1+w)/(1-w)`):
    * `cayley_inv`             : `(τ - i)/(τ + i) = w` para `w ≠ 1`.
    * `cayley_im`              : `Im τ = (1 - |w|²)/|1 - w|²` (com `normSq`).
    * `cayley_im_pos_iff`      : para `w ≠ 1`, `0 < Im τ ↔ ‖w‖ < 1`.
    * `cayley_S_rotation`      : `-1/τ(w) = τ(-w)` para `w ≠ ±1` (S é a rotação de π em 𝔻).

  I.2 Regras de seleção de paridade angular, na forma discreta (DFT com `N = 2M` amostras
      `θ_j = 2πj/N`, coeficiente `ĉ_m = Σ_j F(θ_j) e^{-imθ_j}`):
    * `fourier_even_of_S_inv`  : se `F(θ+π) = F(θ)`, então `ĉ_m = 0` para todo `m` ímpar.
    * `fourier_odd_of_S_anti`  : se `F(θ+π) = -F(θ)`, então `ĉ_m = 0` para todo `m` par.

  I.3 S-dualidade nos harmônicos ímpares (identidade exata do fator `1 + q²`):
    * `S_duality_Gk`           : `G_k - τ^{-k} G_k^S = (e^{4πiτ} - e^{-4πi/τ}) F_k`
                                  sempre que `F_k^S = τ^k F_k`, `τ ≠ 0`.
    * `S_duality_vanishes_at_i`: `e^{4πi·i} - e^{-4πi/i} = 0`.
    * `S_duality_unit_circle_modulus` : para `‖τ‖ = 1`, `-1/τ = -conj τ` e
                                  `‖e^{4πiτ}‖ = ‖e^{-4πi/τ}‖ = e^{-4π Im τ}`.

  I.4 O fator `1 + q²` não tem zeros em ℍ:
    * `one_plus_q2_ne_zero`    : `Im τ > 0 → 1 + e^{4πiτ} ≠ 0`.
    * `zeros_G_iff_zeros_R`    : para QUALQUER função `R : ℂ → ℂ` e `Im τ > 0`,
                                  `(1 + e^{4πiτ}) R(τ) = 0 ↔ R(τ) = 0`
                                  (em particular para a série concreta `Rq` abaixo).
    * `one_plus_q2_re_pos`     : `Im τ > 0 → 0 < Re(1 + e^{4πiτ})`.
      (A consequência "índice de enrolamento de 1 + q² é 0 em toda curva fechada de ℍ"
       fica no papel: o Lean prova só a positividade da parte real.)
    * `rCoef_prime`            : `r(p) = 0` para todo primo `p` (`r(n) = 5[(n²-n+1)σ₁(n) - σ₃(n)]`).

  I.5 Identidades polinomiais (em qualquer corpo de característica 0; valores pontuais em ℂ):
    * `P6_eq_cubic_E2_shift`   : com `S₁ = (E₂² - E₄)/12`, `S₂ = (E₂³ - 3E₂E₄ + 2E₆)/72`,
                                  `P₆ = -(5/1728)((E₂+u)³ - 3(E₂+u)E₄ + 2E₆)`.
    * `R_pert_quartic_exact`   : `E₂ = E₄ = 1`, `S₁ = S₂ = 0`, `u = λ/f` (`f ≠ 0`) dão a quártica
                                  `R_pert` em `f` do enunciado.
    * `R_transform_f_u`        : se `E₂ = f²(E₂⁰ + u)`, `E₄ = f⁴E₄⁰`, `E₆ = f⁶E₆⁰`, então
                                  `R_poly(E₂,E₄,E₆) = f⁶P₆ + f⁴P₄ + f²P₂ + 11/48` (com `S₁, S₂` de
                                  Ramanujan em `E⁰`). As três leis de transformação são os fatos
                                  clássicos de `E₂, E₄, E₆` sob `SL₂(ℤ)`; aqui entram como hipóteses
                                  sobre números, e o teorema é a identidade algébrica.
                                  A igualdade `R = R_poly(E₂,E₄,E₆)` como séries em `q` NÃO é provada
                                  aqui (é a identidade de Ramanujan/CIO; fica no papel).

  II Laguerre (`L_m^{(-1)}`, `L_m^{(1)}` por fórmulas fechadas):
    * `lagm1_zero`, `lagm1_closed_form` : `L_0^{(-1)} = 1` e, para `m ≥ 1`,
                                  `L_m^{(-1)}(x) = Σ_{j=1}^{m} (-1)^j/j! · C(m-1, j-1) · x^j`.
    * `laguerre_neg1_eq_pos1`  : `L_m^{(-1)}(x) = -(x/m) L_{m-1}^{(1)}(x)` para `m ≥ 1`.
    * `yCayley_mul_one_sub`    : `y = -x·X·(1+X+X²+⋯)` satisfaz `y(1 - X) = -x X`, isto é, `y = -xw/(1-w)`.
    * `coeff_yCayley_pow`      : `[w^m] y^j = (-x)^j C(m-1, j-1)` (`= 0` se `j > m`).
    * `expTrunc_coeff_stable`  : `[w^m] Σ_{j≤N} y^j/j!` não depende de `N ≥ m`
                                  (logo define a composição formal `exp(y)`).
    * `exp_cayley_laguerre_coeff` : `[w^m] exp(-x w/(1-w)) = L_m^{(-1)}(x)`.
      A convergência analítica da expansão de `R(i(1+w)/(1-w))` em `|w| < 1` fica no papel
      e na certificação numérica (Bloco II.2).

COMO COMPILAR:
  a partir de `L:\Todos Desktop\D278 a 288\D296b\D299\chen_theorem\formal`:
    lake env lean C:/Users/Leo/Desktop/rieman/costura_adelica/QuasimodularDiscoHiperbolico.lean
-/
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Complex.Norm
import Mathlib.NumberTheory.ArithmeticFunction.Misc
import Mathlib.NumberTheory.Divisors
import Mathlib.Algebra.Order.Field.Basic
import Mathlib.Topology.Algebra.InfiniteSum.Basic
import Mathlib.RingTheory.PowerSeries.WellKnown
import Mathlib.Tactic

open Complex Finset
open scoped Real

noncomputable section

namespace QuasimodularDiscoHiperbolico

/-! ## I.1 Geometria de Cayley -/

/-- Inversa da transformada de Cayley centrada em `τ = i`: `w ↦ i(1+w)/(1-w)`. -/
def cayleyInv (w : ℂ) : ℂ := I * (1 + w) / (1 - w)

theorem cayley_inv (w : ℂ) (hw : w ≠ 1) :
    (cayleyInv w - I) / (cayleyInv w + I) = w := by
  unfold cayleyInv
  have h1 : (1 - w) ≠ 0 := sub_ne_zero.mpr (Ne.symm hw)
  have h2I : (2 : ℂ) * I ≠ 0 := mul_ne_zero two_ne_zero I_ne_zero
  have hnum : I * (1 + w) / (1 - w) - I = 2 * I * w / (1 - w) := by
    field_simp; ring
  have hden : I * (1 + w) / (1 - w) + I = 2 * I / (1 - w) := by
    field_simp; ring
  rw [hnum, hden, div_div_div_cancel_right₀ h1, mul_div_cancel_left₀ w h2I]

theorem cayley_im (w : ℂ) (hw : w ≠ 1) :
    (cayleyInv w).im = (1 - normSq w) / normSq (1 - w) := by
  unfold cayleyInv
  have h1 : normSq (1 - w) ≠ 0 := by
    rw [Ne, normSq_eq_zero]; exact sub_ne_zero.mpr (Ne.symm hw)
  rw [div_im, ← sub_div]
  congr 1
  simp only [mul_im, mul_re, I_re, I_im, add_re, add_im, one_re, one_im, sub_re, sub_im,
    normSq_apply]
  ring

theorem cayley_im_pos_iff (w : ℂ) (hw : w ≠ 1) :
    0 < (cayleyInv w).im ↔ ‖w‖ < 1 := by
  have h1 : 0 < normSq (1 - w) := normSq_pos.mpr (sub_ne_zero.mpr (Ne.symm hw))
  rw [cayley_im w hw, div_pos_iff_of_pos_right h1, sub_pos, normSq_eq_norm_sq]
  have hn := norm_nonneg w
  constructor
  · intro h; nlinarith
  · intro h; nlinarith

theorem cayley_S_rotation (w : ℂ) (hw1 : w ≠ 1) (hw2 : w ≠ -1) :
    -1 / cayleyInv w = cayleyInv (-w) := by
  unfold cayleyInv
  have h1 : (1 - w) ≠ 0 := sub_ne_zero.mpr (Ne.symm hw1)
  have h2 : (1 + w) ≠ 0 := by
    intro h; apply hw2; linear_combination h
  have h3 : (1 - -w) ≠ 0 := by rwa [sub_neg_eq_add]
  rw [div_div_eq_mul_div, eq_div_iff h3, div_mul_eq_mul_div, div_eq_iff (mul_ne_zero I_ne_zero h2)]
  linear_combination (-(1 - w) * (1 + w)) * I_sq

/-! ## I.2 Regras de seleção de paridade angular (forma discreta) -/

/-- Coeficiente de Fourier discreto com `N = 2M` amostras `θ_j = 2πj/(2M)`. -/
def dftCoeff (F : ℝ → ℂ) (M m : ℕ) : ℂ :=
  ∑ j ∈ range (2 * M),
    F (2 * π * j / (2 * M)) * exp (-(m : ℂ) * ((2 * π * j / (2 * M) : ℝ) : ℂ) * I)

lemma exp_shift_pi (m : ℕ) (θ : ℝ) :
    exp (-(m : ℂ) * ((θ + π : ℝ) : ℂ) * I) = (-1) ^ m * exp (-(m : ℂ) * (θ : ℂ) * I) := by
  have h : -(m : ℂ) * ((θ + π : ℝ) : ℂ) * I
      = -(m : ℂ) * (θ : ℂ) * I + (m : ℂ) * (-((π : ℝ) : ℂ) * I) := by
    push_cast; ring
  have hpi : exp (-((π : ℝ) : ℂ) * I) = -1 := by
    rw [neg_mul, exp_neg, exp_pi_mul_I]; norm_num
  rw [h, exp_add, exp_nat_mul, hpi]; ring

lemma sample_shift (M x : ℕ) (hM : 0 < M) :
    (2 * π * ((M + x : ℕ) : ℝ) / (2 * M) : ℝ) = 2 * π * (x : ℝ) / (2 * M) + π := by
  have hM' : (M : ℝ) ≠ 0 := by exact_mod_cast hM.ne'
  push_cast
  field_simp
  ring

/-- Fórmula de dobra: a segunda metade das amostras é a primeira deslocada de π. -/
lemma dft_fold (F : ℝ → ℂ) (M m : ℕ) (hM : 0 < M) (s : ℂ)
    (hF : ∀ θ, F (θ + π) = s * F θ) :
    dftCoeff F M m = (1 + s * (-1) ^ m) *
      ∑ j ∈ range M, F (2 * π * j / (2 * M)) * exp (-(m : ℂ) * ((2 * π * j / (2 * M) : ℝ) : ℂ) * I) := by
  unfold dftCoeff
  rw [show 2 * M = M + M from two_mul M, sum_range_add, add_mul, one_mul, mul_sum]
  congr 1
  refine sum_congr rfl (fun x _ => ?_)
  rw [sample_shift M x hM, hF, exp_shift_pi]
  ring

theorem fourier_even_of_S_inv (F : ℝ → ℂ) (hF : ∀ θ, F (θ + π) = F θ)
    (M m : ℕ) (hM : 0 < M) (hm : Odd m) : dftCoeff F M m = 0 := by
  rw [dft_fold F M m hM 1 (fun θ => by rw [hF, one_mul]), hm.neg_one_pow]
  ring

theorem fourier_odd_of_S_anti (F : ℝ → ℂ) (hF : ∀ θ, F (θ + π) = -F θ)
    (M m : ℕ) (hM : 0 < M) (hm : Even m) : dftCoeff F M m = 0 := by
  rw [dft_fold F M m hM (-1) (fun θ => by rw [hF, neg_one_mul]), hm.neg_one_pow]
  ring

/-! ## I.3 S-dualidade nos harmônicos ímpares -/

theorem S_duality_Gk (τ : ℂ) (hτ : τ ≠ 0) (k : ℤ) (Fk FkS : ℂ) (hS : FkS = τ ^ k * Fk) :
    (1 + exp (4 * π * I * τ)) * Fk - τ ^ (-k) * ((1 + exp (-4 * π * I / τ)) * FkS)
      = (exp (4 * π * I * τ) - exp (-4 * π * I / τ)) * Fk := by
  subst hS
  have h : τ ^ (-k) * τ ^ k = 1 := by
    rw [zpow_neg]; exact inv_mul_cancel₀ (zpow_ne_zero k hτ)
  linear_combination (-(1 + exp (-4 * π * I / τ)) * Fk) * h

theorem S_duality_vanishes_at_i :
    exp (4 * π * I * I) - exp (-4 * π * I / I) = 0 := by
  have h1 : (4 : ℂ) * π * I * I = -4 * π := by
    rw [mul_assoc, I_mul_I]; ring
  have h2 : (-4 : ℂ) * π * I / I = -4 * π := by
    rw [mul_div_assoc, div_self I_ne_zero, mul_one]
  rw [h1, h2, sub_self]

theorem S_duality_unit_circle_modulus (τ : ℂ) (hτ : ‖τ‖ = 1) :
    -1 / τ = -(starRingEnd ℂ) τ ∧
    ‖exp (4 * π * I * τ)‖ = Real.exp (-4 * π * τ.im) ∧
    ‖exp (-4 * π * I / τ)‖ = Real.exp (-4 * π * τ.im) := by
  have hτ0 : τ ≠ 0 := by
    intro h; rw [h, norm_zero] at hτ; exact zero_ne_one hτ
  have hconj : 1 / τ = (starRingEnd ℂ) τ := by
    have hn : (normSq τ : ℂ) = 1 := by
      rw [normSq_eq_norm_sq, hτ]; norm_num
    rw [div_eq_iff hτ0, mul_comm, mul_conj, hn]
  have hS : -1 / τ = -(starRingEnd ℂ) τ := by
    rw [neg_div, hconj]
  refine ⟨hS, ?_, ?_⟩
  · rw [norm_exp]; congr 1
    simp [mul_re, mul_im]
  · rw [show (-4 : ℂ) * π * I / τ = 4 * π * I * (-1 / τ) by ring, hS, norm_exp]
    congr 1
    simp [mul_re, mul_im]

/-! ## I.4 O fator `1 + q²` em ℍ -/

lemma norm_q2_lt_one (τ : ℂ) (h : 0 < τ.im) : ‖exp (4 * π * I * τ)‖ < 1 := by
  rw [norm_exp]
  have : (4 * π * I * τ).re = -(4 * π * τ.im) := by simp [mul_re, mul_im]
  have hpos : 0 < 4 * π * τ.im := by positivity
  rw [this, ← Real.exp_zero]
  exact Real.exp_lt_exp.mpr (by linarith)

theorem one_plus_q2_ne_zero (τ : ℂ) (h : 0 < τ.im) : 1 + exp (4 * π * I * τ) ≠ 0 := by
  intro h0
  have he : exp (4 * π * I * τ) = -1 := by linear_combination h0
  have := norm_q2_lt_one τ h
  rw [he, norm_neg, norm_one] at this
  exact lt_irrefl _ this

theorem zeros_G_iff_zeros_R (R : ℂ → ℂ) (τ : ℂ) (h : 0 < τ.im) :
    (1 + exp (4 * π * I * τ)) * R τ = 0 ↔ R τ = 0 := by
  rw [mul_eq_zero]
  constructor
  · rintro (h1 | h1)
    · exact absurd h1 (one_plus_q2_ne_zero τ h)
    · exact h1
  · exact Or.inr

theorem one_plus_q2_re_pos (τ : ℂ) (h : 0 < τ.im) : 0 < (1 + exp (4 * π * I * τ)).re := by
  have h1 := norm_q2_lt_one τ h
  have h2 := abs_re_le_norm (exp (4 * π * I * τ))
  rw [add_re, one_re]
  have := neg_abs_le (exp (4 * π * I * τ)).re
  linarith

/-- Coeficientes do detector quase-modular de primos `R(τ) = Σ r(n) qⁿ`. -/
def rCoef (n : ℕ) : ℤ :=
  5 * (((n : ℤ) ^ 2 - n + 1) * (ArithmeticFunction.sigma 1 n : ℤ) - (ArithmeticFunction.sigma 3 n : ℤ))

/-- A série `R(τ) = Σ_{n≥1} r(n) e^{2πinτ}` (como `tsum`). -/
def Rq (τ : ℂ) : ℂ := ∑' n : ℕ, (rCoef n : ℂ) * exp (2 * π * I * n * τ)

theorem zeros_G_iff_zeros_Rq (τ : ℂ) (h : 0 < τ.im) :
    (1 + exp (4 * π * I * τ)) * Rq τ = 0 ↔ Rq τ = 0 :=
  zeros_G_iff_zeros_R Rq τ h

theorem rCoef_prime (p : ℕ) (hp : p.Prime) : rCoef p = 0 := by
  unfold rCoef
  rw [ArithmeticFunction.sigma_apply, ArithmeticFunction.sigma_apply, Nat.Prime.sum_divisors hp,
    Nat.Prime.sum_divisors hp]
  push_cast
  ring

/-! ## I.5 Identidades polinomiais de `P₆, P₄, P₂` -/

section Polinomios

variable {K : Type*} [Field K] [CharZero K]

/-- `P₆(E₂, S₁, S₂; u)`. -/
def P6 (E2 S1 S2 u : K) : K :=
  -5 / 24 * S2 - 5 / 48 * S1 * u - 5 / 576 * E2 * u ^ 2 - 5 / 1728 * u ^ 3

/-- `P₄(E₂, E₄, S₁; u)`. -/
def P4 (E2 E4 S1 u : K) : K :=
  5 / 24 * S1 + 5 / 144 * E2 * u + 5 / 288 * u ^ 2 - E4 / 48

/-- `P₂(E₂; u)`. -/
def P2 (E2 u : K) : K := -5 / 24 * (E2 + u)

/-- `R` como polinômio em `E₂, E₄, E₆` (forma holomorfa da decomposição do Paper 8). -/
def Rpoly (E2 E4 E6 : K) : K :=
  -5 / 1728 * (E2 ^ 3 - 3 * E2 * E4 + 2 * E6) + 5 / 288 * (E2 ^ 2 - E4) - E4 / 48
    - 5 / 24 * E2 + 11 / 48

theorem P6_eq_cubic_E2_shift (E2 E4 E6 S1 S2 u : K)
    (hS1 : S1 = (E2 ^ 2 - E4) / 12) (hS2 : S2 = (E2 ^ 3 - 3 * E2 * E4 + 2 * E6) / 72) :
    P6 E2 S1 S2 u = -5 / 1728 * ((E2 + u) ^ 3 - 3 * (E2 + u) * E4 + 2 * E6) := by
  subst hS1 hS2
  unfold P6
  ring

theorem R_pert_quartic_exact (f lam : K) (hf : f ≠ 0) :
    f ^ 6 * P6 1 0 0 (lam / f) + f ^ 4 * P4 1 1 0 (lam / f) + f ^ 2 * P2 1 (lam / f) + 11 / 48
      = (-1 / 48 - 5 * lam ^ 2 / 576) * f ^ 4 + (5 * lam / 144 - 5 * lam ^ 3 / 1728) * f ^ 3
        + (-5 / 24 + 5 * lam ^ 2 / 288) * f ^ 2 - 5 * lam / 24 * f + 11 / 48 := by
  unfold P6 P4 P2
  field_simp
  ring

theorem R_transform_f_u (E2 E4 E6 E20 E40 E60 f u : K)
    (h2 : E2 = f ^ 2 * (E20 + u)) (h4 : E4 = f ^ 4 * E40) (h6 : E6 = f ^ 6 * E60) :
    Rpoly E2 E4 E6
      = f ^ 6 * P6 E20 ((E20 ^ 2 - E40) / 12) ((E20 ^ 3 - 3 * E20 * E40 + 2 * E60) / 72) u
        + f ^ 4 * P4 E20 E40 ((E20 ^ 2 - E40) / 12) u + f ^ 2 * P2 E20 u + 11 / 48 := by
  subst h2 h4 h6
  unfold Rpoly P6 P4 P2
  ring

end Polinomios

/-! ## II Polinômios de Laguerre e a série geradora `exp(-x w/(1-w))` -/

section Laguerre

open PowerSeries


/-- `b m j = C(m-1, j-1)` para `j ≥ 1`, `b 0 0 = 1`, `b (m+1) 0 = 0`. -/
def b : ℕ → ℕ → ℕ
  | 0, 0 => 1
  | 0, _ + 1 => 0
  | _ + 1, 0 => 0
  | m + 1, j + 1 => Nat.choose m j

/-- `L_m^{(-1)}(x) = Σ_{j=0}^{m} (-x)^j / j! · b(m, j)`. -/
noncomputable def lagm1 (m : ℕ) (x : ℝ) : ℝ :=
  ∑ j ∈ range (m + 1), (-x) ^ j / (j.factorial : ℝ) * (b m j : ℝ)

/-- `L_m^{(1)}(x) = Σ_{j=0}^{m} (-1)^j C(m+1, m-j) x^j / j!`. -/
noncomputable def lag1 (m : ℕ) (x : ℝ) : ℝ :=
  ∑ j ∈ range (m + 1), (-1) ^ j * (Nat.choose (m + 1) (m - j) : ℝ) * x ^ j / (j.factorial : ℝ)

lemma b_zero_right (m : ℕ) (hm : 0 < m) : b m 0 = 0 := by
  cases m with
  | zero => omega
  | succ n => rfl

lemma b_eq_zero_of_lt (m j : ℕ) (h : m < j) : b m j = 0 := by
  cases m with
  | zero => cases j with
    | zero => omega
    | succ j => rfl
  | succ n => cases j with
    | zero => omega
    | succ j => exact Nat.choose_eq_zero_of_lt (by omega)

/-- Forma fechada do enunciado: para `m = n + 1`,
`L_m^{(-1)}(x) = Σ_{j=1}^{m} (-1)^j/j! · C(m-1, j-1) · x^j` (reindexado `j ↦ j+1`). -/
theorem lagm1_closed_form (n : ℕ) (x : ℝ) :
    lagm1 (n + 1) x = ∑ j ∈ range (n + 1),
      (-1) ^ (j + 1) / ((j + 1).factorial : ℝ) * (Nat.choose n j : ℝ) * x ^ (j + 1) := by
  unfold lagm1
  rw [sum_range_succ', b_zero_right (n + 1) (by omega), Nat.cast_zero, mul_zero, add_zero]
  refine sum_congr rfl (fun j _ => ?_)
  have hb : b (n + 1) (j + 1) = Nat.choose n j := rfl
  rw [hb, neg_pow]
  ring

theorem lagm1_zero (x : ℝ) : lagm1 0 x = 1 := by
  simp [lagm1, b]

theorem laguerre_neg1_eq_pos1 (m : ℕ) (hm : 1 ≤ m) (x : ℝ) :
    lagm1 m x = -(x / m) * lag1 (m - 1) x := by
  obtain ⟨n, rfl⟩ : ∃ n, m = n + 1 := ⟨m - 1, by omega⟩
  simp only [Nat.add_sub_cancel]
  unfold lagm1 lag1
  rw [sum_range_succ', b_zero_right (n + 1) (by omega), Nat.cast_zero, mul_zero, add_zero,
    mul_sum]
  refine sum_congr rfl (fun j hj => ?_)
  have hjn : j ≤ n := Nat.lt_succ_iff.mp (mem_range.mp hj)
  have hsym : Nat.choose (n + 1) (n - j) = Nat.choose (n + 1) (j + 1) := by
    have := Nat.choose_symm (n := n + 1) (k := j + 1) (by omega)
    rw [← this]; congr 1; omega
  have hc : ((n + 1 : ℕ) : ℝ) * (Nat.choose n j : ℝ) = (Nat.choose (n + 1) (j + 1) : ℝ) * (j + 1) := by
    exact_mod_cast Nat.add_one_mul_choose_eq n j
  have hb : b (n + 1) (j + 1) = Nat.choose n j := rfl
  rw [hb, hsym, Nat.factorial_succ]
  have hf : (j.factorial : ℝ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero j
  have hn : ((n + 1 : ℕ) : ℝ) ≠ 0 := by positivity
  push_cast at hc hn ⊢
  field_simp
  rw [pow_succ, neg_pow, neg_pow]
  linear_combination (-(x * x ^ j) * (-1) ^ j) * hc

/-! ### A série geradora `exp(-x w/(1-w))` como composição formal -/

/-- `y(w) = -x · w · (1 + w + w² + ⋯) = -x w/(1-w)` em `ℝ⟦X⟧`. -/
noncomputable def yCayley (x : ℝ) : ℝ⟦X⟧ := C (-x) * X * PowerSeries.mk 1

/-- `mk 1 = (1 - X)⁻¹`, logo `y · (1 - X) = -x X`. -/
theorem yCayley_mul_one_sub (x : ℝ) : yCayley x * (1 - X) = C (-x) * X := by
  unfold yCayley
  rw [mul_assoc, mk_one_mul_one_sub_eq_one, mul_one]

/-- Coeficiente `m` de `y^j`: `(-x)^j · C(m-1, j-1)` (com a convenção `b`). -/
theorem coeff_yCayley_pow (x : ℝ) (m j : ℕ) :
    coeff m (yCayley x ^ j) = (-x) ^ j * (b m j : ℝ) := by
  have hy : yCayley x ^ j = C ((-x) ^ j) * (X ^ j * (PowerSeries.mk 1) ^ j) := by
    unfold yCayley; rw [mul_pow, mul_pow, map_pow]; ring
  rw [hy, coeff_C_mul, coeff_X_pow_mul']
  cases j with
  | zero =>
    cases m with
    | zero => simp [b]
    | succ m => simp [b]
  | succ d =>
    rw [mk_one_pow_eq_mk_choose_add]
    split_ifs with h
    · rw [PowerSeries.coeff_mk]
      obtain ⟨k, rfl⟩ : ∃ k, m = k + 1 := ⟨m - 1, by omega⟩
      have hb : b (k + 1) (d + 1) = Nat.choose k d := rfl
      rw [hb]
      congr 2
      congr 1
      omega
    · rw [b_eq_zero_of_lt m (d + 1) (by omega)]
      simp

/-- `exp(y)` truncada na ordem `N`: `Σ_{j=0}^{N} y^j/j!`. -/
noncomputable def expTrunc (x : ℝ) (N : ℕ) : ℝ⟦X⟧ :=
  ∑ j ∈ range (N + 1), C (1 / (j.factorial : ℝ)) * yCayley x ^ j

/-- A truncação é estável: para `N ≥ m`, o coeficiente `m` de `Σ_{j≤N} y^j/j!` não depende de `N`
(porque `y ∈ (X)`), logo define o coeficiente `m` da composição formal `exp(-x w/(1-w))`. -/
theorem expTrunc_coeff_stable (x : ℝ) (m N : ℕ) (hN : m ≤ N) :
    coeff m (expTrunc x N) = coeff m (expTrunc x m) := by
  unfold expTrunc
  simp only [map_sum, coeff_C_mul, coeff_yCayley_pow]
  rw [← sum_range_add_sum_Ico _ (show m + 1 ≤ N + 1 by omega)]
  have : ∑ j ∈ Ico (m + 1) (N + 1), 1 / (j.factorial : ℝ) * ((-x) ^ j * (b m j : ℝ)) = 0 := by
    refine sum_eq_zero (fun j hj => ?_)
    rw [b_eq_zero_of_lt m j (by simp at hj; omega)]
    simp
  rw [this, add_zero]

/-- Coeficiente de `w^m` em `exp(-x w/(1-w))` (composição formal) é `L_m^{(-1)}(x)`. -/
theorem exp_cayley_laguerre_coeff (x : ℝ) (m : ℕ) :
    coeff m (expTrunc x m) = lagm1 m x := by
  unfold expTrunc lagm1
  simp only [map_sum, coeff_C_mul, coeff_yCayley_pow]
  refine sum_congr rfl (fun j _ => ?_)
  ring

end Laguerre

end QuasimodularDiscoHiperbolico

/-! ## Auditoria de axiomas -/
#print axioms QuasimodularDiscoHiperbolico.cayley_inv
#print axioms QuasimodularDiscoHiperbolico.cayley_im
#print axioms QuasimodularDiscoHiperbolico.cayley_im_pos_iff
#print axioms QuasimodularDiscoHiperbolico.cayley_S_rotation
#print axioms QuasimodularDiscoHiperbolico.fourier_even_of_S_inv
#print axioms QuasimodularDiscoHiperbolico.fourier_odd_of_S_anti
#print axioms QuasimodularDiscoHiperbolico.S_duality_Gk
#print axioms QuasimodularDiscoHiperbolico.S_duality_vanishes_at_i
#print axioms QuasimodularDiscoHiperbolico.S_duality_unit_circle_modulus
#print axioms QuasimodularDiscoHiperbolico.one_plus_q2_ne_zero
#print axioms QuasimodularDiscoHiperbolico.zeros_G_iff_zeros_R
#print axioms QuasimodularDiscoHiperbolico.zeros_G_iff_zeros_Rq
#print axioms QuasimodularDiscoHiperbolico.one_plus_q2_re_pos
#print axioms QuasimodularDiscoHiperbolico.rCoef_prime
#print axioms QuasimodularDiscoHiperbolico.P6_eq_cubic_E2_shift
#print axioms QuasimodularDiscoHiperbolico.R_pert_quartic_exact
#print axioms QuasimodularDiscoHiperbolico.R_transform_f_u
#print axioms QuasimodularDiscoHiperbolico.lagm1_zero
#print axioms QuasimodularDiscoHiperbolico.lagm1_closed_form
#print axioms QuasimodularDiscoHiperbolico.laguerre_neg1_eq_pos1
#print axioms QuasimodularDiscoHiperbolico.yCayley_mul_one_sub
#print axioms QuasimodularDiscoHiperbolico.coeff_yCayley_pow
#print axioms QuasimodularDiscoHiperbolico.expTrunc_coeff_stable
#print axioms QuasimodularDiscoHiperbolico.exp_cayley_laguerre_coeff
