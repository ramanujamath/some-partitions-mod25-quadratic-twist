# A quadratic-twist congruence and a mod-25 lift for SOME(n)

Anonymous

SOME(n) is the sum of the odd parts minus the sum of the even parts over all partitions of n.
Andrews and Dastidar proved SOME(5n+2) ≡ SOME(5n+4) ≡ 0 (mod 5). This paper proves

- **Theorem 1.1.** SOME(25n+2) ≡ 0 (mod 25).
- **Theorem 1.2.** F₊ ≡ F₋ ⊗ χ₅ (mod 25), where F± = A(Δ(τ) ± 64Δ(2τ)) ∈ S₁₄(Γ₀(2)),
  A = 2E₂(2τ) − E₂(τ) and χ₅ = (·/5). The proof uses n¹⁰ ≡ χ₅(n) (mod 25), so Θ¹⁰ acts as the
  twist modulo 25, and reduces Θ¹⁰F₋ ≡ F₊ to the identity T¹⁰(P₀) = A³ in (ℤ/25ℤ)[A, X, Y].
- **Theorem 1.3.** c(10n+2) ≡ c(10n+4) ≡ 0 (mod 25), where Σ c(n)qⁿ = A/(q²;q²)∞ (Wang–Yang).
- **Theorem 1.4.** No residue r ≡ 2 (mod 25) gives SOME(125n+r) ≡ 0 (mod 125) for all n.

The link is the identity 12·SOME(n) = c(2n) − (12n+1)p(n).

## Contents
- `paper/some_mod25_twist.tex`, `.pdf`: the manuscript (8 pages).
- `paper/original_draft.pdf`: the earlier 10-page draft.
- `verification/verify.py`: exact-arithmetic checks of every computational step: the level-2
  identities, the reduced differential system, the ten iterates T^j(P₀), Theorems 1.2–1.4 and the
  bridge identity on initial q-segments. Requires `sympy`. Run `python3 verify.py [N]`
  (default N = 1500 coefficients; about 6 s).
