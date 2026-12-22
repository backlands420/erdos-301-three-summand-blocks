# Erdős Problem #301: combining the three-summand inequality with divisor blocks

**Claim (partial result, conditional on one unrefereed ingredient).**
Let f(N) be the largest size of A ⊆ {1, …, N} with no solution of
1/a = 1/b₁ + … + 1/b_k, k ≥ 2, with a, b₁, …, b_k distinct elements of A. Then

```
limsup f(N)/N  ≤  25008715441/33759651744  ≈  0.740787,
```

which is below 179/240 ≈ 0.745833, the best upper bound we know of.

The bound uses the interval inequality (1) of Cinna Davis and OpenAI Codex
([proof.md, Section 1](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-301-density/ordinary/proof.md),
12 December 2026), which gives 179/240 on its own. That inequality has had author checks only, so **this bound is
only as good as their inequality (1)**. Everything else here is elementary and is checked by a computer
certificate in exact rational arithmetic.

## The two ingredients

1. **Davis's interval inequality** (taken as given). Pass to a subsequence along which all the limiting densities
   F(I, B) = lim (1/N)·#{n ∈ A : n/N ∈ I, n satisfies B} exist (I an interval in (0,1], B a condition on finitely
   many prime valuations, tested on n itself). Then
   `F(I, B) + F(I/3, B) ≤ |I|·ν(B)`, where ν is the product law of prime valuations.
   We use it for B_d below, which is defined by valuations modulo fixed integers and so needs infinitely many
   divisibility tests. This is a small extension of (1) as stated: approximate B_d by B_d ∩ {v_p < K for p | M};
   the integers in I·N with some v_p ≥ K number at most |I|·N·Σ_p p^(-K) + O(1), so (1) passes to B_d as K → ∞.

2. **Divisor blocks** (Della Pietra, van Doorn). Fix M. Every n is uniquely m·d with d | M and v_p(m) a multiple of
   e_p + 1 for every p^e_p ∥ M. The bases m have density δ_M = M/σ(M). For a fixed m, the set
   {d : md ∈ A} is itself free of the forbidden relations, because scaling preserves them.

## The combination

Let B_d = {n : v_p(n) ≡ v_p(d) mod (e_p + 1) for all p | M}, so ν(B_d) = δ_M/d and n ∈ B_d exactly when its
block divisor is d. Write the base as m = sN with s = 3^(-j)·s₀, s₀ ∈ (1/3, 1], j ≥ 0, and t = 1/s₀ ∈ [1, 3).
Split [1, 3) into cells [a, b) at every point d/3^k; on a cell, divisor d is present at level j exactly when
d ≤ 3^j·a, so each n ≤ N is counted once. For a cell and level j let

```
X_{j,d} = F(d·3^(-j)·(1/b, 1/a], B_d) / (δ_M · 3^(-j) · (1/a − 1/b))  ∈ [0, 1].
```

* Davis's inequality with I = d·3^(-j)(1/b, 1/a] gives `X_{j,d} + X_{j+1,d}/3 ≤ 1` (the same divisor d one level down).
* Averaging the block condition over bases with m/N in 3^(-j)(1/b, 1/a] gives, for every relation
  1/d₀ = 1/d₁ + … + 1/d_k among distinct divisors present at level j, `X_{j,d₀} + … + X_{j,d_k} ≤ k`.
* The density of A is at most `δ_M · Σ_cells (1/a − 1/b) · Σ_j 3^(-j) Σ_d X_{j,d}`.

So each cell gives a finite linear program. We keep levels j < J; levels j ≥ J are bounded with X ≤ 1, which adds
δ_M·|D(M)|·3^(-J). Each linear program is bounded by weak duality: for nonnegative multipliers y,
value ≤ Σ yᵢbᵢ + Σ_v max(0, c_v − (Aᵀy)_v), valid since 0 ≤ X ≤ 1.

With M = 720, relations with k = 2 and 3 only, and J = 9, the certificate gives the constant above.
With M = 60 it already gives 1044979/1403325 ≈ 0.744645 < 179/240.

## How to check

```
python3 check_cert.py cert_M720_K3.json
```

`check_cert.py` uses only Python's `fractions`. It rebuilds the variables of each cell, checks that the cells
tile [1, 3) with no cut point inside, checks every relation 1/d₀ = Σ 1/dᵢ exactly with distinct divisors, checks
y ≥ 0, recomputes δ_M against Della Pietra's product formula and adds the tail. The certificate was produced by
`gen_cert.py` (a small dense simplex with cutting planes, in floating point; only its rounded rational multipliers
are used). `cert_M60_K3.json` is a smaller example. `lp.py` and `lp2.py` are the exploratory floating-point solvers; their printed values are not certified.

## What this does not do

It does not touch the lower bound (Della Pietra's (1/2 + ε)N). The gain over 179/240 is about 0.005, and it rests on
Davis's inequality (1), which nobody else has refereed as far as we know. Nothing is formalised in Lean.

## Credits and tools

Divisor-block method: D. Della Pietra (2026), credited by him and others to W. van Doorn. Interval inequality and
179/240: C. Davis with OpenAI Codex (2026). The combination, the linear programs and the certificate were made with
Claude (Anthropic), an AI model, for backlands420; reviewed by a separate Claude instance asked to refute it, which wrote its own exact checker, got the same fraction and found no error (verdict: correct, conditional on (1)).
