# C_88b: Exponent for Bounded Gaps Between Many Primes

## Certified Upper Bound

$$C_{88b} := \limsup_{m \to \infty} \frac{\log H_m}{m} \le \frac{380723573}{100000000} = 3.80723573$$

- **Live record (`teorth/optimizationproblems`, `constants/88b.md`)**: `3.8075` (Stadlmann 2025, Advances in Mathematics 468, Paper No. 110190, arXiv:2309.00425)
- **Strict improvement**: `0.00026427` (also improves the unrounded `omega = 0.01265` bound `3.8073837...` by `> 0.000148`)
- **Verification**: Standalone zero-float pure-stdlib Python 3 script (`verify_c88b.py`), 8/8 planted negative controls rejected, `< 0.05s` runtime.

## Mathematical Summary

Using only the published equidistribution theorems cited in Stadlmann (2025) Section 4:
1. **Type I**: Baker and Irving (2017, arXiv:1505.01815), Lemma 5.
2. **Type I/II**: Stadlmann (2025, arXiv:2309.00425), Proposition 1.
3. **Type III**: Polymath (2014, arXiv:1407.4897), Theorem 2.8(v).
4. **Harman sieve and Maynard-Tao link**: Baker and Weingartner (2014) Lemma 14 and Baker and Irving (2017) Lemma 1 (Stadlmann Lemma 2).

Two refinements are combined:

1. **Pushing `omega` to the sharp `1/79` threshold**:
   Stadlmann (2025) Section 4.1.1 identifies the discontinuity at `omega = 1/79 = 0.0126582278...` (where `1 - 2a = d_3` and `1 - a = c_3` meet in Lemma 20) and selects the rounded value `omega = 0.01265` (`theta = 0.5253`). Choosing the explicit rational `omega = 1/79 - 10^-9` with `delta = 10^-15` satisfies all 25 inequalities in Lemmas 18, 19, 20, 21, and 22 with strict rational margins, raising `theta = 1/2 + 2*omega` to `20749999921 / 39500000000 = 0.525316453696...`.

2. **Exact 4-simplex closure of the 5-prime sieve loss `c_1`**:
   In both Lemma 21 (5 prime factors) and Lemma 22 (4 prime factors, reversed to 5 prime factors via Buchstab), any tuple `(alpha_1, ..., alpha_5)` with a subset sum in `[a, 1 - a]` is handled by Type II equidistribution. For `2/5 < a < 7/17`, avoiding `[a, 1 - a]` for all subsets is equivalent to `alpha_i + alpha_j < a` for all `i != j`. Sorting the 5 exponents maps every discarded tuple into the single 4-simplex:
   $$S_5(a) = \{ x_1 \ge x_2 \ge x_3 \ge x_4 \ge x_5, \ \sum_{i=1}^5 x_i = 1, \ x_1 + x_2 \le a \}$$
   with multiplicity `4` in Lemma 21 and `20` in Lemma 22 (total multiplicity `24`, verified over all `5! = 120` permutations). Exact rational vertex enumeration proves `S_5(a)` has 5 vertices and exact 4-volume `Vol_4(S_5(a)) = (5a - 2)^4 / 17280`. Since `1 / (x_1 x_2 x_3 x_4 x_5) = exp(-sum log x_i)` is convex on the positive orthant, its maximum on `S_5(a)` is attained at the vertex `(a/2, a/2, a/2, a/2, 1 - 2a)`, giving:
   $$c_1 \le 24 \cdot \operatorname{Vol}_4(S_5(a)) \cdot \frac{16}{a^4 (1 - 2a)} = \frac{(5a - 2)^4}{45 \, a^4 (1 - 2a)} \approx 1.7858 \times 10^{-6}.$$
   By Baker-Irving Lemma 1 (Stadlmann Lemma 2), this certifies:
   $$C_{88b} \le \frac{2}{\theta (1 - c_1)} = 3.807235729112\dots < \frac{380723573}{100000000} = 3.80723573.$$

## Verification Command

```bash
python3 -W error verify_c88b.py
```

## Files

- `verify_c88b.py`: Standalone zero-float pure-stdlib Python 3 verifier with AST self-audit and 8 planted negative controls.
- `witness_c88b.json`: Exact integer rational witness parameters.
- `README.md`: Proof and verification summary.
