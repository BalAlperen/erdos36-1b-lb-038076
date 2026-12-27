# A computer-assisted lower bound for the Erdős minimum overlap constant

**Theorem.** Let h : [-1,1] → [0,1] be measurable with ∫h = 1 and let Ω(h) = max over |x| ≤ 2 of C_h(x), C_h(x) = ∫ h(t)(1 − h(t+x)) dt,
where the integrand is 0 unless t and t+x are both in [-1,1]. Then Ω(h) > T with T = 0.38076.

The analytic certificate (sections 1, 2 and 4) is that of E. Ercan, *Extremal functions and an O(N^{1/3} log N) error in Erdős's minimum
overlap problem* (doi 10.5281/zenodo.25618379), Lemma "spectral", Proposition "cert", Lemmas "inertia" and "improve". We repeat the
statements and short proofs in our notation. The **product constraints** of section 3 were added in our earlier certificate for
0.38075 ([Bal2026e] in the table of optimizationproblems). New here: finer grids (240 shifts, 120 frequencies and 97 nodes for λ instead of 160, 80 and 49) and a new
split tree with new multipliers. None of Ercan's programs were run.

## 1. Set-up
Write h(±t) = 1/2 + f(t) ± u(t) for 0 ≤ t ≤ 1. Then ∫_0^1 f = 0 and |f| + |u| ≤ 1/2, so f² + u² ≤ 1/4. Put
p_l = ∫ f cos(πlt/2), q_l = ∫ u sin(πlt/2), D(s) = ∫_s^1 u (all over [0,1]).

**(1)** max{C_h(x), C_h(−x)} = (2−x)/4 − 2 Σ_{l≥1} (p_l² + q_l²) cos(πlx/2) + |D(|1−x|)| for 0 ≤ x ≤ 2.

**(2)** Σ_{l even}(p_l²+q_l²) = Σ_{l odd}(p_l²+q_l²) = ½∫(f²+u²) ≤ 1/8.

*Proof.* Extend f evenly and u oddly to [-1,1] and by 0 outside. The cross terms of f and u in the autocorrelation cancel, so
C_h(±x) = (2−x)/4 − A_f(x) − A_u(x) ∓ D(1−x) with autocorrelations A_f, A_u supported in [-2,2]; their Fourier series of period 4 are
2Σp_l² cos and 2Σq_l² cos. The values at x = 0 and x = 2 give (2). ∎

## 2. The certificate
Let m = 240, n = 120, x_j = 2j/m. Λ_j is the probability density on [0,2] proportional to max{0, 1 − (m/2)|x − x_j|}. Then
∫Λ_j cos(πlx/2) = σ_l cos(πlj/m), σ_l = (sin(πl/2m)/(πl/2m))². Let w_j = ∫(2−x)/4 Λ_j, that is w_j = (m−j)/(2m) for 0 < j < m and
w_0 = (3m−1)/(6m), and D_j = ∫D(|1−x|)Λ_j. Note D_{m−j} = D_j.

Multipliers: κ_j ≥ 0 (0 ≤ j < m), a function λ > 0 on [0,1], s_l ≥ 0 (l ≤ 48). Put c_l = σ_l Σκ_j cos(πlj/m), and let μ_l ≥ 0 depend only on
the parity of l with μ_l ≥ 2c_l for n < l ≤ m and μ_l ≥ 2c_l (l/(2m−l))² for l ≤ n. Let |D_j| ≤ B_j and a_l ≤ 2p_l ≤ b_l (l ≤ 48). Then

**(3)** Ω(h) Σκ_j ≥ Σκ_j w_j − ¼∫λ − (μ_even + μ_odd)/8 + E(f) + Q(u), where

E(f) = ∫λf² + Σ_{l≤n}(μ_l − 2c_l) p_l² + Σ_{l≤48} s_l (2p_l − a_l)(2p_l − b_l),
Q(u) = ∫λu² + Σ_{l≤n}(μ_l − 2c_l) q_l² + Σ_j (κ_j/B_j) D_j².

*Proof.* Integrate (1) against Σκ_jΛ_j and use ∫|D(|1−x|)|Λ_j ≥ |D_j| ≥ D_j²/B_j. For l > m write l = 2mk ± l' with 0 ≤ l' ≤ m; then c_l = c_{l'}(l'/l)²
and l ≥ 2m − l', so 2c_l ≤ μ_l for all l > n (if l' = 0 then c_l = 0). By (2), −2Σ_{l>n} c_l(p_l²+q_l²) ≥ −(μ_even+μ_odd)/8 + Σ_{l≤n} μ_l(p_l²+q_l²).
Finally ∫λ(f²+u²−¼) ≤ 0 and s_l(2p_l − a_l)(2p_l − b_l) ≤ 0. ∎

## 3. Product constraints
On a node with a_l ≤ 2p_l ≤ b_l let α = 1/w, w ≥ max(b_l − c, c − a_l) for some centre c. The following affine functionals of f are nonnegative:
g = 1 ± (2p_l − c)/w (l ≤ 48), and g = 1 ± 2·40·∫_{I} f for each of the 40 intervals I = [i/40, (i+1)/40], because |f| ≤ 1/2.

**Lemma.** For τ_r ≥ 0 and any pairs (g_r, g'_r) of these functionals, (3) remains true if −Σ_r τ_r g_r(f) g'_r(f) is added to E(f).

*Proof.* Each product is nonnegative, so the added term is ≤ 0 and the right side only decreases. ∎

E stays a quadratic polynomial in finitely many linear functionals of f, because g g' = ((g+g')/2)² − ((g−g')/2)². At most 60 pairs are used per node.
(The terms s_l are the special case of the two opposite sides of the same interval.)

## 4. The two finite tests
All forms are q(φ) = ∫λφ² + Σ_i d_i (∫φφ_i)² with d_i ≠ 0. With G_ik = ∫φ_iφ_k/λ and H = diag(1/d_i) + G invertible:

**(4)** q is positive definite on L²(0,1) iff H has exactly as many negative eigenvalues as there are negative d_i; then
max_φ (∫φψ)²/q(φ) = ∫ψ²/λ − η'H^{-1}η, η_i = ∫ψφ_i/λ. On {∫φ = 0} the same holds with G_ik replaced by
G_ik − ∫φ_i/λ ∫φ_k/λ / ∫1/λ (and likewise for ψ).

*Proof.* q(φ) − Σ(1/d_i)(y_i − d_i∫φφ_i)² = ∫λ(φ + Σy_iφ_i/λ)² − y'Hy; compare the numbers of negative squares. The maximiser is
φ = ψ/λ − Σ z_iφ_i/λ with z = H^{-1}η. ∎

**Excluding a node.** If Q > 0 and the minimum of the right side of (3) without Q over ∫f = 0 exceeds TΣκ_j, no h in the node has Ω(h) ≤ T (Q(u) ≥ 0 may be dropped).

**Improving B.** If Ω(h) ≤ T, Q > 0 and V is that minimum, then Q(u) ≤ TΣκ_j − V, hence D_i² ≤ (TΣκ_j − V) max_v D_i(v)²/Q(v), which (4) computes.
Also |D_i − D_j| ≤ |i−j|/m for i, j ≤ m/2: |D(s) − D(s')| ≤ |s − s'|/2, and Λ_i, Λ_j can be coupled with |x − x'| ≤ 2|i−j|/m
(shift one hat onto the other; Λ_0 is the law of |X| for a full hat X centred at 0, and ||X| − (x_i + X)| ≤ x_i for i ≥ 1 because |X| ≤ 2/m ≤ x_i). With smaller B the form Q grows, so the step can be repeated.

## 5. The tree
Root: |2p_l| ≤ ∫|cos(πlt/2)| dt = 2/π; replacing h by 1 − h changes the signs of f and u and keeps Ω, so p_2 ≥ 0 may be assumed; from |D(s)| ≤ (1−s)/2,
|D_i| ≤ max(i/m, 1/(3m)) for 0 ≤ i ≤ m/2. A node is either split at a point of one interval [a_l, b_l], or its B is improved, or it is excluded.
**Larger boxes.** If a box is excluded, so is every box inside it. The multipliers are tied to the box ends through s_l and section 3, so the same multipliers can
give a *weaker* number on a smaller box. For 441 leaves the data therefore contain the larger box for which the multipliers were made; the programs check that it contains
the box of the node (and has B at least as large) and exclude the larger box.

The tree has 19,979 splits, 27,559 improvement steps and 19,980 leaves, all excluded. The smallest margin (minimum − TΣκ)/Σκ over the leaves is positive,
and there are finitely many leaves, so Ω(h) ≥ T + δ with one δ > 0 for all h. This proves the theorem. ∎

## 6. What the programs check
λ is constant on 480 equal cells (interpolated from 97 stored nodes; every program uses its own interpolated values, which is allowed because any λ > 0 is a valid multiplier), so every Gram entry is a finite sum of elementary integrals. Multipliers are stored doubles, clamped to ≥ 0;
μ is raised where needed. All programs walk the tree from the root with their **own** boxes and bounds and check that every point of the root box is covered.

| program | arithmetic | Gram entries | definiteness and value |
|---|---|---|---|
| `ver1.py`, `ver1t.py` (numpy) | float64 with a-priori error bounds | correctly rounded sines (mpmath), `math.fsum`; tent terms by 8-point Gauss quadrature with an explicit error bound | eigenvalue enclosures from residuals; value from a residual bound |
| `main.rs` (Rust, standard library) | intervals, every operation rounded outwards | closed forms with an own interval sine; tent terms by local power series | congruence W H W' ≈ diag(±1) checked in row-sum norm |
| `dd.rs` (Rust, standard library) | double-double (about 32 digits) | tent terms by exact integration by parts | signs of the pivots of a Gaussian elimination; value from the last Schur complement |

`ver1t.py` and `main.rs` use the double above 0.38076 as T, so what they prove is not weaker than the statement for the decimal number.
`dd.rs` does not bound its rounding errors formally (relative 1e-31 per operation). The other two programs
bound every rounding error. Multipliers may be changed by a checker as long as the sign conditions hold, so each program may enlarge λ by a small constant when definiteness is
too close to call.
