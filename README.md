# C_1b > 0.38076: computer-assisted lower bound for the Erdős minimum overlap constant

Candidate lower bound for the Erdős minimum overlap constant (Erdős Problem #36, constant 1b of
[optimizationproblems](https://teorth.github.io/optimizationproblems/constants/1b.html)): for every measurable
h : [-1,1] → [0,1] with integral 1, the maximum over all real x of ∫ h(t)(1 − h(t+x)) dt is larger than **0.38076**.
No evenness is assumed. The previous value in the table is 0.38075 ([Bal2026e], our own).

**Credit.** The analytic method is that of Eren Ercan, *Extremal functions and an O(N^(1/3) log N) error in Erdős's minimum overlap
problem*, [doi 10.5281/zenodo.25618379](https://doi.org/10.5281/zenodo.25618379): the lifted certificate with two quadratic forms (even and odd part), the inertia test,
the improvement step for the odd part, and a tree over the cosine moments. Our earlier certificate for 0.38075
([erdos36-1b-lb-038075](https://github.com/BalAlperen/erdos36-1b-lb-038075)) added **product constraints** (products of two nonnegative affine functionals of the even part, PROOF.md section 3).
What is new here: finer grids (240 shifts, 120 frequencies, 97 nodes for λ; before 160, 80 and 49), and a new tree with new multipliers. The checkers are those of the earlier certificate, adapted to these sizes.
None of Ercan's programs were run and none of that data is used.

Status: **candidate, unrefereed.** It was checked only with this repository's own AI-written programs, run by the submission's AI agent. Nobody else has replayed it. Independent
replay is welcome.

## Contents

| | |
|---|---|
| `PROOF.md` | statement and proof; what the programs have to check |
| `tree/` | the tree: 19,979 splits, 19,980 leaves, 29,733 records of improved bounds for the odd part (27,559 of them improve something), with the multipliers (194 MB) |
| `verify/` | the checkers |
| `logs/` | their output |
| `search/` | the search code (PyTorch); not needed for the verification |
| `SHA256SUMS` | hashes of the data files; SHA-256 of this file: `58ab5a7011ee04148a077e5696e0f05979f0402b53d41069fe065897a07b93b2` |

## Verify

```
cd verify
OMP_NUM_THREADS=1 python ver1t.py ../tree 0.38076 7
python export.py ../tree tree.bin && rustc --edition 2021 -C opt-level=3 -C target-cpu=native -o main main.rs && ./main tree.bin 0.38076 7
rustc --edition 2021 -C opt-level=3 -C target-cpu=native -o dd dd.rs && ./dd tree.bin 0.38076 7
```

The last argument is the number of processes. Each program walks the tree from the root box itself, checks that nothing is left out, checks every leaf and every improvement step, and ends with `ALL PROVEN`.
The Rust programs take several hours each on a 6-core desktop, `ver1t.py` less.

| program | arithmetic |
|---|---|
| `ver1.py`, `ver1t.py` | numpy float64 with a-priori bounds for every rounding error; tables from mpmath |
| `main.rs` (`export.py` only converts the data) | Rust standard library, interval arithmetic rounded outwards after every operation |
| `dd.rs` | Rust standard library, double-double (about 32 digits), other formulas than `main.rs` (exact integration by parts, plain Gaussian elimination); rounding errors not bounded formally |

The search confirms its results in float64 on a GPU, and a few of them were too tight for the checkers. 7 leaves were therefore split once more (`search/mkx.py`),
the recorded bounds for the odd part at 1 node(s) (`search/relax.txt`) were written slightly larger than the search found them, and 1 improvement(s) that gained almost nothing (`search/drop.txt`) were left out.
All of this makes the claims weaker, and the checkers see only the final data.

Smallest certified margin over all leaves: 1.515e-09 (the leaves are accepted as soon as they pass T, so this number says nothing about how far T could be pushed).

`ver1t.py` and `main.rs` take the double above 0.38076 as T.

`ver1t.py` was run on a desktop, `main.rs` and `dd.rs` partly there and partly on cloud processors (Google Colab). All programs were run in several parts with their `CACHE` option (a check that passed is remembered by a hash of all its inputs), so the times in the logs are only those of the last part.
A complete run of the published files without a cache has not been made.

## AI assistance

The code, the checkers, the runs, the proof text and this file were produced by an AI agent (Anthropic Claude) under the submitter's direction.

## Licence

MIT, see `LICENSE`.
