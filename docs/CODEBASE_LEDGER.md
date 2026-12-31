# Codebase ledger

## Module map

| Path | Responsibility |
|---|---|
| crates/milp-core/src/lib.rs | Model validation, PSD check, bound shifts and convex outer approximation |
| crates/milp-core/src/presolve.rs | Propagation, equation aggregation, symmetry, probing and conflict graph |
| crates/milp-core/src/lp.rs | Dual-simplex dictionary, inherited rows and allocation-free pivot |
| crates/milp-core/src/cuts.rs | GMI, MIR, clique, knapsack and flow-cover separation |
| crates/milp-core/src/search.rs | Work stealing, branching, no-goods, feasibility pump, diving and neighborhoods |
| crates/milp-core/src/cardinality.rs | Exact nonnegative binary quadratic selection with a cardinality equality |
| crates/milp-core/src/knapsack.rs | Exact binary budget search, integer fractional bound and lightest suffix weight |
| crates/milp-cli/src/main.rs | Whitespace and JSON models, CSV commands and solution output |
| crates/milp-cli/src/lib.rs | CSV and gzip decoding, calendar grouping, basis-point conversion and pivoted QR |
| data/MANIFEST.md | Daily French industry return provenance, vintage and hashes |
| benchmarks/ | Rust and C kernels, Python parity oracles and measured timings |

## Invariants and receipts, 2026-12-30

- All inequalities have an upper RHS. Linear costs determine the orientation of each shifted variable. Integer origins are integral. Original model rows and bounds are checked before incumbent admission.
- The objective occupies dictionary row zero. The last column stores negative objective value or basic RHS. Each exchange swaps one basic and one nonbasic index. Slack substitution expresses GMI cuts in shifted structural coordinates.
- Child dictionaries include ancestor cuts. Only binary decision conflicts are shared. A literal is removed only when the remaining assignments fail model-level propagation.
- Resolved a disagreement between pivot eligibility and infeasibility detection. Tiny negative coefficients now receive a box-based activity check. Ambiguous conflicts return a numerical error.
- Local `scripts/verify.sh` exited 0. Formatting, strict Clippy, six release integration tests, 1,000 linear cases and 500 integer quadratic cases passed. Linear references use SciPy HiGHS and binary enumeration with residual LPs on disagreement. Quadratic references enumerate the integer box.
- All four benchmark implementations returned the weighted sum 6429231138. The original raw samples in commit `5f1e89f` cover one warmup and nine timed runs per implementation. No hosted workflows.
- Open performance issue (high, 2026-12-30). Dense node copies constrain scale. SciPy BLAS won the pivot comparison. No solve-time competitiveness claim is verified.

## Verified changes, 2026-12-31

- **Data.** Checked every date, label and decimal return against the 202610 CRSP archive's daily value-weighted section. [Manifest](../data/MANIFEST.md) records both source and extract digests. The 6,748 dates cover 322 calendar months, 27 calendar years including partial 2026, and 330,652 industry-day observations. Missing fields omit a whole day. The supplied book has no omissions. All monthly loss ranks from pivoted QR agreed with NumPy SVD.
- **Numerics.** Compensated activities and outward slack protect propagation. The fixed 1e16 coefficient case retained the zero-cost binary choice. A cancelling fixed row with 1e16, 1 and −1e16 remained feasible. The scaled symmetric pivot check accepted the rank-one matrix with rows (25, 55) and (55, 121) and rejected the indefinite matrix with diagonal 1 and off-diagonal 2. Overflowing box activity returned a numerical error. A scalar quadratic with minimum −0.09 gave −0.08999999999869032.
- **General search.** Linear monotone columns can be fixed at endpoints. Probe before adding the symmetry chain to avoid generating its transitive closure. Index equality candidates by opposite RHS and limit optional implications. Extend knapsack covers with columns at least as heavy as the heaviest member. Inherit immutable rows through Arc, move the parent tableau to one child and run a single worker inline. Re-solve continuous linear coordinates on the original rows after rounding integers. This corrected the bound drift in oracle case 598 (zero-based).
- **Structured search.** `solve` recognizes two exact binary cases. Both use masks in original column order with at most 64 bits. Prepared models pay for validation and sorting once. Knapsack cross-products are bounded before using unsigned arithmetic. Cardinality pair costs are nonnegative, so sorted singleton lower bounds are admissible. The zero sentinel in column 64 handles empty masks. `solve_general` always runs the dense branch-and-cut implementation.
- **CLI.** Checked the README JSON example, legacy stdin, invalid numbers, and missing-field omission on a copy of three real observations. No statistical standard errors apply to deterministic optimization results.
- **Local verification.** `./scripts/verify.sh --refresh` exited 0. Six release tests and 1,500 deterministic comparisons passed. Three linear comparisons required enumeration with residual LPs. Maximum raw finite objective difference was 1.000000000139778e-6, final maximum 1.2434497875801753e-14. The synthetic pivot benchmark was retired. The default verification reruns measurements, checks the tracked tables and writes scratch timings under target.
- **Empirical comparison.** [Nine-run snapshot](../benchmarks/results.json) records zero maximum absolute objective error on both books. Prepared Rust beat native Clang by 1.172× monthly and 1.208× annually on this host. NumPy uses enumeration and HiGHS starts a general MIP solve per year. Rscript was absent. The comparisons do not establish general solver speedups.

## Open issues, 2026-12-31

- **High.** General branch-and-cut still copies dense tableau data and synchronizes queues centrally. Its median for the annual book was 155.337125 ms against SciPy HiGHS at 123.435625 ms. The structured search results do not resolve this limitation.
- **Medium.** Fixed numerical tolerances, a finite outer-approximation budget and binary-only conflict paths limit generality. There is no sparse basis factorization or independently checkable global certificate. The empirical problems are independent small models.
