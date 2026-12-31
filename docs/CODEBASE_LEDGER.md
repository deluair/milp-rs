# Codebase ledger

## Module map

| Path | Responsibility |
|---|---|
| crates/milp-core/src/lib.rs | Model validation, PSD check, bound shifts and convex outer approximation |
| crates/milp-core/src/presolve.rs | Propagation, equation aggregation, symmetry, probing and conflict graph |
| crates/milp-core/src/lp.rs | Dual-simplex dictionary, inherited rows and allocation-free pivot |
| crates/milp-core/src/cuts.rs | GMI, MIR, clique, knapsack and flow-cover separation |
| crates/milp-core/src/search.rs | Work stealing, branching, no-goods, feasibility pump, diving and neighborhoods |
| crates/milp-cli/src/main.rs | Whitespace input and primal output |
| benchmarks/ | Rust and C kernels, Python parity oracles and measured timings |

## Invariants and receipts, 2026-12-30

- All inequalities have an upper RHS. Linear costs determine the orientation of each shifted variable. Integer origins are integral. Original model rows and bounds are checked before incumbent admission.
- The objective occupies dictionary row zero. The last column stores negative objective value or basic RHS. Each exchange swaps one basic and one nonbasic index. Slack substitution expresses GMI cuts in shifted structural coordinates.
- Child dictionaries include ancestor cuts. Only binary decision conflicts are shared. A literal is removed only when the remaining assignments fail model-level propagation.
- Resolved a disagreement between pivot eligibility and infeasibility detection. Tiny negative coefficients now receive a box-based activity check. Ambiguous conflicts return a numerical error.
- Local `scripts/verify.sh` exited 0. Formatting, strict Clippy, six release integration tests, 1,000 linear cases and 500 integer quadratic cases passed. Linear references use SciPy HiGHS and binary enumeration with residual LPs on disagreement. Quadratic references enumerate the integer box.
- All four benchmark implementations returned the weighted sum 6429231138. [Raw samples and versions](../benchmarks/results.json) cover one warmup and nine timed runs per implementation. No hosted workflows.
- Open performance issue (high, 2026-12-30). Dense node copies constrain scale. SciPy BLAS won the pivot comparison. No solve-time competitiveness claim is verified.
