# milp-rs

A dependency-free Rust branch-and-cut solver for bounded MILP and convex MIQP. The library minimizes

$$c^T x + \tfrac12 x^T Q x \quad \text{subject to } Ax \le b, \quad l \le x \le u, \quad x_i \in \mathbb Z \ (i \in I).$$

Use finite bounds and a symmetric positive semidefinite matrix. An empty matrix selects a linear objective. Encode equality with two opposite inequalities.

## Library

From a workspace checkout, add `milp-core` as a path dependency on `crates/milp-core`.

```rust
use milp_core::{Model, Row, Variable};

fn main() -> Result<(), milp_core::Error> {
    let model = Model {
        variables: vec![Variable { lower: 0., upper: 1., integer: true }; 2],
        cost: vec![-5., -4.],
        quadratic: vec![],
        rows: vec![Row { a: vec![3., 2.], b: 4. }],
    };
    let solution = model.solve(2)?.unwrap();
    assert_eq!(solution.x, [1., 0.]);
    assert_eq!(solution.objective, -5.);
    Ok(())
}
```

`solve(workers)` returns `Ok(None)` for infeasibility. Invalid input, a failed convexity check, numerical errors and iteration limits return errors.

## CLI

```sh
cargo run --release --bin milp -- 2 <<'MODEL'
2 1 0
0 1 1 -5
0 1 1 -4
3 2 4
MODEL
```

The optional argument sets the worker count (default one). Standard input contains whitespace-separated numbers.

1. Supply variable count, row count and quadratic flag (0 or 1).
2. For each variable supply lower bound, upper bound, integer flag (0 or 1) and linear cost.
3. For each inequality supply all coefficients followed by the right-hand side.
4. If the quadratic flag is 1, append the full matrix in row-major order.

Output is the minimum followed by the primal vector, here `-5 1 0`, or `infeasible`. Errors exit with code 2.

## Algorithms

- Presolve propagates interval bounds, substitutes unit equality pivots, orders identical binary columns and probes both binary values for implications and clique edges.
- Variable complementation makes initial reduced costs nonnegative. Dual simplex restores feasibility after appending rows to the inherited dictionary. The pivot loop updates contiguous rows in place.
- For convex quadratic cost, a nonnegative epigraph variable receives cuts $t \ge (Qz)^T x - z^T Q z/2$ at relaxation points $z$. Fractional nodes may branch on a lower bound before full refinement.
- Separators generate tableau GMI, scaled single-row MIR, binary knapsack cover, greedy clique and fixed-charge flow-cover inequalities. Reliability branching scores strong-branch LP improvements and switches to directional pseudocosts after four observations per direction.
- An L1 feasibility pump alternates rounding and projection. Diving, RINS and rotating block neighborhoods search for incumbents. Workers pop locally and steal from the opposite end of other queues. They share incumbents, pseudocosts and binary conflict clauses shortened by propagation.

## Verification

Run `scripts/verify.sh` with stable Rust, rustfmt, Clippy, Clang and uv. It provisions NumPy and SciPy under `target/`, runs release tests, checks 1,500 deterministic optimization instances and regenerates [benchmark results](benchmarks/results.json). MILPs use SciPy HiGHS with an enumeration fallback for disagreements. Integer quadratic cases use exhaustive enumeration.

### Dense pivot benchmark

[Measured on Apple M5 Max](benchmarks/results.json) with rustc 1.98.1 and Apple Clang 21.0.0. Each implementation performs 64 prescribed basis exchanges on a 1,024 × 512 double-precision dictionary with an identity pivot block. Timings exclude process startup, initialization and checksum calculation. Each median uses nine runs after one warmup.

| Implementation | Median (ms) | Median / Rust |
|---|---:|---:|
| Rust release | 3.915416 | 1.000× |
| Clang -O3 | 3.911000 | 0.999× |
| Python / NumPy | 11.473833 | 2.930× |
| Python / SciPy BLAS dger | 1.637042 | 0.418× |

All four weighted checksums equal `6429231138`. SciPy BLAS was fastest. The benchmark measures a structured pivot workload only. It establishes no end-to-end speedup over other solvers.

## Limits

The dense tableau and per-child copies favor small, well-scaled models. Sparse factorization, nonconvex objectives, infinite bounds, MPS input and certified optimality gaps are unsupported. Conflict learning uses binary decision paths. Flow covers require recognizable two-variable capacity links. A shared mutex protects worker queues.

Floating-point tolerances include 1e-8 for integrality, 1e-7 for the quadratic epigraph gap and 1e-6 for incumbent feasibility. Ill-conditioning can affect classification. The solver has no independent proof certificates or large public benchmark validation. Verify critical solutions independently.
