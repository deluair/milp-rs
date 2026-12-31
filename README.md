# milp-rs

Pure Rust branch-and-cut for bounded mixed-integer linear programs and convex quadratic objectives. The solver minimizes

$$c^T x + \tfrac12 x^T Q x \quad \text{subject to } Ax \le b, \quad l \le x \le u, \quad x_i \in \mathbb Z \ (i \in I).$$

Use finite bounds, paired inequalities for equality and symmetric positive semidefinite $Q$. Omit $Q$ for a linear objective.

## Run a model

```sh
cargo build --release --bins
target/release/milp monthly data/ff49_daily_2000_2026.csv.gz 4
target/release/milp annual data/ff49_daily_2000_2026.csv.gz
```

The CSV commands accept plain or gzip-compressed daily decimal returns. The first column must be `date` in strictly increasing YYYYMMDD order, followed by 1–64 distinct return columns. Returns must resolve to whole basis points and lie between −1 and 100 in decimal units. Empty fields, NA, N/A, NaN and null omit the entire observation and increment `omitted`. Duplicate dates, malformed values and a book with no complete days fail. Convert provider-specific missing codes before import.

Use JSON for arbitrary model coefficients. This example chooses the more valuable of two items that cannot both fit.

```sh
cat >target/model.json <<'MODEL'
{
  "variables": [
    {"lower": 0, "upper": 1, "integer": true},
    {"lower": 0, "upper": 1, "integer": true}
  ],
  "cost": [-5, -4],
  "rows": [{"a": [3, 2], "b": 4}]
}
MODEL
target/release/milp json target/model.json 2
```

Add `"quadratic"` as an array of rows for MIQP. The result above is `-5 1 0`, the minimum followed by the primal vector. Infeasible models print `infeasible`. Invalid input and numerical failures exit with code 2. Missing or nonfinite model coefficients are errors.

The legacy `milp [workers]` command reads whitespace from stdin. Supply the variable count, row count and quadratic flag (0 or 1), then each variable's lower bound, upper bound, integer flag and cost. Each constraint contains its coefficients and RHS. Append the full row-major quadratic matrix when the flag is 1.

## What the historical problems measure

The [French daily industry panel](data/MANIFEST.md) contains 330,652 value-weighted returns across 49 industries and 6,748 trading days from January 2000 through October 2026. Each problem uses the entire history of its calendar period. The selections describe the same observations used to optimize them. They provide no out-of-sample performance evidence.

- **Monthly MIQP.** Choose exactly four industries. Let $L_{ti}=\max(0,-r_{ti})$ for daily returns in basis points. Minimize $\sum_t (\sum_i L_{ti} x_i)^2$ with $Q=2L^TL$. Positive returns contribute zero. Each industry has unit exposure. The loss matrix has fewer days than industries, so its Gram matrix is singular. Column-pivoted Householder QR reports rank and preserves every binary choice.
- **Annual MILP.** Each industry's profit is its arithmetic sum of daily returns in basis points. Its weight is its largest single-day loss, floored at zero. The budget is one tenth of total weight rounded down. Maximize total profit with optional participation. The CLI minimizes its negative. The table reports positive scores where profitable choices fit. These sums across industries do not represent compounded portfolio returns.

The tables show the lowest and highest optimized values in the book and the last available period. In 2008 the annual optimum was the empty selection. In March 2020 even the minimum monthly loss score reached 32,798,201 bp².

<!-- measurements -->
### Historical solutions

| Monthly basket | Days | Loss matrix rank | Selected columns | Minimum (bp²) |
|---|---:|---:|---|---:|
| 2014-11 | 19 | 19 | Soda, Clths, Aero, Rtail | 12,250 |
| 2020-03 | 22 | 19 | Food, Drugs, Gold, Rtail | 32,798,201 |
| 2026-10 | 22 | 22 | Chems, Util, Rtail, Other | 230,443 |

| Annual budget | Days | Selected columns | Maximum score (bp) |
|---|---:|---|---:|
| 2008 | 253 | None | 0 |
| 2020 | 253 | Toys, Autos, Gold, Chips, Rtail | 34,038 |
| 2026 through October | 209 | Soda, Hlth, Drugs, Rubbr, Oil, Hardw | 22,271 |

### Same-host timings

2026-12-31 UTC on Apple M5 Max, rustc 1.98.1 (48a229cea 2026-09-01), Apple clang version 21.0.0 (clang-2100.3.34.2), Python 3.12.14, NumPy 2.6.0, SciPy 1.18.1 and HiGHS 1.12.0.

| Full book | Engine | Median ms | Engine / prepared Rust | Checksum | Max absolute error |
|---|---|---:|---:|---:|---:|
| 322 months | Rust prepared | 2.19615113 | 1.000× | 275,126,455 | 0 |
| 322 months | Clang C prepared | 2.57350000 | 1.172× | 275,126,455 | 0 |
| 322 months | NumPy enumeration | 495.34775000 | 225.553× | 275,126,455 | 0 |
| 27 years | Rust prepared | 0.00171273 | 1.000× | 547,867 | 0 |
| 27 years | Clang C prepared | 0.00206836 | 1.208× | 547,867 | 0 |
| 27 years | SciPy HiGHS | 123.43562500 | 72,069.662× | 547,867 | 0 |
| 27 years | Rust general branch-and-cut | 155.33712500 | 90,695.811× | 547,867 | 0 |
<!-- end measurements -->

## Reading the comparison

[Raw timings, versions, hashes and solutions](benchmarks/results.json) cover one warmup and nine measured samples per engine. A sample covers eight complete monthly passes or 512 annual passes for the fast native searches. Other engines run one complete pass per sample. The table divides median time by passes. The ratio divides each engine's median by prepared Rust time on the same book. Checksums sum monthly minima or annual profits. Verification checks every objective and recomputes feasibility and score from every returned selection, including ties.

Rust uses the release profile with fat LTO, one codegen unit and `-C target-cpu=native`. The matching C searches use Clang `-O3 -mcpu=native`. Both are single-threaded, use the same sorted inputs and bounds, and time search on prepared models. NumPy exhaustively scores all four-industry subsets using precomputed combination indices. SciPy calls `optimize.milp` with zero relative MIP gap and includes per-call HiGHS setup. The general Rust timing runs `solve_general(1)` on all annual models, including validation, presolve and tree search. No timer includes CLI startup, file parsing, period construction or parity checks. Rscript was unavailable on the measurement host.

The specialized ratios reflect differences in algorithms and setup costs. The general solver took longer than SciPy HiGHS on the annual book. These small independent models do not measure performance on a single large sparse MIP or establish a speedup over commercial solvers.

## Library and algorithms

Add `milp-core` as a path dependency on `crates/milp-core`. Use `Model { variables, cost, quadratic, rows }`, with an empty quadratic vector for LP or MILP. `solve(workers)` accepts 1–256 workers and returns `Result<Option<Solution>, Error>`. A solution contains `objective` and `x`. `Ok(None)` denotes infeasibility.

- `Knapsack::prepare` and `Cardinality::prepare` recognize binary models with up to 64 variables. The first uses an integer fractional-knapsack bound and minimum remaining weights. The second uses a cardinality equality, nonnegative integral singleton and pair costs, and a lower bound from sorted singleton costs. Their search loops allocate no heap memory. `solve` dispatches automatically when the shape and arithmetic checks pass. `solve_general` bypasses both.
- General presolve propagates interval bounds, fixes monotone linear columns, substitutes unit equality pivots, probes binary assignments, builds implications and cliques, and orders interchangeable binary columns.
- Dual simplex updates a dense dictionary and inherits the basis and ancestor cuts. Separators generate tableau GMI, single-row MIR, extended knapsack cover, clique and fixed-charge flow-cover inequalities. Reliability branching uses strong-branch improvements and directional pseudocosts.
- Convex MIQP uses scaled diagonal pivoting for the semidefinite check and epigraph tangents for outer approximation. Linear mixed-integer incumbents are polished by solving the continuous LP with rounded integers fixed.
- A feasibility pump, diving, RINS and rotating block neighborhoods seek incumbents. Workers steal queued nodes and share incumbents, pseudocosts and binary conflicts shortened by propagation.

## Local verification

```sh
./scripts/verify.sh
```

Requires stable Rust with rustfmt and Clippy, Clang, and Python with NumPy and SciPy. Set `PYTHON` to a virtual environment's Python executable or let the script use the staged environment or provision one with uv. The script checks formatting, Clippy, release tests, repository hygiene, data hashes, solution parity and README tables. Local timings go to `target/latest-results.json`. Use `./scripts/verify.sh --refresh` to replace the tracked snapshot and regenerate both tables.

The additional 1,500 deterministic cases use SciPy HiGHS for linear objectives and exhaustive integer enumeration for quadratic objectives. Disagreements above 1e-10 trigger binary enumeration and residual LP solves. The snapshot records raw discrepancies and the final comparison separately.

## Limits

The dense tableau still copies mutable coefficients at branches. Worker queues share a mutex. Conflict clauses cover binary decision paths and flow covers require recognizable capacity links. The solver lacks sparse basis factorization, unbounded variables, nonconvex objectives, MPS input and proof certificates. It has no general 1e-10 accuracy guarantee. Integrality uses 1e-8, incumbent feasibility uses 1e-6 and the final quadratic epigraph gap uses 1e-11. Scaling and cancellation can affect decisions. Verify sensitive models independently.
