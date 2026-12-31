"""Independent optimization oracles and same-process pivot timings."""
import itertools
import json
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg.blas import dger
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


def output(*args):
    return subprocess.check_output(args, text=True).strip()


def solve(c, upper, integer, a, b, q=None, workers=2):
    tokens = [len(c), len(b), int(q is not None)]
    for hi, kind, price in zip(upper, integer, c):
        tokens.extend([0, hi, kind, price])
    for row, rhs in zip(a, b):
        tokens.extend([*row, rhs])
    if q is not None:
        tokens.extend(q.flatten())
    model = " ".join(map(str, tokens))
    result = subprocess.run(["target/release/milp", str(workers)], input=model,
                            text=True, capture_output=True, timeout=20)
    assert result.returncode == 0, (model, result.stderr)
    if result.stdout.strip() == "infeasible":
        return np.inf
    value, *point = map(float, result.stdout.split())
    x = np.array(point)
    assert np.all(x >= -1e-6) and np.all(x <= upper + 1e-6)
    assert np.all(a @ x <= b + 1e-6)
    assert np.max(np.abs((x - x.round()) * integer)) <= 1e-6
    expected = c @ x + (0 if q is None else 0.5 * x @ q @ x)
    assert abs(value - expected) < 1e-6
    return value


def parity(count):
    rng = np.random.default_rng(721)
    grid = np.array(list(itertools.product(range(3), repeat=5)))
    for k in range(count):
        n = 5 if k % 3 == 0 else 9
        upper = np.full(n, 2 if n == 5 else 1)
        integer = np.ones(n, dtype=int)
        a = rng.integers(-5, 8, size=(6, n))
        b = rng.integers(-3, 11, size=6)
        c = rng.integers(-9, 7, size=n)
        q = None
        if n == 5:
            h = rng.integers(-2, 3, size=(n, n))
            q = h.T @ h + np.eye(n, dtype=int)
            x = grid[np.all(grid @ a.T <= b, axis=1)]
            opt = np.min(x @ c + 0.5 * ((x @ q) * x).sum(axis=1), initial=np.inf)
        else:
            if k % 3 == 1:
                integer[-3:] = 0
            ref = milp(c, integrality=integer, bounds=Bounds(0, upper),
                       constraints=LinearConstraint(a, -np.inf, b),
                       options={"mip_rel_gap": 0.0, "presolve": False})
            opt = ref.fun if ref.success else np.inf if ref.status == 2 else np.nan
        got = solve(c, upper, integer, a, b, q)
        if n == 9 and not np.isclose(got, opt, atol=1e-6, rtol=0):
            # Resolve ambiguous HiGHS termination or feasibility tolerance by
            # enumerating binary assignments and optimizing each residual LP.
            split = sum(integer)
            opt = np.inf
            for bits in itertools.product(range(2), repeat=split):
                rhs = b - a[:, :split] @ bits
                if split == n:
                    if np.all(rhs >= 0):
                        opt = min(opt, c @ bits)
                else:
                    lp = linprog(c[split:], a[:, split:], rhs, bounds=(0, 1))
                    assert lp.status in (0, 2)
                    if lp.success:
                        opt = min(opt, c[:split] @ bits + lp.fun)
        assert np.isclose(got, opt, atol=1e-6, rtol=0), (k, got, opt, a, b, c, q)
    print(f"Verified {count} optimization cases")


def arrays(blas):
    i, j = np.indices((1024, 512))
    seed = ((31*i + 17*j + 13*i*j) % 101 - 50).astype(float)
    seed[1:65, :64] = np.eye(64)
    weights = np.arange(seed.size) % 997 + 1
    work = np.empty_like(seed)
    for _ in range(10):
        a = seed.copy()
        start = time.perf_counter_ns()
        for j in range(64):
            i = j + 1
            f = a[:, j].copy()
            f[i] = 0
            inv = 1 / a[i, j]
            a[i, j] = 1
            a[i] *= inv
            if blas:
                a = dger(-1, a[i].copy(), f, a=a.T, overwrite_a=1).T
            else:
                np.multiply(f[:, None], a[i], out=work)
                a -= work
            a[:, j] = -f * inv
            a[i, j] = inv
        elapsed = time.perf_counter_ns() - start
        assert np.array_equal(a, a.round())
        yield elapsed, int(a.ravel() @ weights)


def measure():
    checksums = set()
    timings = {}
    for name, exe in [("rust", "target/release/pivot-bench"), ("clang", "target/reference"),
                      ("numpy", None), ("scipy_blas", None)]:
        runs = ([tuple(map(int, line.split())) for line in output(exe).splitlines()]
                if exe else list(arrays(name == "scipy_blas")))
        assert len(runs) == 10
        checksums.update(s for _, s in runs)
        samples = [t for t, _ in runs[1:]]
        timings[name] = dict(samples_ns=samples, median_ns=statistics.median(samples),
                             checksum=runs[-1][1])
    assert len(checksums) == 1, checksums
    for v in timings.values():
        v["speedup_rust"] = v["median_ns"] / timings["rust"]["median_ns"]
    data = dict(host=platform.platform(), cpu=output("sysctl", "-n", "machdep.cpu.brand_string")
                if sys.platform == "darwin" else platform.processor() or platform.machine(),
                rust=output("rustc", "--version"), clang=output("clang", "--version").splitlines()[0],
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                kernel="64 pivots on a 1024 x 512 f64 dictionary", warmups=1, runs=9,
                results=timings)
    Path("benchmarks/results.json").write_text(json.dumps(data, indent=2) + "\n")
    for name, v in timings.items():
        print(name, v["median_ns"], v["speedup_rust"], v["checksum"])


if __name__ == "__main__":
    parity(1500)
    measure()
