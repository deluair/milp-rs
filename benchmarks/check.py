"""Independent numerical oracles for the general solver."""
import itertools
import subprocess

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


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
    max_error = 0.0
    infeasible = 0
    fallbacks = 0
    max_raw = 0.0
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
        if np.isfinite(got) and np.isfinite(opt):
            max_raw = max(max_raw, abs(got - float(opt)))
        if n == 9 and not np.isclose(got, opt, atol=1e-10, rtol=0):
            fallbacks += 1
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
        if np.isfinite(opt):
            max_error = max(max_error, abs(got - float(opt)))
        else:
            infeasible += 1
        assert np.isclose(got, opt, atol=1e-10, rtol=0), (k, got, opt, a, b, c, q)
    print(f"Verified {count} optimization cases")
    return dict(cases=count, infeasible=infeasible, max_abs_error=max_error,
                fallbacks=fallbacks, max_raw_finite_difference=max_raw)


if __name__ == "__main__":
    print(parity(1500))
