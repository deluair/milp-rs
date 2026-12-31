"""Full-history in-process objective and primal parity comparisons."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import os
import platform
import shutil
import statistics
import subprocess
import time
from datetime import datetime, timezone
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.optimize._highspy import _core as highs

from check import parity

PATH = Path("data/ff49_daily_2000_2026.csv.gz")
RUNS = 9
K = 4


def output(*args, data=None):
    return subprocess.check_output(args, text=True, input=data).strip()


def read():
    compressed = PATH.read_bytes()
    raw = gzip.decompress(compressed)
    hashes = {"gzip": hashlib.sha256(compressed).hexdigest(), "csv": hashlib.sha256(raw).hexdigest()}
    assert hashes == {
        "gzip": "b49ece100f727e68ee07029f38b2f64ea13e00c22c0b0a2ea870cb7afeb3b7ca",
        "csv": "b33bf9a4eca813beae2462d85c132370d05588fb1cd495fec8c0e0e8a5021951",
    }
    reader = csv.reader(raw.decode().splitlines())
    header = next(reader)
    dates, returns = [], []
    for date, *fields in reader:
        dates.append(int(date))
        values = [Decimal(x) * 10000 for x in fields]
        assert all(x == int(x) for x in values)
        returns.append([int(x) for x in values])
    dates, returns = np.array(dates), np.array(returns, dtype=np.int64)
    assert returns.shape == (6748, 49) and np.all(np.diff(dates) > 0)
    months, years = {}, {}
    for key in np.unique(dates // 100):
        loss = np.maximum(0, -returns[dates // 100 == key])
        months[int(key)] = (loss, loss.T @ loss)
    for key in np.unique(dates // 10000):
        rows = returns[dates // 10000 == key]
        weights = np.maximum(0, -rows.min(axis=0))
        years[int(key)] = (weights, rows.sum(axis=0), int(weights.sum() // 10))
    info = dict(path=str(PATH), sha256=hashes, rows=len(dates), columns=len(header),
                first=int(dates[0]), last=int(dates[-1]), observations=int(returns.size))
    return info, header[1:], months, years


def prepare_c(months, years):
    # Same layouts and ordering as the two Rust prepared models.
    lines = [f"{len(months)} {len(years)}"]
    for _, q in months.values():
        order = np.argsort(q.diagonal(), kind="stable")
        pairs = 2 * q[np.ix_(order, order)]
        lines += [f"{len(q)} {K}", " ".join(map(str, order)),
                  " ".join(map(str, q.diagonal()[order])), " ".join(map(str, pairs.ravel()))]
    for weights, profits, cap in years.values():
        items = []
        base = bits = 0
        for i, (w, v) in enumerate(zip(weights.tolist(), profits.tolist())):
            if v <= 0 or w > cap:
                continue
            if w == 0:
                base += v
                bits |= 1 << i
            else:
                items.append((w, v, 1 << i))
        assert (1 + sum(t[1] for t in items)) * cap < 2**64
        items.sort(key=lambda t: Fraction(-t[1], t[0]))
        lines.append(f"{len(items)} {cap} {base} {bits}")
        lines.extend(" ".join(map(str, item)) for item in items)
    return "\n".join(lines)


def native(text):
    results = {}
    for line in text.splitlines():
        name, elapsed, repeat, *pairs = line.split()
        obj = list(map(int, pairs[::2]))
        masks = list(map(int, pairs[1::2]))
        results.setdefault(name, []).append((int(elapsed), int(repeat), obj, masks))
    return results


def timed(fn):
    records = []
    for _ in range(RUNS + 1):
        start = time.perf_counter_ns()
        answers = fn()
        ns = time.perf_counter_ns() - start
        obj, masks = zip(*answers)
        records.append((ns, 1, list(map(int, obj)), list(map(int, masks))))
    return records


def numpy_search(months):
    n = len(next(iter(months.values()))[1])
    combos = np.array(list(itertools.combinations(range(n), K)), dtype=np.intp).T.copy()
    masks = np.left_shift(1, combos).sum(axis=0)
    indices = [combos[i] * n + combos[j] for i in range(K) for j in range(i, K)]
    tables = []
    for _, q in months.values():
        t = q * 2
        np.fill_diagonal(t, q.diagonal())
        tables.append(t.ravel())
    costs = np.empty_like(masks)

    def solve():
        answers = []
        for table in tables:
            np.take(table, indices[0], out=costs, mode="clip")
            for idx in indices[1:]:
                np.add(costs, table[idx], out=costs)
            i = costs.argmin()
            answers.append((costs[i], masks[i]))
        return answers

    return timed(solve)


def highs_search(years):
    jobs = [dict(c=-p.astype(float), integrality=np.ones(len(p)), bounds=Bounds(0, 1),
                 constraints=LinearConstraint(w, -np.inf, b), options={"mip_rel_gap": 0.0})
            for w, p, b in years.values()]

    def solve():
        answers = []
        for job in jobs:
            r = milp(**job)
            assert r.success and abs(r.fun - round(r.fun)) <= 1e-10
            assert np.max(np.abs(r.x - np.rint(r.x))) <= 1e-10
            answers.append((-round(r.fun), sum(1 << i for i, x in enumerate(r.x) if x > 0.5)))
        return answers

    return timed(solve)


def compare(runs, jobs, monthly):
    target = runs["rust"][0][2]
    assert len(target) == len(jobs)
    stats = {}
    for name, records in runs.items():
        assert len(records) == RUNS + 1
        repeat = records[0][1]
        max_error = 0
        for ns, count, obj, masks in records:
            assert ns > 0 and count == repeat and len(obj) == len(masks) == len(jobs)
            for job, expected, v, mask in zip(jobs.values(), target, obj, masks):
                assert 0 <= mask < (1 << 49)
                x = np.array([(mask >> i) & 1 for i in range(49)])
                if monthly:
                    loss, _ = job
                    assert x.sum() == K and np.sum((loss @ x) ** 2) == v
                else:
                    weights, profits, cap = job
                    assert weights @ x <= cap and profits @ x == v
                max_error = max(max_error, abs(v - expected))
        assert max_error <= 1e-10, (name, max_error)
        samples = [r[0] for r in records[1:]]
        stats[name] = dict(samples_ns=samples, passes_per_sample=repeat,
                           median_ms=statistics.median(samples) / repeat / 1e6,
                           checksum=sum(records[-1][2]), max_abs_error=max_error)
    for rec in stats.values():
        rec["speedup_rust"] = rec["median_ms"] / stats["rust"]["median_ms"]
    return stats


def cli_results(labels, months, years, rust):
    facts = {}
    for kind, jobs in [("monthly", months), ("annual", years)]:
        command = ["target/release/milp", kind, PATH]
        if kind == "monthly":
            command.append(str(K))
        report = json.loads(output(*command))
        assert report["omitted"] == 0 and len(report["periods"]) == len(jobs)
        for key, record, value, mask in zip(jobs, report["periods"], *rust[kind][0][2:]):
            assert record["period"] == key
            assert record["selected"] == [s for i, s in enumerate(labels) if mask & (1 << i)]
            if kind == "monthly":
                loss, _ = jobs[key]
                assert record["days"] == len(loss)
                assert record["loss_rank"] == np.linalg.matrix_rank(loss)
                assert record["objective"] == value
            else:
                assert record["objective"] == -value
        facts[kind] = report["periods"]
    return facts


def measure():
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh", action="store_true", help="replace tracked measurements and README tables")
    args = parser.parse_args()
    info, labels, months, years = read()
    assert all(h in Path("data/MANIFEST.md").read_text() for h in info["sha256"].values())
    oracle = parity(1500)
    c_input = prepare_c(months, years)
    rust = native(output("target/release/solve-bench", PATH))
    clang = native(output("target/reference", data=c_input))
    annual = compare(dict(rust=rust["annual"], clang=clang["annual"],
                          scipy_highs=highs_search(years), rust_general=rust["general"]), years, False)
    monthly = compare(dict(rust=rust["monthly"], clang=clang["monthly"],
                           numpy=numpy_search(months)), months, True)
    host = dict(os=platform.platform(), arch=platform.machine(), logical_cpus=os.cpu_count())
    if platform.system() == "Darwin":
        host.update(cpu=output("sysctl", "-n", "machdep.cpu.brand_string"),
                    ram_bytes=int(output("sysctl", "-n", "hw.memsize")))
    else:
        host["cpu"] = platform.processor() or platform.machine()
    versions = dict(rust=output("rustc", "--version"), clang=output("clang", "--version").splitlines()[0],
                    python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                    highs=".".join(str(getattr(highs, "HIGHS_VERSION_" + part))
                                   for part in ("MAJOR", "MINOR", "PATCH")),
                    R=output("Rscript", "--version") if shutil.which("Rscript") else None)
    results = dict(measured_utc=datetime.now(timezone.utc).isoformat(), host=host, versions=versions,
                   flags=dict(rust=os.environ["RUSTFLAGS"], clang=os.environ["CFLAGS"]),
                   data=info, warmups=1, runs=RUNS, basket_size=K, annual=annual, monthly=monthly,
                   oracle=oracle, workers=1,
                   units=dict(monthly="sum of squared daily aggregate losses in bp squared",
                              annual="profit in bp, negative of model objective"),
                   timing="in-process solve only, median per full book, speedup = engine ms / prepared Rust ms",
                   solutions=cli_results(labels, months, years, rust))
    snapshot = Path("benchmarks/results.json")
    readme = Path("README.md")
    before, rest = readme.read_text().split("<!-- measurements -->")
    _, after = rest.split("<!-- end measurements -->")
    saved = results if args.refresh else json.loads(snapshot.read_text())
    for key in ("data", "solutions", "basket_size"):
        assert results[key] == saved[key]
    for key in ("monthly", "annual"):
        assert set(results[key]) == set(saved[key])
        for engine, record in saved[key].items():
            assert len(record["samples_ns"]) == RUNS
            assert record["median_ms"] == statistics.median(record["samples_ns"]) / record["passes_per_sample"] / 1e6
            assert record["speedup_rust"] == record["median_ms"] / saved[key]["rust"]["median_ms"]
            assert record["checksum"] == results[key][engine]["checksum"]
            assert record["max_abs_error"] <= 1e-10
    updated = before + "<!-- measurements -->\n" + tables(saved) + "\n<!-- end measurements -->" + after
    if args.refresh:
        snapshot.write_text(json.dumps(results, indent=2) + "\n")
        readme.write_text(updated)
    else:
        assert readme.read_text() == updated, "README and results.json disagree"
        Path("target/latest-results.json").write_text(json.dumps(results, indent=2) + "\n")
    for key in ["monthly", "annual"]:
        for engine, rec in results[key].items():
            print(key, engine, rec["median_ms"], rec["speedup_rust"], rec["checksum"], rec["max_abs_error"])


def tables(data):
    months = data["solutions"]["monthly"]
    years = data["solutions"]["annual"]
    lines = ["### Historical solutions", "",
             "| Monthly basket | Days | Loss matrix rank | Selected columns | Minimum (bp²) |",
             "|---|---:|---:|---|---:|"]
    for m in [min(months, key=lambda x: x["objective"]), max(months, key=lambda x: x["objective"]), months[-1]]:
        key = str(m["period"])
        lines.append(f"| {key[:4]}-{key[4:]} | {m['days']} | {m['loss_rank']} | {', '.join(m['selected'])} | {int(m['objective']):,} |")
    lines += ["", "| Annual budget | Days | Selected columns | Maximum score (bp) |",
              "|---|---:|---|---:|"]
    for y in [max(years, key=lambda x: x["objective"]), min(years, key=lambda x: x["objective"]), years[-1]]:
        label = str(y["period"]) + (" through October" if y is years[-1] else "")
        lines.append(f"| {label} | {y['days']} | {', '.join(y['selected']) or 'None'} | {-int(y['objective']):,} |")
    v = data["versions"]
    lines += ["", "### Same-host timings", "",
              f"{data['measured_utc'][:10]} UTC on {data['host']['cpu']}, {v['rust']}, {v['clang']}, "
              f"Python {v['python']}, NumPy {v['numpy']}, SciPy {v['scipy']} and HiGHS {v['highs']}.",
              "", "| Full book | Engine | Median ms | Engine / prepared Rust | Checksum | Max absolute error |",
              "|---|---|---:|---:|---:|---:|"]
    names = {"rust": "Rust prepared", "clang": "Clang C prepared", "scipy_highs": "SciPy HiGHS",
             "numpy": "NumPy enumeration", "rust_general": "Rust general branch-and-cut"}
    for key, book in [("monthly", f"{len(months)} months"), ("annual", f"{len(years)} years")]:
        for engine, r in data[key].items():
            lines.append(f"| {book} | {names[engine]} | {r['median_ms']:.8f} | {r['speedup_rust']:,.3f}× | "
                         f"{r['checksum']:,} | {r['max_abs_error']} |")
    return "\n".join(lines)


if __name__ == "__main__":
    measure()
