#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -d .github/workflows ]] && [[ -n "$(find .github/workflows \( -name '*.yml' -o -name '*.yaml' \) -print)" ]]; then
  echo 'Hosted CI is forbidden' >&2
  exit 1
fi
if git ls-files | grep -E '(^|/)(\.prompt\.txt|\.runner\.sh|\.status|\.run\.log|\.events\.jsonl|\.last\.md|.*\.DONE|.*\.log|.*\.dta|target/.*|__pycache__/.*)$'; then
  echo 'Runner artifacts in index' >&2
  exit 1
fi
for name in .prompt.txt .runner.sh .status .run.log .events.jsonl .last.md probe.DONE probe.log probe.dta target/probe __pycache__/probe; do
  git check-ignore -q --no-index "$name"
done
git diff --check
git diff --cached --check
export RUSTFLAGS="-C target-cpu=native"
case "$(uname -m)" in
  arm64|aarch64) export CFLAGS="-O3 -mcpu=native" ;;
  *) export CFLAGS="-O3 -march=native" ;;
esac
cargo fmt --all --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --locked --release
cargo build --locked --release --bins
clang -std=c11 $CFLAGS -Wall -Wextra -Werror benchmarks/reference.c -o target/reference
python_bin="${PYTHON:-/tmp/sota-venv/bin/python}"
if [[ ! -x "$python_bin" ]]; then
  python_bin=target/venv/bin/python
  if [[ ! -x "$python_bin" ]]; then uv venv --python 3.12 target/venv; fi
  uv pip install --python "$python_bin" numpy==2.6.0 scipy==1.18.1
fi
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
"$python_bin" benchmarks/empirical.py "$@"
