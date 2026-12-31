#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -d .github/workflows ]] && [[ -n "$(find .github/workflows \( -name '*.yml' -o -name '*.yaml' \) -print)" ]]; then
  echo 'Hosted CI is forbidden' >&2
  exit 1
fi
if git ls-files | grep -E '(^|/)(\.prompt\.txt|\.runner\.sh|\.status|\.run\.log|\.events\.jsonl|\.last\.md|.*\.DONE)$'; then
  echo 'Runner artifacts in index' >&2
  exit 1
fi
cargo fmt --all --check
cargo clippy --all-targets -- -D warnings
cargo test --release
cargo build --release --bins
clang -std=c11 -O3 -Wall -Wextra -Werror benchmarks/reference.c -o target/reference
export UV_CACHE_DIR="${UV_CACHE_DIR:-$PWD/target/uv-cache}"
if [[ ! -x target/venv/bin/python ]]; then
  uv venv --python 3.14 target/venv
fi
uv pip install --python target/venv/bin/python numpy==2.6.0 scipy==1.18.1
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
target/venv/bin/python benchmarks/check.py
