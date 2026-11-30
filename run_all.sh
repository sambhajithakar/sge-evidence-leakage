#!/usr/bin/env bash
# One-command reproduction of the six-gene split-inflation benchmark.
set -euo pipefail
cd "$(dirname "$0")"
python3 -m pip install -q -r requirements.txt
sha256sum -c data/SHA256SUMS
python3 leakbench/run_benchmark.py data/benchmark_6genes.tsv results/per_gene_results.tsv | tee results/run_log.txt
python3 build/make_tables.py results/per_gene_results.tsv results/per_gene_table.md
python3 -m leakbench.leakcheck tests/leaky_example.tsv --fold-col fold || echo "(expected: the example split is leaky)"
