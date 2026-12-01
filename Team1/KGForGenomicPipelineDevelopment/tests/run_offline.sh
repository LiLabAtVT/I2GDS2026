#!/usr/bin/env bash
# Offline smoke test: runs every stage on hand-written fixtures (no API key needed).
# Outputs go to tests/, never to data/, so they cannot be mistaken for real results.
set -euo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-.venv/bin/python}
$PY schema.py > /dev/null
$PY extract.py --fixture tests/fixtures --out tests/extracted_fixture.json
$PY build_graph.py --input tests/extracted_fixture.json --outdir tests
$PY visualize.py --graph tests/graph.json --out tests/graph.html
$PY query.py "time course differential expression for bulk RNA seq" --graph tests/graph.json
$PY token_demo.py "time course differential expression for bulk RNA seq" --graph tests/graph.json
echo "OFFLINE SMOKE TEST PASSED"
