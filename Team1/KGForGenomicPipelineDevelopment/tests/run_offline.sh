#!/usr/bin/env bash
# Offline smoke test: runs every stage on hand-written fixtures (no API key needed).
# Outputs go to tests/, never to data/, so they cannot be mistaken for real results.
set -euo pipefail
export KG_ENV_FILE=/dev/null  # never read the real .env: this test must stay offline and keyless
cd "$(dirname "$0")/.."
PY=${PY:-.venv/bin/python}
$PY schema.py > /dev/null
$PY extract.py --fixture tests/fixtures --out tests/extracted_fixture.json
$PY build_graph.py --input tests/extracted_fixture.json --outdir tests
$PY visualize.py --graph tests/graph.json --out tests/graph.html
TASK="time course differential expression for bulk RNA seq"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# plain query output must be byte-identical to the saved golden output (no --answer flag)
$PY query.py "$TASK" --graph tests/graph.json > "$TMP/plain.txt"
cat "$TMP/plain.txt"
diff tests/expected_query_fixture.txt "$TMP/plain.txt" && echo "check: plain query output unchanged"

# --out writes exactly what is printed
$PY query.py "$TASK" --graph tests/graph.json --out "$TMP/plain_out.txt" > /dev/null
diff "$TMP/plain.txt" "$TMP/plain_out.txt" && echo "check: --out matches printed output"

# --answer and --answer --baseline with the LLM mocked (no key, no network)
env -u GROQ_API_KEY KG_MOCK_LLM=1 $PY query.py "$TASK" --graph tests/graph.json --answer --out "$TMP/answer.txt" > "$TMP/answer_stdout.txt"
cat "$TMP/answer_stdout.txt"
diff "$TMP/answer_stdout.txt" "$TMP/answer.txt"
grep -q "MOCK ANSWER" "$TMP/answer.txt"
tail -n 1 "$TMP/answer.txt" | grep -q "^Token usage \[GRAPH CONTEXT\]: prompt 111 | completion 22 | total 133"
echo "check: --answer prints the answer and a final token usage line"
env -u GROQ_API_KEY KG_MOCK_LLM=1 $PY query.py "$TASK" --graph tests/graph.json --answer --baseline > "$TMP/baseline.txt"
grep -q "=== GRAPH CONTEXT ===" "$TMP/baseline.txt"
grep -q "=== FULL PLAN CONTEXT (Yuwen) ===" "$TMP/baseline.txt"
[ "$(grep -c '^Token usage' "$TMP/baseline.txt")" -eq 2 ]
echo "check: --answer --baseline prints both labeled answers and two usage lines"

# irrelevant task: no LLM call (no key, no mock) and exit 0
env -u GROQ_API_KEY $PY query.py "variant calling in human exomes" --graph tests/graph.json --answer | grep -q "No plan in the graph is relevant enough"
echo "check: irrelevant task skips the LLM and exits normally"

# missing key: one line error, non-zero exit, no traceback (unique model name so no cache hit)
if env -u GROQ_API_KEY $PY query.py "$TASK" --graph tests/graph.json --answer --model offline-test-no-cache 2> "$TMP/err.txt" > /dev/null; then
  echo "FAIL: --answer without a key should exit non-zero"; exit 1
fi
[ "$(wc -l < "$TMP/err.txt")" -eq 1 ] && grep -q "GROQ_API_KEY is not set" "$TMP/err.txt" && ! grep -q Traceback "$TMP/err.txt"
echo "check: missing GROQ_API_KEY gives a one line error and non-zero exit"

# --baseline without --answer is rejected
if $PY query.py "$TASK" --graph tests/graph.json --baseline > /dev/null 2>&1; then
  echo "FAIL: --baseline without --answer should be rejected"; exit 1
fi
echo "check: --baseline requires --answer"
$PY token_demo.py "time course differential expression for bulk RNA seq" --graph tests/graph.json
echo "OFFLINE SMOKE TEST PASSED"
