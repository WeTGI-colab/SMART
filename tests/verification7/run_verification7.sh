#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# run_verification7.sh — one variant, several preferred transcripts, one run
#
# verification3 runs the pipeline twice with one transcript per run. This runs it
# once with four EGFR accessions in a single whitelist, which is the behaviour the
# manuscript claims and the only one the suite did not exercise end to end.
#
# Usage:
#   export ONCOKB_TOKEN="<your-token>"
#   bash tests/verification7/run_verification7.sh
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
IMAGE="${SMART_IMAGE:-monkiky/smart:latest}"
REFS_DIR="${REFS_DIR:-/Volumes/ExternalSSD/refs}"
TOKEN="${ONCOKB_TOKEN:-}"
OUTPUT="$SCRIPT_DIR/output"

mkdir -p "$OUTPUT"

echo "================================================================"
echo "chr7:55191822 T>G  —  one variant, four EGFR accessions"
echo "  NM_005228.5     p.Leu858Arg   MANE Select, OncoKB's curated transcript"
echo "  NM_001346897.2  p.Leu813Arg"
echo "  NM_001346900.2  p.Leu805Arg"
echo "  NM_001346941.2  p.Leu591Arg"
echo "================================================================"

docker run --rm \
  -v "$SCRIPT_DIR":/data \
  -v "$OUTPUT":/output \
  -v "$REFS_DIR":/refs:ro \
  "$IMAGE" \
  "$TOKEN" \
  --transcripts-file /data/transcripts_egfr4.txt \
  --ref-dir /refs \
  --config /data/Config.yaml \
  --input-dir /data \
  --output-dir /output \
  --no-liftover \
  --keep-tmp 2>&1 | tee "$OUTPUT/smart.log"

echo ""
python3 "$SCRIPT_DIR/verify.py" \
  --maf "$OUTPUT/output/Final_result_tier1.maf" \
  --output "$SCRIPT_DIR/results.tsv"
