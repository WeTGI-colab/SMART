#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# run_verification3.sh — Transcript prioritisation impact verification
#
# Runs the SMART pipeline three times on the same VCF: once per preferred-transcript
# file, then once with both files combined. The first two are compared against each
# other to show that the whitelist changes the annotation. The third puts two
# accessions per gene in a single run, where one genomic change has to produce one
# row per preferred transcript without the verdict changing between them.
#
# Usage:
#   export ONCOKB_TOKEN="<your-token>"
#   bash tests/verification3/run_verification3.sh
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "$SCRIPT_DIR/../.." && pwd)"

IMAGE="${SMART_IMAGE:-monkiky/smart:latest}"
REFS_DIR="${REFS_DIR:-/Volumes/ExternalSSD/refs}"
TOKEN="${ONCOKB_TOKEN:-}"

OUTPUT_A="$SCRIPT_DIR/output_A"
OUTPUT_B="$SCRIPT_DIR/output_B"
OUTPUT_AB="$SCRIPT_DIR/output_AB"

mkdir -p "$OUTPUT_A" "$OUTPUT_B" "$OUTPUT_AB"

echo "================================================================"
echo "RUN A — Transcript set A (clinically preferred)"
echo "  EGFR: NM_005228.5  → p.Leu858Arg"
echo "  TP53: NM_000546.6  → p.Arg175His"
echo "  CNA:  NM_058195.4  → CDKN2A"
echo "================================================================"

docker run --rm \
  -v "$SCRIPT_DIR":/data \
  -v "$OUTPUT_A":/output \
  -v "$REFS_DIR":/refs:ro \
  "$IMAGE" \
  "$TOKEN" \
  --transcripts-file /data/transcripts_A.txt \
  --ref-dir /refs \
  --config /data/Config.yaml \
  --input-dir /data \
  --output-dir /output \
  --no-liftover \
  --keep-tmp 2>&1 | tee "$OUTPUT_A/smart_A.log"

echo ""
echo "================================================================"
echo "RUN B — Transcript set B (alternative — demonstrates impact)"
echo "  EGFR: NM_001346897.2  → p.Leu813Arg  (wrong position for OncoKB)"
echo "  TP53: NM_001126115.2  → p.Arg43His   (completely different residue)"
echo "  CNA:  NM_004936.4     → CDKN2B       (different gene reported)"
echo "================================================================"

docker run --rm \
  -v "$SCRIPT_DIR":/data \
  -v "$OUTPUT_B":/output \
  -v "$REFS_DIR":/refs:ro \
  "$IMAGE" \
  "$TOKEN" \
  --transcripts-file /data/transcripts_B.txt \
  --ref-dir /refs \
  --config /data/Config.yaml \
  --input-dir /data \
  --output-dir /output \
  --no-liftover \
  --keep-tmp 2>&1 | tee "$OUTPUT_B/smart_B.log"

echo ""
echo "================================================================"
echo "RUN AB — Both transcript sets at once (one change, two transcripts)"
echo "  Each gene appears on two preferred accessions, so one genomic"
echo "  change produces two rows. They must disagree on the protein"
echo "  change and agree on the OncoKB verdict."
echo "  FGFR1 is the mirror case: OncoKB curates NM_001174067, not MANE."
echo "================================================================"

docker run --rm \
  -v "$SCRIPT_DIR":/data \
  -v "$OUTPUT_AB":/output \
  -v "$REFS_DIR":/refs:ro \
  "$IMAGE" \
  "$TOKEN" \
  --transcripts-file /data/transcripts_AB.txt \
  --ref-dir /refs \
  --config /data/Config.yaml \
  --input-dir /data \
  --output-dir /output \
  --no-liftover \
  --keep-tmp 2>&1 | tee "$OUTPUT_AB/smart_AB.log"

echo ""
echo "================================================================"
echo "VERIFICATION — Comparing annotations between runs"
echo "================================================================"

MAF_A="$OUTPUT_A/output/Final_result_tier1.maf"
MAF_B="$OUTPUT_B/output/Final_result_tier1.maf"

python3 "$SCRIPT_DIR/verify.py" \
  --maf-a  "$MAF_A" \
  --maf-b  "$MAF_B" \
  --transcripts-a "$SCRIPT_DIR/transcripts_A.txt" \
  --transcripts-b "$SCRIPT_DIR/transcripts_B.txt" \
  --output "$SCRIPT_DIR/results.tsv"
