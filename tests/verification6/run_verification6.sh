#!/usr/bin/env bash
# ==============================================================================
# run_verification6.sh — run the same six variants pan-cancer and with a tumour type
#
# Two runs over identical variants. The only difference is whether SMART is told the
# tumour type, which is the whole point: OncoKB's answer for the same variant changes by
# tumour type, so if the tumour type reaches OncoKB the two runs must differ, and if it
# does not they will be identical. verify.py then compares both against the live API.
#
#   run 1  verification6_pan.vcf   no tumour type at all
#   run 2  verification6_aml.vcf   --tumour-type AML, and a per-variant TUMOUR_TYPE=AML
#                                  in INFO, so both routes are exercised at once
#
# Six variants per run, so this costs twelve OncoKB queries plus two VEP passes -- cheap
# enough to run on its own while iterating:
#
#   bash tests/run_all_verifications.sh --only verification6 --refs <dir>
#
# Environment: SMART_IMAGE, REFS_DIR, ONCOKB_TOKEN (all required; the runner sets them).
# ==============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
IMAGE="${SMART_IMAGE:-monkiky/smart:latest}"
REFS="${REFS_DIR:?REFS_DIR is not set}"
TOKEN="${ONCOKB_TOKEN:?ONCOKB_TOKEN is not set}"

[[ -d "$REFS" ]] || { echo "ERROR: reference directory not found: $REFS" >&2; exit 2; }

run_one() {
    local name="$1" vcf="$2"; shift 2
    local stage out
    stage="$HERE/.stage_$name"
    out="$HERE/output_$name"
    rm -rf "$stage" "$out"; mkdir -p "$stage" "$out"

    cp "$HERE/$vcf.gz" "$stage/"
    [[ -f "$HERE/$vcf.gz.tbi" ]] && cp "$HERE/$vcf.gz.tbi" "$stage/"
    cp "$HERE/Config.yaml" "$stage/Config.yaml"
    cp "$HERE/verification6_transcripts.txt" "$stage/transcripts.txt"

    echo ""
    echo ">>> verification6/$name : $vcf  $*"
    docker run --rm \
        -v "$stage:/data" \
        -v "$out:/results" \
        -v "$REFS:/refs:ro" \
        "$IMAGE" \
        "$TOKEN" \
        --config /data/Config.yaml \
        --ref-dir /refs \
        --input-dir /data \
        --output-dir /results \
        --transcripts-file /data/transcripts.txt \
        --no-liftover \
        --keep-tables \
        "$@" 2>&1 | tee "$out/run.log" | grep -E '^>>>|ERROR|WARNING' || true

    local maf="$out/output/Final_result_tier1.maf"
    if [[ ! -s "$maf" ]]; then
        echo "ERROR: $name produced no $maf -- see $out/run.log" >&2
        return 1
    fi
    echo "    wrote $maf"
    rm -rf "$stage"
}

# The pan-cancer run gets no tumour type by any route.
run_one pan verification6_pan.vcf

# The tumour-type run gets it two ways at once, on purpose. If only the flag were used, a
# regression in the per-variant column would go unnoticed, and vice versa. They agree here
# (both say AML), so the run is well defined either way; verification6 is about whether the
# value reaches OncoKB at all, not about which route wins. The precedence between the two
# is a separate question and belongs in its own test.
run_one aml verification6_aml.vcf --tumour-type AML

echo ""
echo ">>> verification6: comparing both runs against the OncoKB API"
python3 "$HERE/verify.py" \
    --pan-maf "$HERE/output_pan/output/Final_result_tier1.maf" \
    --aml-maf "$HERE/output_aml/output/Final_result_tier1.maf" \
    --results "$HERE/results.tsv" \
    --token "$TOKEN"
