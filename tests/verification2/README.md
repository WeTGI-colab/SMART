# SMART Pipeline — Variant Caller Compatibility Verification 2

## Purpose

This verification set checks that the SMART annotation pipeline can process
VCF files produced by variant callers other than DRAGEN. Four VCFs are used,
all in GRCh38/hg38 coordinates. Three are tumour/normal WGS subsamples of the
SEQC2 benchmark sample (FFG_GZ_T_24h-B vs WGS_IL_N_1), one per caller. The
fourth, `To_test_PISCIS.vcf.gz`, is not from SEQC2 at all: it is a
single-sample tumour-only amplicon VCF called by Pisces 5.2.10, and it is here
because Pisces writes `VF` where the others write `AF`.

## Variant callers tested

Record and PASS counts below were counted from the committed files.

| VCF file | Caller | Sample type | FILTER field | Records | PASS variants | Notes |
|---|---|---|---|---|---|---|
| `FFG_GZ_T_24h-B_VS_WGS_IL_N_1.bwa.muTect2.subsample.vcf.gz` | GATK MuTect2 | Tumour/Normal WGS | `t_lod_fstar` / `PASS` | 8,922 | 1,356 | TUMOR column before NORMAL |
| `FFG_GZ_T_24h-B_VS_WGS_IL_N_1.bwa.strelka.subsample.vcf.gz` | Illumina Strelka | Tumour/Normal WGS | `LowEVS` / `PASS` | 232 | 1 | NORMAL column before TUMOR |
| `FFG_GZ_T_24h-B_VS_WGS_IL_N_1.bwa.somaticSniper.subsample.vcf.gz` | SomaticSniper | Tumour/Normal WGS | `.` (no PASS) | 1,751 | 0 | Requires `--no-pass` flag |
| `To_test_PISCIS.vcf.gz` | Pisces 5.2.10 | Tumour-only amplicon | `q30` / `LowDP` / `PASS` | 6 | 4 | Single sample, `VF` instead of `AF` |

The Strelka subsample carries one PASS record: 230 of its 232 records are
`LowEVS` and one is `LowEVS;LowDepth`. That is enough to show the PASS filter
works on a Strelka file, but if you want more than one annotated variant out
of it, run it with `--no-pass`.

The Pisces VCF's header was reduced to the lines the verification needs. The
caller's own command line and a local reference path were taken out, because
they named an internal file path and the sequencing run the file came from.
The variant records are untouched, so the counts above still describe the
original.

## What to check in the output

For each caller verify:

- **Pipeline completes** without errors
- **Tier 1 MAF produced** and passes `tests/verify_maf.py` structural checks
- **VEP annotation** assigns gene, consequence, and HGVS protein change
- **OncoKB annotation** runs correctly regardless of FORMAT structure
- **PASS filter** — MuTect2, Strelka, and Pisces annotate only PASS variants;
  SomaticSniper requires `--no-pass` because it reports `.` instead of `PASS`
- **Sample name** extracted correctly from each filename

## How to run

### MuTect2 and Strelka (PASS filter on, run together)

```bash
docker run --rm \
  -v /path/to/SMART/tests/verification2:/data \
  -v /path/to/SMART/tests/verification2/output:/output \
  -v /path/to/refs:/refs:ro \
  monkiky/smart:2.1.2 \
  "$ONCOKB_TOKEN" \
  --transcripts-file /data/transcripts.txt \
  --ref-dir /refs \
  --config /data/Config.yaml \
  --input-dir /data \
  --output-dir /output \
  --no-liftover \
  --keep-tmp 2>&1 | tee /path/to/SMART/tests/verification2/output/smart.log
```

### SomaticSniper (PASS filter off)

```bash
docker run --rm \
  -v /path/to/SMART/tests/verification2:/data \
  -v /path/to/SMART/tests/verification2/output:/output \
  -v /path/to/refs:/refs:ro \
  monkiky/smart:2.1.2 \
  "$ONCOKB_TOKEN" \
  --transcripts-file /data/transcripts.txt \
  --ref-dir /refs \
  --config /data/Config.yaml \
  --input-dir /data \
  --output-dir /output \
  --no-liftover \
  --no-pass \
  --keep-tmp 2>&1 | tee /path/to/SMART/tests/verification2/output/smart_nopass.log
```

### Verify MAF output

```bash
for maf in /path/to/SMART/tests/verification2/output/output/*.maf; do
  echo "--- $maf ---"
  python3 /path/to/SMART/tests/verify_maf.py "$maf"
done
```
