# Verification 5 — unit tests

Pure-Python unit tests over the pipeline's logic. **No Docker, no OncoKB token and no reference
files are needed** — the suite runs in any standard Python environment in about fifteen
seconds, which is what makes it the layer to run on every change.

```bash
python3 -m pytest tests/ -q                      # from the repository root
bash tests/verification5/run_verification5.sh    # or through the runner
bash tests/verification5/run_verification5.sh --coverage
```

See [`tests/README.md`](../README.md) for how this fits with the other layers.

## What is tested

| Script | Functions tested |
|--------|-----------------|
| `vcf2table.py` | `calculate_end` (all variant classes), `convert_hgvsp_short` (3→1 letter AA conversion), `load_nm_transcripts` (version stripping, edge cases) |
| `oncokb2.0.py` | `get_cancer_from_filename`, `clean_value`, `stringify_list`, `_extract_one_letter_protein`, `classify_variant` (all SVTYPE + MantaID combinations), `map_svtype_to_cna`, `load_preferred_transcripts`, `get_csq_index`, `parse_csq_format` |
| `post_analysis.py` | `load_field_config`, `resolve_field_meta` (exact + wildcard pattern), `standardize_format_column`, `normalize_format_fields`, `add_vaf_column`, `clean_column_values`, `calculate_end_position`, `drop_columns`, `add_annotation_flags` |
| `svig_uk_classifier.py` | every evidence code against the guideline text, the scoring thresholds and the combination restrictions (211 tests) |
| `vcf_metadata.py` | harvesting field provenance from the run's own VCF headers, precedence against `Config.yaml`, and the five consistency checks |
| `check_reference.py` | reading a FASTA through its `.fai`, which records are checkable, and detection of strand flips, off-by-one REFs and a wrong assembly |
| `verify_local_sources.py` | the comparison logic: contig naming, list separators, rounding tolerance, flags against numbers, and the GENIE recomputation |
| `verify_reference_files.py` | the reference-integrity check: the fused-header defect found in the lab's CIViC VCF, the bootstrapping hazard (a manifest generated from a corrupt directory must not bless it), truncation and error-page stubs, plain gzip where bgzip is required, stale and mismatched indexes, `.fai` consistency, required versus optional sources, and the exit statuses `entrypoint.sh` switches on |

The ten largest files, which between them hold just over half the suite: `test_svig_uk_classifier`
211, `test_verify_local_sources` 129, `test_no_sensitive_data` 100, `test_post_analysis` 83,
`test_oncokb` 70, `test_annotation_flags` 63, `test_vcf2table` 50, `test_docs_name_real_things` 49,
`test_verify_reference_files` 49, `test_docs_claims` 47. There are 37 files in all; for the rest,
run `python3 -m pytest tests/verification5 --collect-only -q`. (An earlier version of this list
read as exhaustive, named thirteen files summing to 746, and included `test_multi_transcript`,
which lives in `tests/` rather than here.)

**1,334 tests: 1,332 pass, one skipped, one expected failure.** `python3 -m pytest tests/` adds `tests/test_multi_transcript.py` for 1,354 in all. Real variants from the verification1 dataset (NRAS Q61R, IDH1 R132H, PIK3CA E545K/H1047R, BRAF V600E, TP53 R175H/R248W, EGFR exon 19 deletion) are used as parametrised ground-truth cases.

## Code coverage

Coverage is measured over the pure-Python lines of each script. Lines excluded from coverage are those that require Docker, a live OncoKB API connection, or a real VCF file to execute (the main pipeline loops — `annotate_vcf`, `merge_maf_files`, `main` — and the HTTP query functions).

| Script | Statements | Covered | **Coverage** |
|--------|-----------|---------|--------------|
| `vcf2table.py` | 216 | 40 | **19%** |
| `oncokb2.0.py` | 401 | 122 | **30%** |
| `post_analysis.py` | 342 | 108 | **32%** |
| **Total** | **959** | **270** | **28%** |

The uncovered lines are concentrated in three pipeline orchestrators (`main`, `annotate_vcf`, `merge_maf_files`) and the OncoKB HTTP query functions. These are exercised end-to-end by verifications 1–4. The unit tests cover **100% of the pure, stateless logic** that can be tested without external infrastructure.

To reproduce the coverage report:

```bash
cd tests/verification5
python3 -m pytest . --cov=../../scripts --cov-report=term-missing
# HTML report (open coverage_html/index.html in a browser):
python3 -m pytest . --cov=../../scripts --cov-report=html:../../coverage_html
```

---

---

The 49 dbNSFP columns, the GENIE aggregates and every other annotated value are checked by a
different layer — against the files they were annotated from, not against this suite's
expectations. See [`tests/verify_local_sources.py`](../verify_local_sources.py) and
[`tests/README.md`](../README.md).
