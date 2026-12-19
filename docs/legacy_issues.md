# Issues from before this repository

Most of SMART was developed in a repository that is no longer reachable. When the code moved
here on 26 October 2026 it arrived as a single squashed commit, and the issue tracker did not
come with it — but the comments, the CHANGELOG and several of the docs were already written
against those issue numbers, and they refer to them in the middle of sentences that would not
survive having the reference cut out.

So the numbers stay, and they point here. Each one is listed below with what it was about,
taken from what the repository itself records about it. This page exists so that:

- no reference in the code or the docs links to a page that returns 404;
- a reader who hits `#14` in a comment can find out what `#14` was without leaving the
  repository;
- **nothing here collides with the issue tracker of this repository**, which starts at `#1`
  and is unrelated. A legacy number and a current issue number with the same digits are two
  different things. Current issues are linked as full URLs; legacy ones link to this page.

Where the resolution is recorded in [`CHANGELOG.md`](../CHANGELOG.md), that is the fuller
account — this table is an index, not a replacement.

## The numbers

| | What it was | Where it is discussed |
|---|---|---|
| <a id="2"></a>**#2** | SpliceAI's precomputed tables carry no transcript at all — one score per gene, computed on GENCODE v24 canonical of December 2015. The reason `compute` is the default mode. | `CHANGELOG.md` 2.1.0, `docs/transcript_specificity.md`, `docs/spliceai_local.md` |
| <a id="4"></a>**#4** | Reading a SMART MAF with `comment="#"` truncates the row at the first in-cell `#`. On verification1's output that discards up to 641 of the 1,167 columns, on 30 of the 45 rows. (The figures first recorded here -- 895 of 1,035 on 16 of 22 -- were measured on the 22-record fixture this cohort replaced; see issue 19.) Count the leading `#` lines and pass `skiprows` instead. | `README.md`, `CHANGELOG.md` |
| <a id="14"></a>**#14** | Synonymous and intronic variants with strong SpliceAI evidence were being dropped by filters before anyone read the evidence. Solved together with #15 by `ANNOTATION_FLAGS`. | `docs/annotation_flags.md`, `CHANGELOG.md` 2.1.0 |
| <a id="15"></a>**#15** | The two TERT promoter hotspots (`5:1295113 G>A`, `5:1295135 G>A`) were annotated correctly as `5'Flank` and then filtered out as `MODIFIER`. Same mechanism as #14. Later added to the test cohort so the claim is verified rather than asserted. | `docs/annotation_flags.md`, `CHANGELOG.md` |
| <a id="16"></a>**#16** | Column description, source and version came from `Config.yaml` by hand and had drifted — `hotspot` credited to Cancer Hotspots when the caller writes it, `FractionInformativeReads` to Manta when DRAGEN writes it. Provenance is now read from the VCF headers (`scripts/vcf_metadata.py`). | `docs/field_provenance.md`, `CHANGELOG.md` |
| <a id="19"></a>**#19** | Three of `verification1`'s records carried a REF allele that does not exist at that position in GRCh38, so the suite had been verifying the wrong variants. `GNAQ_Q209L` and `DICER1_E1705K` were written on the gene's strand instead of the genome's; `EGFR_del19` had no anchor base. Figures published from the old fixture do not carry over. | `README.md`, `CHANGELOG.md`, `docs/annotation_flags.md` |
| <a id="20"></a>**#20** | dbNSFP returns multi-transcript values with nothing marking which one is ours, and its positional conservation scores are unreachable for non-missense variants. Partly addressed by #29. | `tests/README.md` |
| <a id="21"></a>**#21** | The O2 cryptic-site check fires on an acceptor gain at +1 bp, which is the model re-detecting the junction the variant destroys rather than an alternative site. Three TET2 variants move from Likely Oncogenic to VUS because of it. Masking does not prevent it; the rule is wrong independently of SpliceAI mode. **Still open.** | `CHANGELOG.md` 2.1.0, `docs/spliceai_local.md` |
| <a id="22"></a>**#22** | Companion to #2: SpliceAI mode and masking should be selectable rather than implied by which reference files happen to be present. Became `--spliceai compute\|lookup` and `--spliceai-mask 0\|1`. | `CHANGELOG.md` 2.1.0 |
| <a id="24"></a>**#24** | CIViC appeared to be missing records; the verifier blamed a stale snapshot. The real cause is that VEP matches CIViC with `exact` matching, so a symbolic ALT can never match. The "38% of records carry a symbolic ALT" figure turned out to be a property of a stale build artefact, not of what the builder produces. | `CHANGELOG.md` |
| <a id="25"></a>**#25** | `verification3` had been failing since SMART 2.0 landed, and its failure silently aborted the rest of the suite. Its expectations were written in the first commit and recorded 1.x behaviour, where a variant on a transcript at a different protein position came back `Unknown` from OncoKB. | `CHANGELOG.md`, `docs/transcript_specificity.md` |
| <a id="26"></a>**#26** | Columns that no variant can fill as the pipeline runs today — chiefly everything needing a tumour-type query, which SMART does not make. The 38 expected failures `verification6` reports. **Still open.** | `scripts/audit_empty_columns.py`, `tests/run_all_verifications.sh` |
| <a id="27"></a>**#27** | The OncoKB annotator's `append_annotation_to_file` ended with `rowstr.encode('ascii', 'ignore').decode('ascii')`, deleting every non-ASCII character from every row it wrote — and it rewrites the whole MAF, so the loss was not confined to OncoKB's own columns. 430 characters across 18 kinds. Removed at build time. | `Dockerfile`, `CHANGELOG.md` |
| <a id="28"></a>**#28** | The dbNSFP VEP plugin returns nothing for splice, intronic or synonymous variants however much the source file holds at that position, because of the `INCLUDE_SO` filter in the plugin itself. The plugin takes `consequence=ALL` to widen it; whether SMART should pass that was the open question. **Still open.** | `tests/verify_local_sources.py` |
| <a id="29"></a>**#29** | The dbNSFP plugin ran without `transcript_match=1`, so every cell kept every transcript's value, `&`-separated, with nothing marking the reported one. 550 cells across 25 columns on the test cohort. Now `--dbnsfp-transcript-match 0\|1`, default 1. | `CHANGELOG.md`, `scripts/transcript_provenance.py` |
| <a id="31"></a>**#31** | O8 was recorded as "not met" for genes it had never been looked up for: the gnomAD constraint table covers 22 autosomes only, so every X-linked tumour suppressor — ATRX, KDM6A, BCOR, STAG2, DDX3X, PHF6, GATA1, BTK, AR — returned nothing. Upstream has since published the sex chromosomes; taking them up recalibrates the autosomes too, so it is a revalidation rather than a file swap. | `CHANGELOG.md`, `Config.yaml` |
| <a id="32"></a>**#32** | The OncoKB annotator was cloned unpinned, so two images carrying the same SMART version could annotate differently and a collaborator's bug report could not be reproduced from the version they named. Now pinned at `77521cd` with the commit asserted after checkout. The same report also exposed an `End_Position` bug that had been fixed one stage too late. | `Dockerfile`, `CHANGELOG.md` |
| <a id="33"></a>**#33** | A multi-allelic VCF record loses its allele fraction and every allele count, silently. `AD=55,23` gives VAF 0.295; `AD=30,23,25` gives `NaN` for `VAF`, `t_ref_count`, `t_alt_count` and `t_depth`. Empty is the right answer while the allele is unresolved, but it is now warned about at read time instead of being silent. | `CHANGELOG.md`, `scripts/post_analysis.py` |
| <a id="36"></a>**#36** | The per-entry prognostic detail — which tumour type, which alterations, which PMIDs sit behind a `LEVEL_Px1` — reaches no delivered tier. MafAnnotator writes no `PROG_{i}_*` columns, `oncokb2.0.py` writes only the level and the summary, and all three raw columns are `tier: drop`. Measured: populated on 11 of 45 rows. **Still open.** | `scripts/post_analysis.py` |

## Numbers not listed

Nothing in this repository refers to the other numbers in that range, so there is nothing to
record about them. Their absence here is not a claim that they did not exist.
