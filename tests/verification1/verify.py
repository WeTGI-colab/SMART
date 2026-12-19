#!/usr/bin/env python3
"""
SMART pipeline verification — VEP + OncoKB + CIViC field-level comparison.

Runs verifications against a Final_result_tier1.maf and reports PASS /
MISMATCH for every checked field.  Results are written to a single TSV with a
'Module' column so downstream analysis is easy.

Usage:
    # Run all modules (default)
    python tests/verification1/verify.py \
        --maf  tests/verification1/output/output/Final_result_tier1.maf \
        --token $ONCOKB_TOKEN \
        --output results.tsv

    # Run only OncoKB
    python tests/verification1/verify.py \
        --maf tests/verification1/output/output/Final_result_tier1.maf \
        --token $ONCOKB_TOKEN \
        --modules oncokb

    # Run only VEP (no token needed)
    python tests/verification1/verify.py \
        --maf tests/verification1/output/output/Final_result_tier1.maf \
        --modules vep

    # Run only CIViC (no token needed)
    python tests/verification1/verify.py \
        --maf tests/verification1/output/output/Final_result_tier1.maf \
        --modules civic

    # Limit to specific variant IDs
    python tests/verification1/verify.py \
        --maf ... --token ... \
        --ids BRAF_V600E IDH1_R132H MantaDUP:ERBB2_AMP

Exit code 1 on a MISMATCH, which is the only result SMART is responsible for.
A COVERAGE_GAP or an unanswered query exits 0 and says so in the result line: the
run checked less than a clean one did, but nothing it checked disagreed.

Fields NOT checked (require local databases/plugins not available via REST API):
  gnomAD*, ClinVar*, SpliceAI*, REVEL, LOEUF, CancerHotspots*

Modules:
  oncokb  — 23 fields compared against live OncoKB API (requires token)
  vep     — 14 fields compared against Ensembl REST API (no token needed)
  civic   — 4 key fields compared against live CIViC API (no token needed)
            COVERAGE_GAP reported when CIViC has data but MAF is empty
            PASS expected for variants whose GRCh38 coords match the CIViC VCF snapshot

CIViC note: CIViC annotation in SMART comes from a static VEP plugin VCF
snapshot (civic_grch38.vcf.gz).  The snapshot is built from the nightly
VariantSummaries TSV by get_ref/civic_formating.py using pyliftover to
convert GRCh37 → GRCh38 (the TSV only provides GRCh37 coords since 2025).

Variants expected to have full CIViC annotation (PASS) after pipeline run:
  BRAF     V600E    chr7:140753336  A>T   CIViC id=12
  EGFR     L858R    chr7:55191822   T>G   CIViC id=33
  EGFR     T790M    chr7:55181378   C>T   CIViC id=34
  EGFR     G719S    chr7:55174014   G>A   CIViC id=29 (if added)
  KRAS     G12D     chr12:25245350  C>T   CIViC id=79
  KRAS     G12C     chr12:25245351  C>A   CIViC id=76
  KRAS     G13D     chr12:25245347  C>T   CIViC id=81
  IDH1     R132H    chr2:208248388  C>T   CIViC id=420
  NRAS     Q61R     chr1:114713908  T>C   CIViC id=96
  PIK3CA   H1047R   chr3:179234297  A>G   CIViC id=107
  PIK3CA   E545K    chr3:179218303  G>A   CIViC id=104
  TP53     R175H    chr17:7675088   C>T   CIViC id=116
  TP53     R248W    chr17:7674221   G>A   CIViC id=118
"""

import argparse
import re
import sys
import time
import urllib.parse
from collections import defaultdict
from pathlib import Path

import pandas as pd
import requests

# =============================================================================
# Shared utilities
# =============================================================================

def load_maf(path: Path) -> pd.DataFrame:
    with open(path) as fh:
        first = fh.readline()
    skip = 1 if first.startswith("#") else 0
    return pd.read_csv(path, sep="\t", skiprows=skip, dtype=str,
                       low_memory=False).fillna("")


def _norm(v) -> str:
    if v is None:
        return ""
    s = str(v).strip()
    return "" if s in ("nan", "None", "NA", "N/A", ".") else s


def maf_value(row: pd.Series, col: str) -> str:
    return _norm(row.get(col, ""))


def is_cna(row: pd.Series) -> bool:
    vid = str(row.get("ID", ""))
    svtype = str(row.get("SVTYPE", ""))
    return (vid.startswith("MantaDUP:") or vid.startswith("MantaDEL:")
            or svtype in ("DUP", "DEL"))


def print_coverage_report(results: list, field_map: list,
                           skip_sentinel_fields: set,
                           hints: dict, field_map_width: int = 3) -> None:
    """
    Print a coverage summary.
    field_map_width: number of elements per FIELD_MAP tuple (3 for OncoKB, 4 for VEP).
    """
    field_data = defaultdict(list)
    for r in results:
        if r.get("MAF_Field") in skip_sentinel_fields:
            continue
        field_data[r["MAF_Field"]].append((r["MAF_Value"], r["API_Value"]))

    untestable, tested = [], []
    for entry in field_map:
        maf_col = entry[0]
        pairs = field_data.get(maf_col, [])
        if any(mv or av for mv, av in pairs):
            tested.append(maf_col)
        else:
            untestable.append(maf_col)

    print(f"\n{'─'*60}")
    print("FIELD COVERAGE REPORT")
    print(f"{'─'*60}")
    print(f"  Tested (≥1 variant had data):  {len(tested)}")
    for f in tested:
        print(f"    ✓ {f}")
    if untestable:
        print(f"\n  UNTESTABLE (always empty in MAF + API): {len(untestable)}")
        for f in untestable:
            hint = hints.get(f, "No hint available.")
            print(f"    ○ {f}")
            print(f"        → {hint}")
    print(f"{'─'*60}")


# =============================================================================
# OncoKB verification
# =============================================================================

ONCOKB_BASE = "https://www.oncokb.org/api/v1"
REF_GENOME  = "GRCh38"

# --- helpers ---

def _str(v):
    return "" if v is None else str(v).strip()

def _bool_str(v):
    if v is True:  return "True"
    if v is False: return "False"
    return ""

def _treatments_by_level(data, level):
    drugs = []
    for t in (data.get("treatments") or []):
        if t.get("level") == level:
            for d in t.get("drugs", []):
                name = d.get("drugName", "")
                if name and name not in drugs:
                    drugs.append(name)
    return ",".join(drugs)

def _normalise_drugs(val: str) -> set:
    if not val:
        return set()
    drugs = set()
    for part in val.replace("+", ",").split(","):
        name = part.strip()
        if name:
            drugs.add(name.lower())
    return drugs

DRUG_FIELDS = {
    "LEVEL_1", "LEVEL_2", "LEVEL_3A", "LEVEL_3B", "LEVEL_4", "LEVEL_R1", "LEVEL_R2",
}

# (maf_col, api_extractor, label)
ONCOKB_FIELD_MAP = [
    # NOTE: ONCOKB_LAST_UPDATE / ONCOKB_DATA_VERSION excluded — MafAnnotator
    # (batch endpoint) and byProteinChange (single endpoint) return slightly
    # different timestamps for the same variant. API endpoint difference, not a
    # pipeline bug.
    ("ONCOKB_ALLELE_EXIST",     lambda d: _bool_str(d.get("alleleExist")),                         "alleleExist"),
    ("ONCOKB_GENE_SUMMARY",     lambda d: _str(d.get("geneSummary")),                              "geneSummary"),
    ("ONCOKB_HOTSPOT",          lambda d: _bool_str(d.get("hotspot")),                             "hotspot"),
    # "vus", lower case: the API's own key. This read "VUS" and so compared an empty string
    # against an empty column -- the pipeline had the same typo, so the two agreed on nothing
    # and the check passed for years. Fixing only one side turns 32 rows into mismatches,
    # which is how this was found. See the CHANGELOG entry on ONCOKB_VUS.
    ("ONCOKB_VUS",              lambda d: _bool_str(d.get("vus")),                                 "vus"),
    ("ONCOKB_highestFdaLevel",  lambda d: _str(d.get("highestFdaLevel") or ""),                    "highestFdaLevel"),
    ("ONCOKB_VARIANT_SUMMARY",  lambda d: _str(d.get("variantSummary")),                           "variantSummary"),
    ("GENE_IN_ONCOKB",          lambda d: _bool_str(d.get("geneExist")),                           "geneExist"),
    ("VARIANT_IN_ONCOKB",       lambda d: _bool_str(d.get("variantExist")),                        "variantExist"),
    ("MUTATION_EFFECT",         lambda d: _str((d.get("mutationEffect") or {}).get("knownEffect")), "mutationEffect.knownEffect"),
    # MUTATION_EFFECT_CITATIONS: MafAnnotator includes abstracts + extra PMIDs
    # beyond what the single endpoint returns — subset only. Skipped.
    ("ONCOGENIC",               lambda d: _str(d.get("oncogenic")),                                "oncogenic"),
    ("LEVEL_1",                 lambda d: _treatments_by_level(d, "LEVEL_1"),                      "treatments LEVEL_1"),
    ("LEVEL_2",                 lambda d: _treatments_by_level(d, "LEVEL_2"),                      "treatments LEVEL_2"),
    ("LEVEL_3A",                lambda d: _treatments_by_level(d, "LEVEL_3A"),                     "treatments LEVEL_3A"),
    ("LEVEL_3B",                lambda d: _treatments_by_level(d, "LEVEL_3B"),                     "treatments LEVEL_3B"),
    ("LEVEL_4",                 lambda d: _treatments_by_level(d, "LEVEL_4"),                      "treatments LEVEL_4"),
    ("LEVEL_R1",                lambda d: _treatments_by_level(d, "LEVEL_R1"),                     "treatments LEVEL_R1"),
    ("LEVEL_R2",                lambda d: _treatments_by_level(d, "LEVEL_R2"),                     "treatments LEVEL_R2"),
    # HIGHEST_LEVEL includes resistance levels in ranking (R1 > L4) — not
    # directly comparable to any single API field. Skipped.
    ("HIGHEST_SENSITIVE_LEVEL",  lambda d: _str(d.get("highestSensitiveLevel")),                   "highestSensitiveLevel"),
    ("HIGHEST_RESISTANCE_LEVEL", lambda d: _str(d.get("highestResistanceLevel")),                  "highestResistanceLevel"),
    ("ONCOKB_DIAG_LVL",          lambda d: _str(d.get("highestDiagnosticImplicationLevel") or ""), "highestDiagnosticImplicationLevel"),
    ("ONCOKB_PROG_LVL",          lambda d: _str(d.get("highestPrognosticImplicationLevel") or ""), "highestPrognosticImplicationLevel"),
    ("ONCOKB_diagnosticSummary", lambda d: _str(d.get("diagnosticSummary")),                       "diagnosticSummary"),
    ("ONCOKB_prognosticSummary", lambda d: _str(d.get("prognosticSummary")),                       "prognosticSummary"),
]

ONCOKB_COVERAGE_HINTS = {
    "ONCOKB_diagnosticSummary": (
        "Always empty when querying without a tumorType. The API returns "
        "highestDiagnosticImplicationLevel (ONCOKB_DIAG_LVL) pan-cancer, but "
        "diagnosticSummary text is only populated for a specific tumor type. "
        "Variants in this dataset that HAVE a DIAG level: IDH1 R132H (Dx2), "
        "BRAF V600E (Dx2), NRAS Q61R (Dx2), KRAS G12D/G13D (Dx2), CDKN2A_DEL (Dx2), "
        "PTEN R130* (Dx3). To test, re-query with e.g. tumorType=Glioma for IDH1 R132H."
    ),
    "ONCOKB_prognosticSummary": (
        "Always empty when querying without a tumorType. Same reason as "
        "diagnosticSummary. Variants with PROG level: IDH1 R132H (Px2), "
        "NRAS Q61R (Px1), TP53 R175H (Px1). To test, re-query with a specific tumor type."
    ),
    "LEVEL_3B": (
        "Cannot be populated by any variant while the pipeline queries pan-cancer, so do "
        "not try to fix this by adding variants. LEVEL_3B means 'FDA-approved drug in "
        "another indication', which only exists relative to a stated tumour type. Measured: "
        "BRAF V600E returns levels 1,2,3A,4 pan-cancer and 1,2,3B for Colorectal; ERBB2 "
        "V777L returns 1,2,3A,4 pan-cancer and 3B for Colorectal. 66 variants probed "
        "pan-cancer across genes where 3B evidence exists, 3B found in none of them. Same "
        "root cause as the two *Summary fields above. See legacy issue 26."
    ),
    "ONCOKB_VUS": (
        "True only for variants OncoKB has curated as a variant of unknown significance, "
        "which the canonical drivers in this dataset are not. CDH1 R63* is one "
        "(oncogenic='Likely Oncogenic', vus=True) if a variant is to be added for it."
    ),
}



# ---------------------------------------------------------------------------
# HTTP with retries
# ---------------------------------------------------------------------------

RETRY_ATTEMPTS = 6
RETRY_STATUSES = {429, 500, 502, 503, 504}


def http_request(method, url, *, retries=RETRY_ATTEMPTS, **kw):
    """One HTTP call, retried on the failures that are the service's and not ours.

    Every call here was a single attempt, which is why a verification run reported a
    varying handful of ERRORs: Ensembl's REST service returns 500 under load and times out,
    and one unlucky moment lost a check that would have succeeded a second later. An ERROR
    is not a disagreement -- the comparison simply never happened -- so it is worth some
    patience to turn it into a real answer.

    Retried: the 5xx family, 429, and the connection and read timeouts. Not retried: 400 and
    404, which are answers -- the service understood the query and has nothing -- and 401 and
    403, which will not improve by asking again.

    `Retry-After` is honoured where the service sends it, because guessing against a rate
    limiter is how a client gets blocked. Otherwise the wait doubles from one second with a
    little jitter, so several clients backing off together do not synchronise.
    """
    import random
    last = None
    for attempt in range(retries):
        try:
            r = requests.request(method, url, **kw)
            if r.status_code in RETRY_STATUSES and attempt < retries - 1:
                wait = r.headers.get("Retry-After")
                try:
                    delay = float(wait) if wait else None
                except ValueError:
                    delay = None
                time.sleep(delay if delay is not None
                           else min(2 ** attempt, 30) + random.uniform(0, 0.4))
                last = f"HTTP {r.status_code}"
                continue
            return r
        except (requests.Timeout, requests.ConnectionError) as e:
            last = type(e).__name__
            if attempt == retries - 1:
                raise
            time.sleep(min(2 ** attempt, 30) + random.uniform(0, 0.4))
    raise requests.RequestException(
        f"{url.split('?')[0]} did not answer after {retries} attempts ({last})")


def http_get(url, **kw):
    return http_request("GET", url, **kw)


def http_post(url, **kw):
    return http_request("POST", url, **kw)


def clean_protein_change(hgvsp_short: str) -> str:
    s = hgvsp_short.strip()
    if ":" in s:
        s = s.split(":")[-1]
    if s.startswith("p."):
        s = s[2:]
    return s


def query_oncokb_mutation(hugo: str, alteration: str, token: str,
                          consequence: str = "") -> dict:
    """Query OncoKB the way MafAnnotator does, consequence included.

    The consequence is not decoration. Without it OncoKB answers only about the literal
    alteration string; with it, it will also resolve a positional or splice
    interpretation. TP53 `T125=` is the case that proved it: `alteration=T125=` alone
    returns `Unknown`, while `alteration=T125=&consequence=Splice_Region` returns
    `Likely Oncogenic` / `Likely Loss-of-function` -- which is what the pipeline's own
    annotation holds, because `AnnotatorCore` sends the consequence from
    `CONSEQUENCE_HEADERS = ['VARIANT_CLASSIFICATION', 'MUTATION_TYPE']`.

    Omitting it made this verifier's query strictly weaker than the pipeline's and then
    report the pipeline as wrong -- a check that fails correct output is as bad as one
    that passes broken output, and costs more, because it trains the reader to ignore
    the two red lines that are always there.
    """
    url = f"{ONCOKB_BASE}/annotate/mutations/byProteinChange"
    params = {"hugoSymbol": hugo, "alteration": alteration,
               "referenceGenome": REF_GENOME}
    if consequence:
        params["consequence"] = consequence
    headers = {"Authorization": f"Bearer {token}", "accept": "application/json"}
    r = http_get(url, params=params, headers=headers, timeout=30)
    r.raise_for_status()
    return r.json()


def query_oncokb_cna(hugo: str, cna_type: str, token: str) -> dict:
    url = f"{ONCOKB_BASE}/annotate/copyNumberAlterations"
    params = {"hugoSymbol": hugo, "copyNameAlterationType": cna_type,
               "referenceGenome": REF_GENOME}
    headers = {"Authorization": f"Bearer {token}", "accept": "application/json"}
    r = http_get(url, params=params, headers=headers, timeout=30)
    r.raise_for_status()
    return r.json()


def compare_oncokb(maf_val: str, api_val: str, maf_col: str) -> str:
    if maf_val == api_val:                        return "PASS"
    if maf_val.lower() == api_val.lower():        return "PASS"
    if maf_col in DRUG_FIELDS:
        if _normalise_drugs(maf_val) == _normalise_drugs(api_val):
            return "PASS"
    return "MISMATCH"


def run_oncokb(df: pd.DataFrame, token: str) -> list:
    results = []
    total_pass = total_mismatch = total_error = 0

    print(f"\n{'#'*60}")
    print("MODULE: OncoKB")
    print(f"{'#'*60}")

    for i, (_, row) in enumerate(df.iterrows()):
        hugo   = str(row.get("Hugo_Symbol", "")).strip()
        vid    = str(row.get("ID", f"row_{i}")).strip()
        hgvsp  = str(row.get("HGVSp_Short", "")).strip()
        sample = str(row.get("Tumor_Sample_Barcode", "")).strip()

        print(f"\n{'─'*60}")
        print(f"[{i+1}/{len(df)}]  {sample}  |  {hugo}  |  {vid}  |  {hgvsp}")

        try:
            if is_cna(row):
                vid_upper = vid.upper()
                cna_type = "AMPLIFICATION" if ("DUP" in vid_upper or "AMP" in vid_upper) else "DELETION"
                print(f"  → CNA query: {hugo} {cna_type}")
                api_data = query_oncokb_cna(hugo, cna_type, token)
            else:
                alteration = clean_protein_change(hgvsp)
                if not alteration:
                    print(f"  SKIP: no protein change for {vid}")
                    continue
                # Variant_Classification, because that is the header MafAnnotator
                # reads (CONSEQUENCE_HEADERS), so the two queries are the same query.
                consequence = str(row.get("Variant_Classification", "") or "").strip()
                print(f"  → Mutation query: {hugo} {alteration}"
                      f"{' [' + consequence + ']' if consequence else ''}")
                api_data = query_oncokb_mutation(hugo, alteration, token, consequence)
            time.sleep(0.2)
        except Exception as exc:
            print(f"  ERROR querying OncoKB: {exc}")
            total_error += 1
            results.append({
                "Module": "OncoKB", "Sample": sample, "Variant_ID": vid,
                "Gene": hugo, "HGVSp": hgvsp, "MAF_Field": "API_CALL",
                "API_Field": "", "MAF_Value": "", "API_Value": "",
                "Result": f"ERROR: {exc}", "Note": "",
            })
            continue

        for maf_col, api_fn, label in ONCOKB_FIELD_MAP:
            maf_val = maf_value(row, maf_col)
            try:
                api_val = _norm(api_fn(api_data))
            except Exception as exc:
                api_val = f"EXTRACT_ERROR:{exc}"

            status = compare_oncokb(maf_val, api_val, maf_col)
            icon   = "✓" if status == "PASS" else "✗"
            print(f"  {icon} {maf_col:<35} MAF={maf_val[:55]!r}  API={api_val[:55]!r}  [{status}]")

            if status == "PASS": total_pass += 1
            else:                total_mismatch += 1

            results.append({
                "Module":      "OncoKB",
                "Sample":      sample,
                "Variant_ID":  vid,
                "Gene":        hugo,
                "HGVSp":       hgvsp,
                "MAF_Field":   maf_col,
                "API_Field":   label,
                "MAF_Value":   maf_val,
                "API_Value":   api_val,
                "Result":      status,
                "Note":        "",
            })

    # Summary
    total = total_pass + total_mismatch + total_error
    print(f"\n{'='*60}")
    print("OncoKB SUMMARY")
    print(f"{'='*60}")
    print(f"  Variants checked:  {len(df)}")
    print(f"  Field checks:      {total}")
    print(f"  PASS:              {total_pass}")
    print(f"  MISMATCH:          {total_mismatch}")
    print(f"  ERROR:             {total_error}")
    print(f"{'='*60}")

    mismatches = [r for r in results if r["Result"] not in ("PASS",)]
    if mismatches:
        print("\nMISMATCHES / ERRORS:")
        for m in mismatches:
            print(f"  [{m['Variant_ID']}] {m['MAF_Field']}")
            print(f"      MAF: {m['MAF_Value'][:80]!r}")
            print(f"      API: {m['API_Value'][:80]!r}")

    print_coverage_report(results, ONCOKB_FIELD_MAP,
                          skip_sentinel_fields={"API_CALL"},
                          hints=ONCOKB_COVERAGE_HINTS,
                          field_map_width=3)
    return results


# =============================================================================
# VEP verification
# =============================================================================

ENSEMBL_BASE = "https://rest.ensembl.org"
VEP_HEADERS  = {"Content-Type": "application/json", "Accept": "application/json"}


def _strip_version(tid: str) -> str:
    if tid.startswith(("NM_", "NR_", "NP_")):
        return tid
    return tid.split(".")[0]

def _strip_hgvsc_prefix(hgvsc: str) -> str:
    return hgvsc.split(":")[-1] if ":" in hgvsc else hgvsc

def _strip_hgvsp_version(hgvsp: str) -> str:
    if ":" in hgvsp:
        prot_id, notation = hgvsp.split(":", 1)
        return f"{prot_id.split('.')[0]}:{notation}"
    return hgvsp

def _consequences(t: dict) -> str:
    return ",".join(sorted(t.get("consequence_terms", [])))

def _sift_str(t: dict) -> str:
    pred  = t.get("sift_prediction", "")
    score = t.get("sift_score")
    if not pred: return ""
    return f"{pred}({score})" if score is not None else pred

def _polyphen_str(t: dict) -> str:
    pred  = t.get("polyphen_prediction", "")
    score = t.get("polyphen_score")
    if not pred: return ""
    return f"{pred}({score})" if score is not None else pred

def _protein_pos(t: dict) -> str:
    start = t.get("protein_start")
    end   = t.get("protein_end")
    if start is None: return ""
    if end is not None and end != start: return f"{start}-{end}"
    return str(start)

# (maf_col, api_extractor, label, note)
VEP_FIELD_MAP = [
    ("Consequence",      _consequences,                                       "consequence_terms",           "sorted, comma-joined"),
    ("IMPACT",           lambda t: t.get("impact", ""),                      "impact",                      ""),
    ("BIOTYPE",          lambda t: t.get("biotype", ""),                     "biotype",                     ""),
    ("EXON",             lambda t: t.get("exon", ""),                        "exon",                        "e.g. 15/18"),
    ("INTRON",           lambda t: t.get("intron", ""),                      "intron",                      "only for intronic variants"),
    ("HGVSc",            lambda t: _strip_hgvsc_prefix(t.get("hgvsc", "")), "hgvsc (c. part only)",        "transcript version stripped"),
    ("HGVSp",            lambda t: _strip_hgvsp_version(t.get("hgvsp", "")),"hgvsp (version stripped)",    "3-letter AA notation"),
    ("Protein_position", _protein_pos,                                       "protein_start/end",            ""),
    ("Amino_acids",      lambda t: t.get("amino_acids", ""),                 "amino_acids",                  "e.g. V/E"),
    ("Codons",           lambda t: t.get("codons", ""),                      "codons",                       "case-insensitive"),
    ("SIFT",             _sift_str,                                           "sift_prediction(score)",       "score tolerance 1e-4"),
    ("PolyPhen",         _polyphen_str,                                       "polyphen_prediction(score)",   "score tolerance 1e-4"),
    ("STRAND",           lambda t: str(t.get("strand", "")),                 "strand",                       "1 or -1"),
    ("CANONICAL",        lambda t: "YES" if t.get("canonical") else "",      "canonical",                    ""),
]

VEP_COVERAGE_HINTS = {
    "INTRON": (
        "Only populated for intronic variants; no intronic variants in this dataset."
    ),
    "SIFT": (
        "Only populated for missense variants where SIFT has a model for the gene. "
        "NRAS Q61R, IDH1 R132H, BRAF V600E etc. should populate this field."
    ),
    "PolyPhen": (
        "Only populated for missense variants where PolyPhen has a model. "
        "Not all genes are covered."
    ),
}


def query_vep_hgvs(hgvs: str, refseq: bool = False) -> list:
    encoded = urllib.parse.quote(hgvs, safe="")
    url = f"{ENSEMBL_BASE}/vep/human/hgvs/{encoded}"
    params = {
        "hgvs":      1,   # include HGVSc/HGVSp
        "canonical": 1,   # flag canonical transcript
        "sift":      "b", # prediction + score
        "polyphen":  "b", # prediction + score
        "numbers":   1,   # exon/intron numbers
    }
    if refseq:
        params["refseq"] = 1
    r = http_get(url, params=params, headers=VEP_HEADERS, timeout=30)
    if r.status_code in (400, 404):
        return []
    r.raise_for_status()
    return r.json()


def find_transcript(vep_results: list, feature_id: str):
    feat_nv = _strip_version(feature_id)
    for result in vep_results:
        for t in result.get("transcript_consequences", []):
            tid = t.get("transcript_id", "")
            if tid == feature_id or _strip_version(tid) == feat_nv:
                return t
    for result in vep_results:
        tcs = result.get("transcript_consequences", [])
        if tcs:
            return tcs[0]
    return None


def _score_from(s: str):
    m = re.search(r'\(([0-9.e+\-]+)\)', s)
    if m:
        try: return float(m.group(1))
        except ValueError: pass
    return None


def compare_vep(maf_val: str, api_val: str, col: str) -> str:
    if maf_val == api_val:               return "PASS"
    if maf_val.lower() == api_val.lower(): return "PASS"
    if col == "Consequence":
        # Split on both separators and compare as sets. VEP writes a variant's several
        # consequences '&'-joined into the VCF and the MAF, while the REST API returns them
        # comma-joined and in a different order, so the two agree in content and never in
        # spelling. Splitting on ',' alone -- which this did -- compares a one-element set
        # against a two-element one: MET c.3028+3A>G is
        # 'splice_donor_region_variant&intron_variant' in the MAF and
        # 'intron_variant,splice_donor_region_variant' from the API. It went unnoticed until
        # a variant with more than one consequence was added to the cohort.
        def _csq(v):
            return {p.strip().lower() for p in v.replace("&", ",").split(",") if p.strip()}
        if _csq(maf_val) == _csq(api_val): return "PASS"
    if col == "HGVSp":
        if _strip_hgvsp_version(maf_val) == api_val: return "PASS"
    if col == "Protein_position":
        if maf_val.split("-")[0] == api_val.split("-")[0]: return "PASS"
    if col in ("SIFT", "PolyPhen"):
        ml = maf_val.split("(")[0].strip().lower()
        al = api_val.split("(")[0].strip().lower()
        if ml and ml == al:
            ms, as_ = _score_from(maf_val), _score_from(api_val)
            if ms is not None and as_ is not None:
                if abs(ms - as_) < 1e-4: return "PASS"
            elif ms is None and as_ is None:
                return "PASS"
    return "MISMATCH"


def run_vep(df: pd.DataFrame) -> list:
    results = []
    total_pass = total_mismatch = total_error = 0
    n_skipped = 0

    print(f"\n{'#'*60}")
    print("MODULE: VEP")
    print(f"{'#'*60}")

    for i, (_, row) in enumerate(df.iterrows()):
        hugo    = str(row.get("Hugo_Symbol", "")).strip()
        vid     = str(row.get("ID", f"row_{i}")).strip()
        feature = str(row.get("Feature", "")).strip()
        hgvsc   = str(row.get("HGVSc", "")).strip()
        hgvsp   = str(row.get("HGVSp_Short", "")).strip()
        sample  = str(row.get("Tumor_Sample_Barcode", "")).strip()

        print(f"\n{'─'*60}")
        print(f"[{i+1}/{len(df)}]  {sample}  |  {hugo}  |  {vid}  |  {hgvsp}")

        if is_cna(row):
            print("  SKIP: CNA — VEP REST API does not annotate structural variants")
            n_skipped += 1
            continue

        if not hgvsc or not feature:
            print(f"  SKIP: missing HGVSc ({hgvsc!r}) or Feature ({feature!r})")
            n_skipped += 1
            results.append({
                "Module": "VEP", "Sample": sample, "Variant_ID": vid,
                "Gene": hugo, "HGVSp": hgvsp, "MAF_Field": "NO_HGVSC",
                "API_Field": "", "MAF_Value": "", "API_Value": "",
                "Result": "SKIP: no HGVSc/Feature", "Note": "",
            })
            continue

        hgvs_query = f"{feature}:{hgvsc}"
        is_refseq  = feature.startswith(("NM_", "NR_"))
        print(f"  → VEP query: {hgvs_query}  (refseq={is_refseq})")

        try:
            vep_results = query_vep_hgvs(hgvs_query, refseq=is_refseq)
            time.sleep(0.5)
        except Exception as exc:
            print(f"  ERROR querying Ensembl VEP: {exc}")
            total_error += 1
            results.append({
                "Module": "VEP", "Sample": sample, "Variant_ID": vid,
                "Gene": hugo, "HGVSp": hgvsp, "MAF_Field": "API_CALL",
                "API_Field": "", "MAF_Value": "", "API_Value": "",
                "Result": f"ERROR: {exc}", "Note": "",
            })
            continue

        if not vep_results:
            print(f"  SKIP: VEP REST returned no results for {hgvs_query!r}")
            n_skipped += 1
            results.append({
                "Module": "VEP", "Sample": sample, "Variant_ID": vid,
                "Gene": hugo, "HGVSp": hgvsp, "MAF_Field": "API_CALL",
                "API_Field": "", "MAF_Value": "", "API_Value": "",
                "Result": "SKIP: no VEP results", "Note": "",
            })
            continue

        transcript = find_transcript(vep_results, feature)
        if transcript is None:
            print("  SKIP: no transcript consequences in VEP response")
            n_skipped += 1
            results.append({
                "Module": "VEP", "Sample": sample, "Variant_ID": vid,
                "Gene": hugo, "HGVSp": hgvsp, "MAF_Field": "NO_TRANSCRIPT",
                "API_Field": "", "MAF_Value": "", "API_Value": "",
                "Result": "SKIP: no transcript in VEP response", "Note": "",
            })
            continue

        used_tid = transcript.get("transcript_id", "?")
        if _strip_version(used_tid) != _strip_version(feature):
            print(f"  NOTE: exact transcript not found; using fallback {used_tid!r}")

        for maf_col, api_fn, label, note in VEP_FIELD_MAP:
            maf_val = maf_value(row, maf_col)
            try:
                api_val = _norm(api_fn(transcript))
            except Exception as exc:
                api_val = f"EXTRACT_ERROR:{exc}"

            status = compare_vep(maf_val, api_val, maf_col)
            icon   = "✓" if status == "PASS" else "✗"
            print(f"  {icon} {maf_col:<20} MAF={maf_val[:50]!r}  API={api_val[:50]!r}  [{status}]")

            if status == "PASS": total_pass += 1
            else:                total_mismatch += 1

            results.append({
                "Module":      "VEP",
                "Sample":      sample,
                "Variant_ID":  vid,
                "Gene":        hugo,
                "HGVSp":       hgvsp,
                "MAF_Field":   maf_col,
                "API_Field":   label,
                "MAF_Value":   maf_val,
                "API_Value":   api_val,
                "Result":      status,
                "Note":        note,
            })

    # Summary
    total = total_pass + total_mismatch + total_error
    print(f"\n{'='*60}")
    print("VEP SUMMARY")
    print(f"{'='*60}")
    print(f"  Rows in MAF:       {len(df)}")
    print(f"  Skipped (CNA/etc): {n_skipped}")
    print(f"  Variants checked:  {len(df) - n_skipped - total_error}")
    print(f"  Field checks:      {total}")
    print(f"  PASS:              {total_pass}")
    print(f"  MISMATCH:          {total_mismatch}")
    print(f"  ERROR:             {total_error}")
    print(f"{'='*60}")

    mismatches = [r for r in results if r["Result"] == "MISMATCH"]
    if mismatches:
        print("\nMISMATCHES:")
        for m in mismatches:
            print(f"  [{m['Variant_ID']}] {m['MAF_Field']}")
            print(f"      MAF: {m['MAF_Value'][:80]!r}")
            print(f"      API: {m['API_Value'][:80]!r}")

    print_coverage_report(results, VEP_FIELD_MAP,
                          skip_sentinel_fields={"API_CALL", "NO_HGVSC", "NO_TRANSCRIPT"},
                          hints=VEP_COVERAGE_HINTS,
                          field_map_width=4)
    return results


# =============================================================================
# CIViC verification
# =============================================================================

CIVIC_GRAPHQL_URL = "https://civicdb.org/api/graphql"
CIVIC_HEADERS     = {"Content-Type": "application/json", "Accept": "application/json"}

_CIVIC_QUERY = """
query VariantsByName($name: String!) {
  variants(first: 50, name: $name) {
    nodes {
      id
      name
      __typename
      ... on GeneVariant {
        feature { name }
        variantAliases
        variantTypes { name }
        molecularProfiles { nodes { id name } }
      }
    }
  }
}
"""

_CIVIC_QUERY_BY_ID = """
query VariantById($id: Int!) {
  variant(id: $id) {
    id
    name
    __typename
    ... on GeneVariant {
      feature { name }
      variantAliases
      variantTypes { name }
      molecularProfiles { nodes { id name } }
    }
  }
}
"""


def _hgvsp_to_civic_name(hgvsp_short: str) -> str:
    """Convert 'p.V600E' → 'V600E'. Strips prefix and transcript ID if present."""
    s = hgvsp_short.strip()
    if ":" in s:
        s = s.split(":")[-1]
    if s.startswith("p."):
        s = s[2:]
    return s


def query_civic_variant(gene: str, variant_name: str):
    """
    Search CIViC GraphQL API for a variant by gene name + variant name.
    Returns the first GeneVariant whose feature.name matches the gene, or None.
    """
    payload = {"query": _CIVIC_QUERY, "variables": {"name": variant_name}}
    r = http_post(CIVIC_GRAPHQL_URL, json=payload, headers=CIVIC_HEADERS, timeout=30)
    r.raise_for_status()
    data = r.json()
    nodes = data.get("data", {}).get("variants", {}).get("nodes", [])
    for node in nodes:
        if node.get("__typename") != "GeneVariant":
            continue
        feat = node.get("feature") or {}
        if feat.get("name", "").upper() == gene.upper():
            return node
    return None


def query_civic_variant_by_id(variant_id: int):
    """
    Fetch a CIViC variant by numeric ID.
    Returns the variant dict (GeneVariant) or None.
    Used to validate the MAF's annotated CIViC ID against the live API.
    """
    payload = {"query": _CIVIC_QUERY_BY_ID, "variables": {"id": variant_id}}
    r = http_post(CIVIC_GRAPHQL_URL, json=payload, headers=CIVIC_HEADERS, timeout=30)
    r.raise_for_status()
    data = r.json()
    node = data.get("data", {}).get("variant")
    if node and node.get("__typename") == "GeneVariant":
        return node
    return None


def _civic_mp_name(rec: dict) -> str:
    """Return the first molecular profile name from a CIViC GraphQL variant record."""
    mps = rec.get("molecularProfiles") or {}
    nodes = mps.get("nodes") or []
    if nodes:
        return _norm(nodes[0].get("name"))
    return ""


def _civic_variant_types(rec: dict) -> str:
    """Return comma-joined variant type names."""
    vts = rec.get("variantTypes") or []
    names = [_norm(vt.get("name")) for vt in vts]
    return ",".join(n for n in names if n)


# (maf_col, api_extractor, label, note)
CIVIC_FIELD_MAP = [
    ("CIViC_CSQ_CIViC Variant Name",          lambda d: _norm(d.get("name")),                     "name",                      ""),
    ("CIViC_CSQ_SYMBOL",                       lambda d: _norm((d.get("feature") or {}).get("name")), "feature.name",            ""),
    ("CIViC_CSQ_CIViC Variant ID",             lambda d: str(d.get("id", "")),                     "id",                        ""),
    ("CIViC_CSQ_CIViC Molecular Profile Name", _civic_mp_name,                                     "molecularProfiles.nodes[0].name", "first profile only"),
]

CIVIC_COVERAGE_HINTS = {
    "CIViC_CSQ_CIViC Molecular Profile Name": (
        "Molecular profile names are only populated when the pipeline annotates "
        "a CIViC match. If the CIViC VCF snapshot is outdated, this may be empty "
        "even when the live API has a matching profile."
    ),
}


def run_civic(df: pd.DataFrame) -> list:
    results = []
    total_pass = total_mismatch = total_gap = total_error = 0
    n_skipped = 0

    print(f"\n{'#'*60}")
    print("MODULE: CIViC")
    print(f"{'#'*60}")
    print("NOTE: COVERAGE_GAP means the live CIViC API has a record for this")
    print("      variant but the MAF is empty. This may indicate a stale VCF")
    print("      snapshot in the pipeline rather than a processing error.")

    for i, (_, row) in enumerate(df.iterrows()):
        hugo    = str(row.get("Hugo_Symbol", "")).strip()
        vid     = str(row.get("ID", f"row_{i}")).strip()
        hgvsp   = str(row.get("HGVSp_Short", "")).strip()
        sample  = str(row.get("Tumor_Sample_Barcode", "")).strip()

        print(f"\n{'─'*60}")
        print(f"[{i+1}/{len(df)}]  {sample}  |  {hugo}  |  {vid}  |  {hgvsp}")

        if is_cna(row):
            print("  SKIP: CNA — CIViC REST API variant search is by protein change")
            n_skipped += 1
            continue

        variant_name = _hgvsp_to_civic_name(hgvsp)
        if not variant_name or not hugo:
            print(f"  SKIP: cannot derive variant name from HGVSp ({hgvsp!r})")
            n_skipped += 1
            continue

        print(f"  → CIViC query: {hugo} {variant_name}")

        try:
            api_data = query_civic_variant(hugo, variant_name)
            time.sleep(0.3)
        except Exception as exc:
            print(f"  ERROR querying CIViC: {exc}")
            total_error += 1
            results.append({
                "Module": "CIViC", "Sample": sample, "Variant_ID": vid,
                "Gene": hugo, "HGVSp": hgvsp, "MAF_Field": "API_CALL",
                "API_Field": "", "MAF_Value": "", "API_Value": "",
                "Result": f"ERROR: {exc}", "Note": "",
            })
            continue

        if api_data is None:
            # CIViC has no entry — check all MAF CIViC fields are empty too
            maf_populated = any(
                maf_value(row, col) for col, *_ in CIVIC_FIELD_MAP
            )
            status = "MISMATCH" if maf_populated else "PASS"
            icon   = "✓" if status == "PASS" else "✗"
            print(f"  {icon} No CIViC entry found via API — MAF {'also empty' if status == 'PASS' else 'has data (unexpected)'}  [{status}]")
            if status == "PASS":
                total_pass += 1
            else:
                total_mismatch += 1
            results.append({
                "Module":      "CIViC",
                "Sample":      sample,
                "Variant_ID":  vid,
                "Gene":        hugo,
                "HGVSp":       hgvsp,
                "MAF_Field":   "PRESENCE",
                "API_Field":   "variant_exists",
                "MAF_Value":   "populated" if maf_populated else "empty",
                "API_Value":   "no match",
                "Result":      status,
                "Note":        "No CIViC record found via API for this gene+variant",
            })
            continue

        api_id   = api_data.get("id")
        api_name = api_data.get("name", "")
        print(f"  Found CIViC record: id={api_id}  name={api_name!r}")

        # Presence check first
        maf_civic_id = maf_value(row, "CIViC_CSQ_CIViC Variant ID")
        if not maf_civic_id:
            # API has data but MAF is empty → coverage gap
            print(f"  ○ MAF has no CIViC annotation (API found id={api_id}) — COVERAGE_GAP")
            total_gap += 1
            results.append({
                "Module":      "CIViC",
                "Sample":      sample,
                "Variant_ID":  vid,
                "Gene":        hugo,
                "HGVSp":       hgvsp,
                "MAF_Field":   "PRESENCE",
                "API_Field":   "variant_exists",
                "MAF_Value":   "empty",
                "API_Value":   f"id={api_id} name={api_name}",
                "Result":      "COVERAGE_GAP",
                # Not the snapshot, and no longer symbolic ALTs either: the build in use
                # carries 0 of 781 records with a symbolic ALT, so the "38% of records"
                # reading was a property of a stale build artefact (legacy issue 24).
                # What remains is allele representation. VEP annotates CIViC with `exact`
                # matching, so the ALT and the position both have to agree, and CIViC
                # often writes the same event differently:
                #   KRAS Q61H  -- the VCF has chr12:25227341 T>A, CIViC curates T>G.
                #                 Both codons give histidine; the nucleotide does not match.
                #   EGFR E746_A750del -- the VCF has chr7:55174772 GGAATTAAGAGAAGCA>G,
                #                 CIViC has chr7:55174776 TTAAGAGAAGCAACATCT>CAA.
                #                 One deletion, two left-anchorings.
                # Neither is a processing error, and neither can be matched exactly.
                "Note":        ("CIViC writes this variant with a different allele or a "
                                "different left-anchoring, which VEP's exact matching "
                                "cannot bridge; or the snapshot is older than the API"),
            })
            continue

        # If the MAF was annotated with a different CIViC variant ID than the one
        # returned by the protein-change search (e.g. compound S310F/Y vs specific
        # S310F), look up the MAF's variant ID directly so the field comparison
        # validates the pipeline's annotation against its own source record.
        cmp_data = api_data
        try:
            maf_id_int = int(maf_civic_id)
        except (ValueError, TypeError):
            maf_id_int = None

        if maf_id_int is not None and maf_id_int != api_id:
            maf_id_record = query_civic_variant_by_id(maf_id_int)
            time.sleep(0.3)
            if maf_id_record is not None:
                print(f"  MAF has id={maf_id_int} ({maf_id_record.get('name')!r}); "
                      f"API name-search returned id={api_id} ({api_name!r}). "
                      f"Using MAF variant id for field comparison.")
                cmp_data = maf_id_record

        # Both have data — compare field by field
        for maf_col, api_fn, label, note in CIVIC_FIELD_MAP:
            maf_val = maf_value(row, maf_col)
            try:
                api_val = _norm(api_fn(cmp_data))
            except Exception as exc:
                api_val = f"EXTRACT_ERROR:{exc}"

            if maf_val == api_val or maf_val.lower() == api_val.lower():
                status = "PASS"
            elif maf_val.replace("_", " ").lower() == api_val.lower():
                # CIViC VCF stores spaces as underscores (e.g. "BRAF_V600E" vs "BRAF V600E")
                status = "PASS"
            else:
                status = "MISMATCH"
            icon = "✓" if status == "PASS" else "✗"
            print(f"  {icon} {maf_col:<45} MAF={maf_val[:45]!r}  API={api_val[:45]!r}  [{status}]")

            if status == "PASS": total_pass += 1
            else:                total_mismatch += 1

            results.append({
                "Module":      "CIViC",
                "Sample":      sample,
                "Variant_ID":  vid,
                "Gene":        hugo,
                "HGVSp":       hgvsp,
                "MAF_Field":   maf_col,
                "API_Field":   label,
                "MAF_Value":   maf_val,
                "API_Value":   api_val,
                "Result":      status,
                "Note":        note,
            })

    # Summary
    total = total_pass + total_mismatch + total_error
    print(f"\n{'='*60}")
    print("CIViC SUMMARY")
    print(f"{'='*60}")
    print(f"  Rows in MAF:         {len(df)}")
    print(f"  Skipped (CNA/etc):   {n_skipped}")
    print(f"  Variants checked:    {len(df) - n_skipped - total_error}")
    print(f"  Field checks:        {total}")
    print(f"  PASS:                {total_pass}")
    print(f"  MISMATCH:            {total_mismatch}")
    print(f"  COVERAGE_GAP:        {total_gap}  (API has data, MAF empty — see note above)")
    print(f"  ERROR:               {total_error}")
    print(f"{'='*60}")

    mismatches = [r for r in results if r["Result"] == "MISMATCH"]
    if mismatches:
        print("\nMISMATCHES:")
        for m in mismatches:
            print(f"  [{m['Variant_ID']}] {m['MAF_Field']}")
            print(f"      MAF: {m['MAF_Value'][:80]!r}")
            print(f"      API: {m['API_Value'][:80]!r}")

    print_coverage_report(results, CIVIC_FIELD_MAP,
                          skip_sentinel_fields={"API_CALL", "PRESENCE"},
                          hints=CIVIC_COVERAGE_HINTS,
                          field_map_width=4)
    return results


# =============================================================================
# Entry point
# =============================================================================

# Canonical COSMIC hotspots present in the verification1 panel. COSMIC has no public
# API (login-gated), so these are *expected-value* checks that are robust to COSMIC
# release version: we assert the recurrence count is annotated and large and that the
# canonical drivers are tier 1 / oncogene — never the exact count, which changes per release.
COSMIC_EXPECTED = {
    "IDH1_R132H": {"min_cnt": 1000, "tier": "1", "role_contains": "oncogene"},
    "BRAF_V600E": {"min_cnt": 1000, "tier": "1", "role_contains": "oncogene"},
}


def run_cosmic(df: pd.DataFrame) -> list:
    """Validate the optional COSMIC CMC annotation columns on canonical hotspots."""
    results = []
    print(f"\n{'#'*60}\nMODULE: COSMIC\n{'#'*60}")
    print("NOTE: COSMIC is login-gated (no public API); these are version-robust")
    print("      expected-value checks on canonical hotspots in the panel.")

    def res(sample, vid, gene, hgvsp, field, expected, got, status):
        return {"Module": "COSMIC", "Sample": sample, "Variant_ID": vid,
                "Gene": gene, "HGVSp": hgvsp, "MAF_Field": field,
                "API_Field": "expected", "MAF_Value": got, "API_Value": expected,
                "Result": status, "Note": ""}

    # COSMIC is optional — if the VCF was not mounted the columns won't exist.
    if "COSMIC_CNT" not in df.columns:
        print("  SKIP: COSMIC columns absent — optional COSMIC VCF not mounted.")
        results.append(res("", "", "", "", "COSMIC_CNT", "populated", "",
                           "SKIP: COSMIC not annotated (optional ref absent)"))
        return results

    by_id = {}
    for _, row in df.iterrows():
        by_id.setdefault(str(row.get("ID", "")).strip(), row)

    for vid, exp in COSMIC_EXPECTED.items():
        row = by_id.get(vid)
        if row is None:
            print(f"\n  {vid}: not in MAF — SKIP")
            results.append(res("", vid, "", "", "COSMIC_CNT", "populated", "",
                               f"SKIP: {vid} not in MAF"))
            continue

        gene   = str(row.get("Hugo_Symbol", "")).strip()
        hgvsp  = str(row.get("HGVSp_Short", "")).strip()
        sample = str(row.get("Tumor_Sample_Barcode", "")).strip()
        cnt  = maf_value(row, "COSMIC_CNT")
        tier = maf_value(row, "COSMIC_TIER")
        role = maf_value(row, "COSMIC_ONC_TSG")
        print(f"\n  {vid}: COSMIC_CNT={cnt!r}  COSMIC_TIER={tier!r}  COSMIC_ONC_TSG={role!r}")

        try:
            cnt_ok = int(cnt) >= exp["min_cnt"]
        except (ValueError, TypeError):
            cnt_ok = False
        results.append(res(sample, vid, gene, hgvsp, "COSMIC_CNT",
                           f">={exp['min_cnt']}", cnt, "PASS" if cnt_ok else "MISMATCH"))
        results.append(res(sample, vid, gene, hgvsp, "COSMIC_TIER",
                           exp["tier"], tier, "PASS" if tier == exp["tier"] else "MISMATCH"))
        role_ok = exp["role_contains"].lower() in role.lower()
        results.append(res(sample, vid, gene, hgvsp, "COSMIC_ONC_TSG",
                           f"contains:{exp['role_contains']}", role,
                           "PASS" if role_ok else "MISMATCH"))

    p = sum(1 for r in results if r["Result"] == "PASS")
    m = sum(1 for r in results if r["Result"] == "MISMATCH")
    s = sum(1 for r in results if r["Result"].startswith("SKIP"))
    print(f"\n  COSMIC: PASS={p}  MISMATCH={m}  SKIP={s}")
    return results


# Canonical pathogenic hotspots in the verification1 panel. CADD scores are precomputed
# and stable per release, so we assert a plausible *floor* on the Phred score for known
# deleterious drivers rather than an exact value (which varies slightly by CADD version).
CADD_EXPECTED = {
    "IDH1_R132H": {"min_phred": 20.0},
    "BRAF_V600E": {"min_phred": 20.0},
}


def run_cadd(df: pd.DataFrame) -> list:
    """Validate the optional CADD annotation columns on canonical pathogenic hotspots."""
    results = []
    print(f"\n{'#'*60}\nMODULE: CADD\n{'#'*60}")
    print("NOTE: CADD score files are very large (~80GB) and optional; these are")
    print("      version-robust floor checks on canonical drivers in the panel.")

    def res(sample, vid, gene, hgvsp, field, expected, got, status):
        return {"Module": "CADD", "Sample": sample, "Variant_ID": vid,
                "Gene": gene, "HGVSp": hgvsp, "MAF_Field": field,
                "API_Field": "expected", "MAF_Value": got, "API_Value": expected,
                "Result": status, "Note": ""}

    # CADD is optional — if the score files were not mounted the columns won't exist.
    if "CADD_PHRED" not in df.columns:
        print("  SKIP: CADD columns absent — optional CADD files not mounted.")
        results.append(res("", "", "", "", "CADD_PHRED", "populated", "",
                           "SKIP: CADD not annotated (optional ref absent)"))
        return results

    by_id = {}
    for _, row in df.iterrows():
        by_id.setdefault(str(row.get("ID", "")).strip(), row)

    for vid, exp in CADD_EXPECTED.items():
        row = by_id.get(vid)
        if row is None:
            print(f"\n  {vid}: not in MAF — SKIP")
            results.append(res("", vid, "", "", "CADD_PHRED", "populated", "",
                               f"SKIP: {vid} not in MAF"))
            continue

        gene   = str(row.get("Hugo_Symbol", "")).strip()
        hgvsp  = str(row.get("HGVSp_Short", "")).strip()
        sample = str(row.get("Tumor_Sample_Barcode", "")).strip()
        phred  = maf_value(row, "CADD_PHRED")
        print(f"\n  {vid}: CADD_PHRED={phred!r}")

        try:
            phred_ok = float(phred) >= exp["min_phred"]
        except (ValueError, TypeError):
            phred_ok = False
        results.append(res(sample, vid, gene, hgvsp, "CADD_PHRED",
                           f">={exp['min_phred']}", phred,
                           "PASS" if phred_ok else "MISMATCH"))

    p = sum(1 for r in results if r["Result"] == "PASS")
    m = sum(1 for r in results if r["Result"] == "MISMATCH")
    s = sum(1 for r in results if r["Result"].startswith("SKIP"))
    print(f"\n  CADD: PASS={p}  MISMATCH={m}  SKIP={s}")
    return results


def main():
    parser = argparse.ArgumentParser(
        description="Verify VEP and/or OncoKB fields in SMART MAF output.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--maf",     required=True,
                        help="Path to Final_result_tier1.maf")
    parser.add_argument("--token",   default=None,
                        help="OncoKB API bearer token (required when running oncokb module)")
    parser.add_argument("--modules", default=["all"], nargs="+",
                        choices=["all", "vep", "oncokb", "civic", "cosmic", "cadd"],
                        help="Which modules to run (default: all)")
    parser.add_argument("--output",  default=None,
                        help="Optional TSV output path (combined results from all modules)")
    parser.add_argument("--ids",     default=None, nargs="+",
                        help="Only check these variant IDs. Default: all rows.")
    args = parser.parse_args()

    modules = set(args.modules)
    if "all" in modules:
        modules = {"vep", "oncokb", "civic", "cosmic", "cadd"}

    if "oncokb" in modules and not args.token:
        print("ERROR: --token is required when running the oncokb module", file=sys.stderr)
        sys.exit(1)

    maf_path = Path(args.maf)
    if not maf_path.exists():
        print(f"ERROR: MAF not found: {maf_path}", file=sys.stderr)
        sys.exit(1)

    df = load_maf(maf_path)
    print(f"Loaded MAF: {maf_path.name}  ({len(df)} rows, {len(df.columns)} columns)")

    if args.ids:
        if "ID" in df.columns:
            df = df[df["ID"].isin(args.ids)]
            print(f"Filtered to {len(df)} rows matching IDs: {args.ids}")
        else:
            print("WARNING: ID column not found — processing all rows")

    all_results = []

    if "oncokb" in modules:
        all_results.extend(run_oncokb(df, args.token))

    if "vep" in modules:
        all_results.extend(run_vep(df))

    if "civic" in modules:
        all_results.extend(run_civic(df))

    if "cosmic" in modules:
        all_results.extend(run_cosmic(df))

    if "cadd" in modules:
        all_results.extend(run_cadd(df))

    # Combined summary
    total_pass     = sum(1 for r in all_results if r["Result"] == "PASS")
    total_mismatch = sum(1 for r in all_results if r["Result"] == "MISMATCH")
    total_gap      = sum(1 for r in all_results if r["Result"] == "COVERAGE_GAP")
    total_error    = sum(1 for r in all_results if r["Result"].startswith("ERROR"))

    print(f"\n{'#'*60}")
    print("COMBINED SUMMARY")
    print(f"{'#'*60}")
    for mod in sorted(modules):
        mod_results = [r for r in all_results if r.get("Module","").lower() == mod]
        p = sum(1 for r in mod_results if r["Result"] == "PASS")
        m = sum(1 for r in mod_results if r["Result"] == "MISMATCH")
        g = sum(1 for r in mod_results if r["Result"] == "COVERAGE_GAP")
        e = sum(1 for r in mod_results if r["Result"].startswith("ERROR"))
        gap_str = f"  COVERAGE_GAP={g}" if g else ""
        print(f"  {mod.upper():<8}  PASS={p}  MISMATCH={m}{gap_str}  ERROR={e}")
    gap_total_str = f"  COVERAGE_GAP={total_gap}" if total_gap else ""
    print(f"  {'TOTAL':<8}  PASS={total_pass}  MISMATCH={total_mismatch}{gap_total_str}  ERROR={total_error}")
    print(f"{'#'*60}")

    if args.output:
        out_path = Path(args.output)
        pd.DataFrame(all_results).to_csv(out_path, sep="\t", index=False)
        print(f"\nResults written to: {out_path}")

    # An ERROR is a third-party service failing to answer -- Ensembl REST returns 500s and
    # times out, a varying handful per run -- not a disagreement with SMART's annotation.
    # Counting them as failures meant a transient outage failed this suite, and because
    # run_all_verifications.sh runs under `set -e` that aborted the whole run before
    # verification3, verification4 and the local-source checks executed. They are still
    # counted, still written to results.tsv and still named in the summary, but only a real
    # MISMATCH is SMART's fault. A run with errors has checked less than a clean one, so the
    # message says so rather than claiming a full pass.
    if total_mismatch > 0:
        print("\nRESULT: FAILED")
        sys.exit(1)
    elif total_gap > 0 or total_error > 0:
        parts = []
        if total_gap:
            parts.append(f"{total_gap} COVERAGE GAP(S) — see legacy issue 24")
        if total_error:
            parts.append(f"{total_error} UNANSWERED API QUER"
                         f"{'Y' if total_error == 1 else 'IES'} — not checked, re-run to confirm")
        print("\nRESULT: PASSED WITH " + " AND ".join(parts))
        sys.exit(0)
    else:
        print("\nRESULT: ALL CHECKS PASSED")
        sys.exit(0)


if __name__ == "__main__":
    main()
