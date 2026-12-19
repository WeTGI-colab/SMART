#!/usr/bin/env python3
"""Refuse the kinds of file that must never enter this repository.

WHY THIS EXISTS
---------------
This repository holds a tool and its test fixtures. It must never hold a patient cohort, a
curation export, or the output of a run against real data -- and the ways those arrive are
not exotic. A pipeline pointed at an output directory *inside* the checkout, a file whose
extension an ignore pattern did not quite match, and `git add` taking what it finds are
each enough on their own.

A rule in `.gitignore` stops one path. It does not stop the next run written somewhere
else, so this script looks at what a file *contains*, and only falls back on what it is
called.

WHAT IT CHECKS
--------------
Nine rules, in three groups. The first group is the evidence that a file is pipeline output
or a clinical export; the second is evidence of personal data; the third is a cheap backstop
on names and paths.

  pipeline-output-columns     a MAF/TSV/CSV/JSON header carrying the column sets this
                              pipeline writes (Tumor_Sample_Barcode + Hugo_Symbol, gene +
                              genomic coordinates, or the Tier 4 SVIG-UK code columns)
  cohort-sized-variant-table  a gene + variant table with more data rows than any fixture
  cohort-sized-vcf            a VCF with FORMAT and sample columns and likewise too many
                              records
  person-names-beside-dates   a column of person-like names with a column of dates, which
                              is the shape of a curation export
  who-did-it-column           a CreatedBy / CuratedBy / Reviewed_By style column with
                              values in it, which is the shape of a review log
  nhs-number                  ten digits that satisfy the NHS number modulus-11 check
  real-sample-barcode         a Tumor_Sample_Barcode, or a VCF sample column, that is not
                              one of this repository's placeholders
  report-binary               a .docx / .doc / .pdf / .xlsx / .xls outside the two
                              directories that legitimately hold documents
  known-bad-path              filenames and directory names the pipeline itself writes

THE 45-RECORD CEILING
---------------------
The hand-built fixtures are small, and deliberately: `tests/verification1/verification1.vcf`
and `tests/verification4/vcfs/par_sample_A.vcf.gz` carry 45 records each, and no other
hand-built fixture carries more than 6. A real cohort, and each of the tables a run
produces from one, is around a thousand rows. The gap is a factor of twenty-three, so a
threshold anywhere inside it costs nothing in sensitivity and nothing in false positives;
45 is the measured ceiling and the one used below.

Three committed VCFs break that ceiling honestly: verification2's muTect2, somaticSniper
and strelka subsamples carry 8,922, 1,751 and 232 records, because comparing three callers
needs the same real input run through each. They are public benchmarking data, they sit
under the allowlisted `tests/` prefix, and the row-count rule therefore never sees them --
which is a dependency, not a coincidence, so the test file asserts both their size and
their allowlisting. Moving one of them out of `tests/` would make this script report it.

WHAT IT DELIBERATELY DOES NOT READ
----------------------------------
`.yaml`, `.py`, `.sh`, `.html` and (except for the NHS-number scan) `.md` are not parsed for
the column rules. `Config.yaml` declares every MAF column by name as part of its job, nine
copies of it are committed on purpose, and `docs/fields.md` documents all of them; a rule
that fired on those would be switched off within the week. The cost is stated plainly: a
cohort pasted into a Markdown table or a YAML document is not caught by this script.

USAGE
-----
    python3 utils/check_no_sensitive_data.py                  # every tracked file
    python3 utils/check_no_sensitive_data.py --staged         # what is about to be committed
    python3 utils/check_no_sensitive_data.py --untracked      # what is sitting in the tree
    python3 utils/check_no_sensitive_data.py PATH [PATH ...]  # exactly these, repo or not

Exit status: 0 nothing found, 1 findings reported, 2 the check could not run.

Only the standard library is imported, so this runs in a bare `python3` with no environment
activated -- which is the condition a git hook runs under.

INSTALLING IT AS A HOOK IS A SEPARATE, MANUAL STEP
--------------------------------------------------
Nothing in this file installs anything. `.git/hooks/` is not under version control and is
not inherited by a clone, so a hook has to be installed by each person in each checkout:

    printf '%s\n' '#!/bin/sh' \
      'exec python3 "$(git rev-parse --show-toplevel)"/utils/check_no_sensitive_data.py --staged' \
      > .git/hooks/pre-commit && chmod +x .git/hooks/pre-commit

A hook so installed can still be bypassed with `git commit --no-verify`, so it is a
convenience, not a control. See the test file for which combination of hook, test and CI
step actually closes the hole.
"""

import argparse
import fnmatch
import gzip
import os
import re
import subprocess
import sys

# --------------------------------------------------------------------------------------
# Calibration constants. Every one of these is a measurement of this repository, taken on
# 2026-10-16; the test file re-derives them so that they cannot drift silently.
# --------------------------------------------------------------------------------------

#: Largest number of data records in any committed fixture (verification1.vcf and
#: par_sample_A.vcf.gz, 45 each). More than this is a cohort, not a fixture.
FIXTURE_MAX_RECORDS = 45

#: Paths whose content is legitimate and must never be reported. Each entry is justified:
#:   tests/            the verification1-5 fixtures and the outputs they are compared to;
#:                     45-record VCFs with real FORMAT fields live here by design
#:   docs/             the SVIG-UK guideline PDFs, fields.md, example-output.html and the
#:                     pipeline metadata .docx
#:   reference_lists/  the curated svig_uk_* tables and the OncoKB transcript lists; some
#:                     run to 2,318 rows of per-variant assay measurements, which is why
#:                     row count alone never reports anything
#:
#: ALLOWED_PATHS is deliberately empty. It used to hold four files under data/ -- the run
#: config, a transcript list and two scoring scripts -- which were methodology rather than
#: data and so were legitimate. They, and the whole data/ directory, now live outside the
#: checkout in SMART_data/, so nothing needs an exception any more. An empty allowlist is
#: the stronger position: every path either belongs to the tool or is a finding.
ALLOWED_PREFIXES = (
    "tests/",
    "docs/",
    "reference_lists/",
)
ALLOWED_PATHS = ()

#: Extensions read as delimited tables.
TABLE_EXTENSIONS = (".maf", ".tsv", ".csv", ".txt")
#: Extensions whose text is scanned for NHS numbers but not parsed into columns.
FREE_TEXT_EXTENSIONS = (".md", ".json", ".log")
#: Document formats that carry reports and exports, and have no business outside docs/
#: and tests/.
REPORT_EXTENSIONS = (".docx", ".doc", ".pdf", ".xlsx", ".xls")

#: Sample names used as placeholders in this repository's fixtures and curated runs. A
#: barcode is also a placeholder if every run of digits in it is zeros, which is the
#: convention tests/verification5/data/dragen_redacted_subset.vcf follows with
#: D00_00000_000000_Thyroid.
PLACEHOLDER_BARCODES = {
    "TUMOR", "TUMOUR", "NORMAL", "CURATED", "SAMPLE", "TEST", "UNKNOWN", "NA", ".",
    "PISCIS_TEST", "SAMPA", "SAMPB", "TUMOR_SAMPLE", "EXAMPLE",
}

#: Column names that say a person did something on a date. A curation export of this
#: shape pairs CreatedBy/CuratedBy with CreatedDate/CuratedDate.
WHO_DID_IT_COLUMNS = {
    "createdby", "curatedby", "reviewedby", "checkedby", "classifiedby", "authorisedby",
    "verifiedby", "reporter", "reviewer", "curator", "scientist", "analyst",
    "created_by", "curated_by", "reviewed_by", "checked_by", "classified_by",
    "first_checker", "second_checker", "signed_off_by",
}

#: Header tokens that make a table a variant table.
GENE_COLUMNS = {"hugo_symbol", "hugosymbol", "symbol", "gene", "gene_symbol", "genes"}
VARIANT_COLUMNS = {
    "hgvsc", "hgvsp", "hgvsp_short", "hgvs_c", "hgvs_p", "protein", "protein_change",
    "variant", "variantposition", "variant_position", "start_position", "chromosome",
    "pos", "amino_acids", "codons", "varianteffect",
}
BARCODE_COLUMNS = {"tumor_sample_barcode", "matched_norm_sample_barcode", "tumour_sample_barcode"}
#: The Tier 4 classifier writes one column per SVIG-UK evidence code.
SVIG_CODE_COLUMNS = {c.lower() for c in
                     [f"O{i}" for i in range(1, 12)] + [f"B{i}" for i in range(1, 8)]}
SVIG_VERDICT_COLUMNS = {"svig_uk_class", "svig_uk_score", "svig_uk_codes",
                        "svig_uk_review_status"}

#: Two to three capitalised words and nothing else: "Ada Lovelace", "Anne-Marie Smith".
NAME_RE = re.compile(r"^[A-Z][a-z]{1,15}(?:['\-][A-Z]?[a-z]{1,15})?"
                     r"(?:[ ][A-Z][a-z]{1,15}(?:['\-][A-Z]?[a-z]{1,15})?){1,2}$")
#: Words that make a capitalised pair a verdict, a consequence or a tumour type rather than
#: a person. "Likely Oncogenic" in reference_lists/svig_uk_canonical_variants.tsv and
#: "Not Available" in a MAF are what this list is for.
NOT_A_NAME = {
    "likely", "oncogenic", "benign", "pathogenic", "neutral", "resistant", "unknown",
    "not", "available", "none", "null", "true", "false", "yes", "no", "high", "low",
    "moderate", "modifier", "missense", "nonsense", "synonymous", "splice", "frame",
    "shift", "in", "del", "ins", "dup", "copy", "number", "loss", "gain", "variant",
    "gene", "exon", "intron", "tier", "class", "score", "status", "flag", "curated",
    "myeloid", "lymphoid", "solid", "tumour", "tumor", "thyroid", "lung", "colon",
    "breast", "melanoma", "sarcoma", "leukaemia", "leukemia", "lymphoma", "carcinoma",
    "adenocarcinoma", "glioma", "unclassified", "uncertain", "significance", "stop",
    "start", "lost", "coding", "sequence", "region", "upstream", "downstream", "utr",
    "the", "and", "of", "or", "with", "per", "all", "any", "other", "same", "first",
    "second", "third", "deleterious", "tolerated", "damaging", "probably", "possibly",
    "oncokb", "clinvar", "cosmic", "genie", "gnomad", "ensembl", "refseq", "mane",
    "select", "clinical", "plus", "reviewed", "conflicting", "interpretations",
}
DATE_RE = re.compile(r"^(?:\d{1,2}[/.\-]\d{1,2}[/.\-]\d{2,4}|\d{4}[/.\-]\d{1,2}[/.\-]\d{1,2})$")
#: A bare ten-digit field, or an NHS number written in its 3-3-4 presentation form.
TEN_DIGITS_RE = re.compile(r"^\d{10}$")
FORMATTED_NHS_RE = re.compile(r"(?<!\d)(\d{3})[ \-](\d{3})[ \-](\d{4})(?!\d)")
#: Columns of numbers that are coordinates, counts or thresholds, never NHS numbers.
NUMERIC_COLUMN_RE = re.compile(
    r"pos|position|start|end|coord|count|depth|_ac$|_an$|^ac$|^an$|pmid|qual|^id$|"
    r"length|size|offset|total|index|rank|score|^dp$|^cnt$", re.IGNORECASE)
#: Columns of identifiers issued by an annotation source. `ClinVar_RS` is a dbSNP rs
#: number with its "rs" prefix stripped, so it is ten digits wide and roughly one in
#: eleven of them satisfies the NHS check digit by chance: seven did so in a single
#: Tier 2 table measured here. Those are the only ten-digit fields the annotation adds,
#: and they are
#: skipped by name rather than by weakening the check digit.
ANNOTATION_ID_COLUMN_RE = re.compile(
    r"_rs$|^rs|rsid|dbsnp|clinvar|cosmic|civic|genie|gnomad|oncokb|variation|accession|"
    r"ensembl|entrez|hgnc|uniprot|mavedb|urn|transcript|feature|existing", re.IGNORECASE)
#: Columns whose name says the number identifies a person. These are scanned whatever else
#: they match, and one hit is enough.
PERSON_ID_COLUMN_RE = re.compile(
    r"nhs|patient|mrn|hospital_?(number|no|id)|record_?(number|no)|subject|participant|"
    r"chi_?number|demographic", re.IGNORECASE)

#: A sequencing run folder, as Illumina names them: the date, the instrument, the run
#: number and the flowcell, joined by underscores -- 251104_M00999_0042_000000000-AB1CD,
#: which is an invented example and not a run anyone has.
#: One of these in a VCF header names the run the file came from, which is enough to find
#: the specimen in the LIMS.
#: The leading guard is a lookbehind, not \b: these names arrive joined to the rest of a
#: filename by an underscore, and an underscore is a word character, so \b never fires
#: there.
RUN_FOLDER_RE = re.compile(
    r"(?<![A-Za-z0-9])\d{6}_[A-Z]+\d{3,}_\d{3,}_[A-Z0-9]{5,}(?:-[A-Z0-9]+)?\b")

#: A specimen number as this laboratory issues them: a W, the year, a serial, and
#: sometimes the test number after a dash.
SPECIMEN_RE = re.compile(r"(?<![A-Za-z0-9])W\d{7}(?:-\d{2,3})?(?![0-9])")

#: Filename and directory shapes the pipeline writes, or that a curation export tends to
#: carry. This is the backstop: the cheapest rule and the easiest to evade, so nothing
#: depends on it.
BAD_FILENAME_GLOBS = (
    ("jack_list*", "a curation export"),
    ("jack?.csv", "a curation export of the same family"),
    ("*_curated.vcf*", "the VCF built from the curation list"),
    ("*_curated.classifications.*", "expert classifications a run was scored against"),
    ("Final_result_tier*", "a Tier 1-4 table the pipeline writes"),
    ("*.oncoKB.maf", "the OncoKB-annotated MAF the pipeline writes"),
    ("*validation_report*.doc*", "a Word validation report"),
    ("*clinical_report*", "a clinical report"),
    ("variant_counts.txt", "a per-run record count the pipeline writes"),
    ("*multievidence*", "per-variant scoring tables for a real cohort"),
)
BAD_DIRECTORY_NAMES = {
    "final_table": "the pipeline's FINAL_Table output directory",
    "annotatedvcf": "a pipeline VCF stage directory",
    "filteredvcf": "a pipeline VCF stage directory",
    "liftovervcf": "a pipeline VCF stage directory",
    "oncokb_vcf": "a pipeline VCF stage directory",
    "originalvcf": "the directory holding a run's input VCFs",
}
BAD_DIRECTORY_RE = re.compile(r"^output(_.*)?$|^results?$|^run_\d", re.IGNORECASE)

#: Content is not read above this size; the rules that need the whole file say so.
MAX_BYTES = 64 * 1024 * 1024
#: Rows parsed for the column rules. Row *counts* are taken from the whole file.
MAX_ROWS_PARSED = 3000


# --------------------------------------------------------------------------------------
# Finding
# --------------------------------------------------------------------------------------

class Finding:
    """One problem with one file: which rule, and the evidence, with no PII in it."""

    def __init__(self, path, rule, detail):
        self.path = path
        self.rule = rule
        self.detail = detail

    def __repr__(self):
        return f"Finding({self.path!r}, {self.rule!r}, {self.detail!r})"


def redact(value):
    """'Ada Lovelace' -> 'F**** R***'. Evidence must not reprint what it objects to."""
    out = []
    for token in str(value).split():
        out.append(token[0] + "*" * min(len(token) - 1, 5) if token else token)
    return " ".join(out)


# --------------------------------------------------------------------------------------
# Reading
# --------------------------------------------------------------------------------------

def logical_extension(path):
    """'.vcf.gz' -> '.vcf'; otherwise the extension, lowercased."""
    lowered = path.lower()
    if lowered.endswith(".gz") or lowered.endswith(".bgz"):
        lowered = lowered[: lowered.rindex(".")]
    return os.path.splitext(lowered)[1]


def decompress(path, data):
    if path.lower().endswith((".gz", ".bgz")):
        try:
            return gzip.decompress(data)
        except (OSError, EOFError):
            # Truncated or not actually gzip. The reference-integrity check owns that
            # problem (see utils/../scripts/verify_reference_files.py); here it only
            # means the content cannot be inspected.
            return b""
    return data


def as_text(data):
    return data.decode("utf-8", errors="replace")


def split_rows(text, delimiter):
    """Non-comment lines split into fields. The header line is kept as a row as well,
    because a curation export may carry no header at all, its first line being data."""
    rows = []
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        rows.append(line.split(delimiter))
        if len(rows) >= MAX_ROWS_PARSED:
            break
    return rows


def pick_delimiter(path, text):
    """The delimiter of the *first* line, not of the file.

    Counting separators over the whole file gets a MAF wrong: `Final_result_tier2.tsv` has
    604 tabs and no commas in its header, but its OncoKB citation and treatment columns
    contain commas in the data, so a whole-file count chose ',' and every column shifted.
    Misaligned columns are how a check acquires false positives, so the header decides.
    """
    first = next((line for line in text.splitlines() if line and not line.startswith("#")), "")
    if not first:
        return "\t"
    if "\t" in first:
        return "\t"
    if path.lower().endswith((".csv", ".csv.gz")) or "," in first:
        return ","
    return "\t"


def count_data_lines(text):
    return sum(1 for line in text.splitlines() if line and not line.startswith("#"))


def header_of(rows):
    """Lowercased header tokens, if the first row looks like a header."""
    if not rows:
        return []
    first = [c.strip().strip('"').lower() for c in rows[0]]
    looks_like_header = any(re.search(r"[a-z]", c) for c in first) and not any(
        DATE_RE.match(c) for c in first)
    return first if looks_like_header else []


def column_values(rows, index, skip_header):
    start = 1 if skip_header else 0
    out = []
    for row in rows[start:]:
        if index < len(row):
            value = row[index].strip().strip('"')
            if value and value not in (".", "-", "NA", "na", "None"):
                out.append(value)
    return out


# --------------------------------------------------------------------------------------
# Rules: is this pipeline output or a clinical export?
# --------------------------------------------------------------------------------------

def rule_pipeline_output_columns(path, header, rows):
    present = set(header)
    svig_codes = present & SVIG_CODE_COLUMNS
    if present & BARCODE_COLUMNS and present & GENE_COLUMNS:
        return Finding(path, "pipeline-output-columns",
                       "header carries a sample barcode column beside a gene column, which "
                       "is the MAF the pipeline writes")
    if len(svig_codes) >= 6 or (present & SVIG_VERDICT_COLUMNS and present & GENE_COLUMNS):
        return Finding(path, "pipeline-output-columns",
                       f"header carries the Tier 4 SVIG-UK column set "
                       f"({len(svig_codes)} evidence-code columns)")
    if present & GENE_COLUMNS and {"chromosome", "start_position"} <= present:
        return Finding(path, "pipeline-output-columns",
                       "header carries a gene column beside genomic coordinates")
    return None


def rule_cohort_sized_variant_table(path, header, rows, data_lines):
    if data_lines <= FIXTURE_MAX_RECORDS:
        return None
    present = set(header)
    if present & GENE_COLUMNS and present & VARIANT_COLUMNS:
        return Finding(path, "cohort-sized-variant-table",
                       f"{data_lines:,} data rows of gene-and-variant records; the largest "
                       f"committed fixture has {FIXTURE_MAX_RECORDS}")
    return None


def rule_cohort_sized_vcf(path, text):
    if "##fileformat=VCF" not in text[:4096]:
        return None
    findings = []
    chrom_line = None
    for line in text.splitlines():
        if line.startswith("#CHROM"):
            chrom_line = line.split("\t")
            break
    if chrom_line is None:
        return findings
    samples = chrom_line[9:] if len(chrom_line) > 9 else []
    records = sum(1 for line in text.splitlines() if line and not line.startswith("#"))
    if samples and records > FIXTURE_MAX_RECORDS:
        findings.append(Finding(
            path, "cohort-sized-vcf",
            f"{records:,} records with {len(samples)} sample column(s); the largest "
            f"committed fixture VCF has {FIXTURE_MAX_RECORDS}"))
    for sample in samples:
        if not is_placeholder_barcode(sample):
            findings.append(Finding(
                path, "real-sample-barcode",
                f"VCF sample column {redact(sample)!r} is not one of this repository's "
                f"placeholders"))
    return findings


def rule_provenance_in_vcf_header(path, text):
    """Report a sequencing run or a specimen number written into a VCF's ## header.

    The sample column is the obvious place for an identifier and `rule_cohort_sized_vcf`
    already reads it. The header is the place nobody looks: a caller writes its own
    command line there, and that command line names the input BAM, and the BAM is named
    after the run and the specimen. That is how an identifier reached this repository's
    public history once, with the sample column anonymised and the header untouched.

    Only the two shapes that identify a sample are reported. Absolute paths are left
    alone on purpose -- the SEQC2 VCFs committed here carry the consortium's own paths,
    which are public, and no rule separates those from a local mount without an
    exception list.
    """
    if "##fileformat=VCF" not in text[:4096]:
        return []
    findings = []
    for line in text.splitlines():
        if not line.startswith("##"):
            break
        for match in RUN_FOLDER_RE.findall(line):
            if any(ch in "123456789" for ch in match):
                findings.append(Finding(
                    path, "run-id-in-vcf-header",
                    f"the VCF header names a sequencing run, {redact(match)!r}"))
        for match in SPECIMEN_RE.findall(line):
            if any(ch in "123456789" for ch in match):
                findings.append(Finding(
                    path, "specimen-id-in-vcf-header",
                    f"the VCF header names a specimen, {redact(match)!r}"))
    return findings


# --------------------------------------------------------------------------------------
# Rules: does this look like personal data?
# --------------------------------------------------------------------------------------

def is_placeholder_barcode(value):
    value = str(value).strip().strip('"')
    if not value:
        return True
    # The Tier 2 and Tier 3 tables carry one metadata row under the header, in which this
    # column holds "Tumour sample identifier | VCF | vcf_v2.4" rather than a barcode. A
    # barcode is a single token; prose in this column is the metadata row, not a sample.
    if len(value) > 64 or " " in value or "|" in value:
        return True
    if value.upper() in PLACEHOLDER_BARCODES:
        return True
    if value.upper().startswith(("TEST", "EXAMPLE", "DUMMY", "FAKE", "SAMPLE", "PLACEHOLDER")):
        return True
    digit_runs = re.findall(r"\d+", value)
    if digit_runs and all(set(run) == {"0"} for run in digit_runs):
        # D00_00000_000000_Thyroid: the repository's redacted-barcode convention.
        return True
    if not digit_runs and value.upper() in {"TUMOUR", "TUMOR", "NORMAL"}:
        return True
    return False


def rule_real_sample_barcode(path, header, rows):
    findings = []
    for index, name in enumerate(header):
        if name not in BARCODE_COLUMNS:
            continue
        values = column_values(rows, index, skip_header=True)
        real = sorted({v for v in values if not is_placeholder_barcode(v)})
        if real:
            findings.append(Finding(
                path, "real-sample-barcode",
                f"column {name!r} holds {len(real)} barcode(s) that are not placeholders, "
                f"e.g. {redact(real[0])!r}"))
    return findings


#: A name column must sit next to a date column, and hold at least this many distinct
#: names. Both thresholds are measured from real exports: one carried 13 distinct names in
#: a column with dates immediately on either side, another 12 in a CreatedBy column with
#: CreatedDate immediately before it. An export records who did it *and when*, in that
#: order.
MIN_DISTINCT_NAMES = 3


def rule_person_names_beside_dates(path, header, rows):
    """The curation-export shape: a column of names immediately beside a column of dates.

    All three conditions are required, and each one is paying for itself:

      * person-shaped values, excluding the controlled vocabularies (NOT_A_NAME);
      * at least MIN_DISTINCT_NAMES distinct values, so a two-valued column cannot trip it;
      * a date column *adjacent* to the name column.

    Adjacency is what makes the rule usable. Without it, the OncoKB annotation columns of
    a Tier 2 table report themselves: `ONCOKB_DIAG_n_tumorType.name` holds
    "Polycythemia Vera" and its neighbours, which are person-shaped and are not in any
    vocabulary list, while a datetime column sat elsewhere in the same 604-column row. In
    an export that records a decision, the date of the decision is the next column along.
    """
    skip = bool(header)
    data_rows = rows[1:] if skip else rows
    if len(data_rows) < 5:
        return None
    width = max((len(r) for r in data_rows), default=0)
    name_columns, date_columns = [], set()
    for index in range(width):
        values = column_values(rows, index, skip_header=skip)
        if len(values) < 5:
            continue
        names = [v for v in values if looks_like_person(v)]
        dates = [v for v in values if DATE_RE.match(v)]
        if len(names) >= 0.6 * len(values) and len(set(names)) >= MIN_DISTINCT_NAMES:
            name_columns.append((index, sorted(set(names))))
        if len(dates) >= 0.6 * len(values):
            date_columns.add(index)
    for index, names in name_columns:
        neighbours = date_columns & {index - 1, index + 1}
        if not neighbours:
            continue
        label = header[index] if skip and index < len(header) else f"column {index + 1}"
        return Finding(
            path, "person-names-beside-dates",
            f"{label} holds {len(names)} distinct person-like names "
            f"(e.g. {redact(names[0])!r}) with a date column immediately beside it")
    return None


def looks_like_person(value):
    if not NAME_RE.match(value):
        return False
    tokens = re.split(r"[ '\-]", value.lower())
    return not any(token in NOT_A_NAME for token in tokens if token)


def rule_who_did_it_column(path, header, rows):
    for index, name in enumerate(header):
        if name.replace(" ", "_") not in WHO_DID_IT_COLUMNS:
            continue
        values = column_values(rows, index, skip_header=True)
        if len(values) >= 5:
            return Finding(
                path, "who-did-it-column",
                f"column {name!r} records who performed each row ({len(values)} values, "
                f"{len(set(values))} distinct)")
    return None


def nhs_checksum_ok(digits):
    """The NHS number check digit: weights 10..2 over the first nine, modulus 11."""
    if len(digits) != 10 or len(set(digits)) == 1:
        return False
    total = sum(int(d) * (10 - i) for i, d in enumerate(digits[:9]))
    check = 11 - (total % 11)
    if check == 11:
        check = 0
    if check == 10:
        return False
    return check == int(digits[9])


def rule_nhs_number_in_columns(path, header, rows):
    """A whole field of ten digits that satisfies the check digit.

    The check digit does most of the work: about one ten-digit number in eleven passes by
    chance, so the rule still needs to know which columns legitimately hold ten-digit
    numbers. Coordinates cannot (the longest human chromosome is 248,956,422 -- nine
    digits), but annotation identifiers can, and `ClinVar_RS` does. So: a column whose
    name says it identifies a person is reported on one hit, a column whose name says the
    number came from an annotation source is skipped, and anything else needs two distinct
    passing values.
    """
    person_hits, other_hits = set(), set()
    width = max((len(r) for r in rows), default=0)
    for index in range(width):
        name = header[index] if index < len(header) else ""
        is_person_column = bool(name) and bool(PERSON_ID_COLUMN_RE.search(name))
        if name and not is_person_column and (NUMERIC_COLUMN_RE.search(name)
                                              or ANNOTATION_ID_COLUMN_RE.search(name)):
            continue
        for value in column_values(rows, index, skip_header=bool(header)):
            if TEN_DIGITS_RE.match(value) and nhs_checksum_ok(value):
                (person_hits if is_person_column else other_hits).add(value)
    if person_hits:
        return Finding(path, "nhs-number",
                       f"{len(person_hits)} ten-digit value(s) satisfying the NHS number "
                       f"check digit, in a column named for a person identifier")
    if len(other_hits) >= 2:
        return Finding(path, "nhs-number",
                       f"{len(other_hits)} ten-digit fields satisfy the NHS number "
                       f"modulus-11 check digit")
    return None


def rule_nhs_number_in_text(path, text):
    hits = set()
    for match in FORMATTED_NHS_RE.finditer(text):
        digits = "".join(match.groups())
        if nhs_checksum_ok(digits):
            hits.add(digits)
    if hits:
        return Finding(path, "nhs-number",
                       f"{len(hits)} value(s) in 3-3-4 NHS number form satisfy the "
                       f"modulus-11 check digit")
    return None


# --------------------------------------------------------------------------------------
# Rules: name and path backstops
# --------------------------------------------------------------------------------------

def rule_report_binary(path):
    if logical_extension(path) in REPORT_EXTENSIONS:
        return Finding(path, "report-binary",
                       f"a {logical_extension(path)} outside docs/ and tests/, where a "
                       f"clinical report or an exported document would land")
    return None


def rule_known_bad_path(path):
    base = os.path.basename(path)
    for glob_pattern, why in BAD_FILENAME_GLOBS:
        if fnmatch.fnmatch(base, glob_pattern) or fnmatch.fnmatch(base.lower(), glob_pattern.lower()):
            return Finding(path, "known-bad-path", f"filename matches {glob_pattern!r}: {why}")
    for part in os.path.dirname(path).split("/"):
        if part.lower() in BAD_DIRECTORY_NAMES:
            return Finding(path, "known-bad-path",
                           f"sits in {part}/, {BAD_DIRECTORY_NAMES[part.lower()]}")
        if BAD_DIRECTORY_RE.match(part):
            return Finding(path, "known-bad-path",
                           f"sits in {part}/, which is where a run writes its output; point "
                           f"--output_dir outside the repository instead")
    return None


# --------------------------------------------------------------------------------------
# Driving the rules over one file
# --------------------------------------------------------------------------------------

def is_allowed(rel_path):
    rel_path = rel_path.replace(os.sep, "/").lstrip("./")
    return rel_path in ALLOWED_PATHS or rel_path.startswith(ALLOWED_PREFIXES)


def check_allowlisted_vcf(rel_path, data):
    """The one content rule that runs even where the file's directory is allowlisted.

    `ALLOWED_PREFIXES` is there because tests/, docs/ and reference_lists/ are full of
    files that look like real data and are not: 45-record fixture VCFs with real FORMAT
    fields, the curated SVIG-UK tables, the guideline PDFs. Skipping those directories
    whole was the cheap way to say so, and it left a hole. A fixture VCF under tests/ was
    never read at all, so nothing ever looked at its header, and a sequencing run and a
    specimen number sat in this repository's public history from the first commit.

    Only `rule_provenance_in_vcf_header` runs here, because it is the one whose findings
    are never legitimate anywhere: no fixture has a reason to name the run it came from.
    The cohort-size and sample-name rules stay behind the allowlist on purpose. The three
    SEQC2 VCFs under tests/ carry 8,922, 1,751 and 232 records under the consortium's own
    sample names, all of it public, and turning those rules on here would report all three
    on every run.
    """
    if data is None or len(data) > MAX_BYTES:
        return []
    if logical_extension(rel_path) != ".vcf":
        return []
    text = as_text(decompress(rel_path, data))
    if not text:
        return []
    return rule_provenance_in_vcf_header(rel_path, text)


def check_file(rel_path, data):
    """Every finding for one file. `data` is its bytes, or None if they could not be read."""
    findings = []
    if is_allowed(rel_path):
        return dedupe(check_allowlisted_vcf(rel_path, data))

    for rule in (rule_report_binary, rule_known_bad_path):
        found = rule(rel_path)
        if found:
            findings.append(found)

    extension = logical_extension(rel_path)
    if data is None or len(data) > MAX_BYTES:
        return findings
    if extension not in TABLE_EXTENSIONS + FREE_TEXT_EXTENSIONS + (".vcf",):
        return findings

    text = as_text(decompress(rel_path, data))
    if not text:
        return findings

    if extension == ".vcf":
        findings.extend(rule_cohort_sized_vcf(rel_path, text))
        findings.extend(rule_provenance_in_vcf_header(rel_path, text))
        found = rule_nhs_number_in_text(rel_path, text)
        if found:
            findings.append(found)
        return dedupe(findings)

    if extension in FREE_TEXT_EXTENSIONS:
        found = rule_nhs_number_in_text(rel_path, text)
        if found:
            findings.append(found)
        if extension == ".json":
            # A Tier 4 table is also written as JSON: one object per variant, so the
            # column names repeat once per record.
            records = text.count('"Tumor_Sample_Barcode"') or text.count('"SVIG_UK_CLASS"')
            if records > FIXTURE_MAX_RECORDS:
                findings.append(Finding(
                    rel_path, "pipeline-output-columns",
                    f"{records:,} records carrying the pipeline's own column names"))
        return dedupe(findings)

    delimiter = pick_delimiter(rel_path, text)
    rows = split_rows(text, delimiter)
    if not rows:
        return findings
    header = header_of(rows)
    data_lines = count_data_lines(text) - (1 if header else 0)

    single_rules = (
        rule_pipeline_output_columns(rel_path, header, rows),
        rule_cohort_sized_variant_table(rel_path, header, rows, data_lines),
        rule_person_names_beside_dates(rel_path, header, rows),
        rule_who_did_it_column(rel_path, header, rows),
        rule_nhs_number_in_columns(rel_path, header, rows),
    )
    findings.extend(f for f in single_rules if f)
    findings.extend(rule_real_sample_barcode(rel_path, header, rows))
    return dedupe(findings)


def dedupe(findings):
    seen, out = set(), []
    for finding in findings:
        key = (finding.path, finding.rule, finding.detail)
        if key not in seen:
            seen.add(key)
            out.append(finding)
    return out


# --------------------------------------------------------------------------------------
# Choosing what to check
# --------------------------------------------------------------------------------------

def git(args, cwd=None):
    result = subprocess.run(["git"] + args, cwd=cwd, capture_output=True)
    if result.returncode != 0:
        raise RuntimeError(result.stderr.decode("utf-8", "replace").strip())
    return result.stdout


def git_lines(args, cwd=None):
    out = git(args, cwd=cwd).decode("utf-8", "replace")
    return [line for line in out.split("\n") if line]


def staged_candidates(repo):
    """Paths staged for commit, with the *staged* bytes rather than what is on disk now --
    `git add` then edit would otherwise hide the content being committed."""
    paths = git_lines(["diff", "--cached", "--name-only", "--diff-filter=ACM"], cwd=repo)
    for path in paths:
        try:
            data = git(["show", f":{path}"], cwd=repo)
        except RuntimeError:
            data = None
        yield path, data


def disk_candidates(repo, paths):
    for path in paths:
        full = os.path.join(repo, path) if repo else path
        try:
            with open(full, "rb") as handle:
                data = handle.read(MAX_BYTES + 1)
        except (OSError, IsADirectoryError):
            data = None
        yield path, data


def candidates(args):
    if args.paths:
        resolved = []
        for path in args.paths:
            if os.path.isdir(path):
                for dirpath, dirnames, filenames in os.walk(path):
                    dirnames[:] = [d for d in dirnames if d != ".git"]
                    for name in filenames:
                        resolved.append(os.path.join(dirpath, name))
            else:
                resolved.append(path)
        return None, disk_candidates(None, resolved)
    repo = git(["rev-parse", "--show-toplevel"]).decode().strip()
    if args.staged:
        return repo, staged_candidates(repo)
    if args.untracked:
        return repo, disk_candidates(repo, git_lines(
            ["ls-files", "--others", "--exclude-standard"], cwd=repo))
    return repo, disk_candidates(repo, git_lines(["ls-files"], cwd=repo))


# --------------------------------------------------------------------------------------
# Entry point
# --------------------------------------------------------------------------------------

ADVICE = """\
If a finding is right:
  - do not commit it; run the pipeline with --output_dir outside this checkout
  - if it is already staged:   git restore --staged <path>
  - if it is already committed but unpushed: amend or reset before pushing. Once pushed,
    deleting it from the tip does NOT remove it from the published history; only rewriting
    the history does.
If a finding is wrong, the file belongs in ALLOWED_PREFIXES / ALLOWED_PATHS in
utils/check_no_sensitive_data.py, with a comment saying why, and the test file will hold
you to it."""


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Refuse pipeline output and clinical exports in this repository.",
        epilog="Exit status 0 clean, 1 findings, 2 could not run.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--staged", action="store_true",
                       help="check what is staged for commit (for a pre-commit hook)")
    group.add_argument("--untracked", action="store_true",
                       help="check untracked, non-ignored files sitting in the tree")
    parser.add_argument("paths", nargs="*",
                        help="check exactly these files or directories, in or out of a repo")
    parser.add_argument("--quiet", action="store_true", help="print findings only")
    args = parser.parse_args(argv)

    try:
        _repo, items = candidates(args)
    except (RuntimeError, FileNotFoundError) as error:
        print(f"check_no_sensitive_data: cannot run: {error}", file=sys.stderr)
        return 2

    findings, checked = [], 0
    for rel_path, data in items:
        checked += 1
        findings.extend(check_file(rel_path.replace(os.sep, "/"), data))

    if not findings:
        if not args.quiet:
            print(f"check_no_sensitive_data: {checked} file(s) checked, nothing found.")
        return 0

    by_path = {}
    for finding in findings:
        by_path.setdefault(finding.path, []).append(finding)
    print(f"check_no_sensitive_data: {len(findings)} finding(s) in {len(by_path)} file(s) "
          f"of {checked} checked\n", file=sys.stderr)
    for path in sorted(by_path):
        print(f"  {path}", file=sys.stderr)
        for finding in by_path[path]:
            print(f"      [{finding.rule}] {finding.detail}", file=sys.stderr)
    if not args.quiet:
        print("\n" + ADVICE, file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
