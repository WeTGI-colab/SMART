"""Nothing in this repository may look like pipeline output or a clinical export.

WHY THIS IS GUARDED
-------------------
This repository holds a tool and its fixtures. A patient cohort, a curation export or the
output of a run against real data must never enter it -- and once one has been committed
and pushed, deleting it from the tip does not remove it. Only rewriting the history does.

The ways in are mundane. A pipeline run with its output directory inside the checkout, a
file whose extension an ignore pattern did not quite match, and `git add` taking what it
finds are each enough on their own.

`.gitignore` is the obvious guard and the insufficient one: it would have stopped that
path and not the next run written somewhere else. So `utils/check_no_sensitive_data.py`
asks what a file *contains* -- does it carry the column sets this pipeline writes, a column
of names beside dates, a barcode that is not a placeholder, more rows than any fixture --
and only falls back on what it is called.

WHAT THESE TESTS ARE FOR
------------------------
A check with false positives gets switched off, and then the hole is open again with a
green tick over it. So the test that matters most here is not that the forbidden shapes
fire (`TestEveryForbiddenShapeIsCaught`); it is `TestTheRepositoryAsItStandsIsClean`, which runs the
check over all 192 tracked files and demands silence. Three false positives were found that
way while the check was being written, and each one is now a regression test in
`TestTheFalsePositivesFoundWhileCalibrating`:

  1. the delimiter was counted over the whole file, so `Final_result_tier2.tsv` -- 604 tabs
     and no commas in its header, commas inside its OncoKB citation columns -- was parsed
     as CSV and every column shifted;
  2. `ONCOKB_DIAG_n_tumorType.name` holds "Polycythemia Vera" and its neighbours, which are
     person-shaped and in no vocabulary list, so the names rule reported the pipeline's own
     annotation until it was made to require a date column *adjacent* to the name column;
  3. `ClinVar_RS` is a dbSNP rs number with its prefix stripped, so it is ten digits wide
     and roughly one in eleven satisfies the NHS number check digit -- seven did, in that
     one file.

The last group, `TestTheCalibrationConstantsStillHold`, re-measures the repository rather
than trusting the numbers written in the script: if someone commits a 200-record fixture,
the 45-record ceiling is wrong and this is where that is said out loud.
"""

import importlib.util
import os
import subprocess
import sys
import zipfile

import pytest

ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), "..", ".."))
SCRIPT = os.path.join(ROOT, "utils", "check_no_sensitive_data.py")

_spec = importlib.util.spec_from_file_location("check_no_sensitive_data", SCRIPT)
check = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(check)


# ---------------------------------------------------------------------------------------
# Helpers. Every dummy is written under pytest's tmp_path, which is outside the repository:
# a test for this must not put a forbidden-shaped file into the tree it is protecting.
# ---------------------------------------------------------------------------------------

# Invented names. A test for this must never carry a real one.
NAMES = ["Ada Lovelace", "Grace Hopper", "Alan Turing", "Barbara Liskov",
         "Edsger Dijkstra", "Donald Knuth"]
DATES = ["08/03/2026", "07/04/2026", "09/05/2026", "11/06/2026", "12/07/2026", "01/08/2026"]
# The repository's own public test variants.
VARIANTS = [("1", "114716123", "C", "T", "NRAS", "NM_002524.5", "c.38G>A", "p.Gly13Asp"),
            ("7", "140753336", "A", "T", "BRAF", "NM_004333.6", "c.1799T>A", "p.Val600Glu"),
            ("17", "7676088", "G", "C", "TP53", "NM_000546.6", "c.281C>G", "p.Ser94Ter"),
            ("3", "179218303", "G", "A", "PIK3CA", "NM_006218.4", "c.1633G>A", "p.Glu545Lys"),
            ("2", "208248388", "C", "T", "IDH1", "NM_005896.4", "c.395G>A", "p.Arg132His")]
SVIG_CODES = [f"O{i}" for i in range(1, 12)] + [f"B{i}" for i in range(1, 8)]

VCF_HEAD = ["##fileformat=VCFv4.2",
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
VCF_CHROM = ("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}")
# The FORMAT fields of a real DRAGEN call, as tests/verification5/data/dragen_redacted_subset.vcf
# carries them. They are deliberately NOT a trigger: that fixture is legitimate.
VCF_ROW = ("chr{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\tDP=412\tGT:AD:AF:DP:F1R2:F2R1:SB:MB"
           "\t0/1:210,202:0.4903:412:25,9:30,6:22,33,4,11:30,25,6,9")


def variants(n):
    return [VARIANTS[i % len(VARIANTS)] for i in range(n)]


def write(tmp_path, rel, text):
    path = tmp_path / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def findings_for(path):
    """Every finding for one file on disk, through the same entry point the hook uses."""
    rel = os.path.basename(str(path))
    with open(str(path), "rb") as handle:
        return check.check_file(rel, handle.read())


def rules_for(path):
    return {finding.rule for finding in findings_for(path)}


def run_cli(*args, cwd=ROOT):
    return subprocess.run([sys.executable, SCRIPT, *args],
                          cwd=cwd, capture_output=True, text=True)


# ---------------------------------------------------------------------------------------
# The dummy forbidden shapes
# ---------------------------------------------------------------------------------------

def curation_export_without_a_header(tmp_path):
    """A curation export: no header row, 18 columns, names in 15 and 17, dates in 14 and 16.

    Named innocuously on purpose. The filename backstop must not be what catches this.
    """
    lines = []
    for i, (c, p, r, a, g, tx, hc, hp) in enumerate(variants(60)):
        lines.append("\t".join([f"{c}:{p}-{r}-{a}", "Myeloid", c, p, r, a, g, tx, hc, hp,
                                "SNP", "Missense", "ONC", DATES[i % 6], NAMES[i % 6],
                                DATES[(i + 1) % 6], NAMES[(i + 2) % 6], "Curated"]))
    return write(tmp_path, "monthly_dump.txt", "\n".join(lines) + "\n")


def curation_export_with_a_header(tmp_path):
    """The other export in this project (631 rows): CreatedBy/CuratedBy beside their dates."""
    lines = ["VariantChr,VariantPosition,VariantREF,VariantALT,Gene,Transcript,HGVSc,HGVSp,"
             "Classification,CreatedDate,CreatedBy,CuratedDate,CuratedBy,VariantStatus"]
    for i, (c, p, r, a, g, tx, hc, hp) in enumerate(variants(60)):
        lines.append(",".join([c, p, r, a, g, tx, hc, hp, "ONC", DATES[i % 6], NAMES[i % 6],
                               DATES[(i + 1) % 6], NAMES[(i + 3) % 6], "Curated"]))
    return write(tmp_path, "lab_list.csv", "\n".join(lines) + "\n")


def tier1_maf(tmp_path, rows=60, barcode="D24_12345_190524_Thyroid"):
    lines = ["#SMART_VERSION 2.0.0",
             "NCBI_Build\tHugo_Symbol\tTumor_Sample_Barcode\tHGVSp_Short\tChromosome\t"
             "Start_Position\tEnd_Position\tReference_Allele\tTumor_Seq_Allele2"]
    for c, p, r, a, g, tx, hc, hp in variants(rows):
        lines.append("\t".join(["GRCh38", g, barcode, hp, f"chr{c}", p, p, r, a]))
    return write(tmp_path, "table_one.maf", "\n".join(lines) + "\n")


def tier4_table(tmp_path, rows=10):
    """Only ten rows: the Tier 4 column set alone has to be enough."""
    lines = ["\t".join(["Tumor_Sample_Barcode", "Hugo_Symbol", "HGVSc", "SVIG_UK_CLASS",
                        "SVIG_UK_SCORE"] + SVIG_CODES)]
    for c, p, r, a, g, tx, hc, hp in variants(rows):
        lines.append("\t".join(["CURATED", g, hc, "Oncogenic", "10"] + [""] * len(SVIG_CODES)))
    return write(tmp_path, "t4.tsv", "\n".join(lines) + "\n")


def vcf(tmp_path, name, records, sample):
    body = [VCF_ROW.format(c=c, p=p, r=r, a=a) for c, p, r, a, *_ in variants(records)]
    return write(tmp_path, name,
                 "\n".join(VCF_HEAD + [VCF_CHROM.format(sample=sample)] + body) + "\n")


def nhs_worklist(tmp_path):
    return write(tmp_path, "worklist.tsv",
                 "Patient_NHS_Number\tHugo_Symbol\tHGVSc\n"
                 f"{valid_nhs_number(400000000)}\tTP53\tc.281C>G\n")


def valid_nhs_number(seed):
    """A ten-digit number satisfying the modulus-11 check digit. Constructed, not real."""
    for tail in range(1000):
        body = f"{seed + tail:09d}"
        total = sum(int(d) * (10 - i) for i, d in enumerate(body))
        digit = 11 - (total % 11)
        digit = 0 if digit == 11 else digit
        if digit != 10 and len(set(body + str(digit))) > 1:
            return body + str(digit)
    raise AssertionError("no valid number in range")


def word_report(tmp_path):
    path = tmp_path / "summary.docx"
    with zipfile.ZipFile(str(path), "w") as archive:
        archive.writestr("word/document.xml", "<w:document/>")
    return path


# ---------------------------------------------------------------------------------------

class TestTheRepositoryAsItStandsIsClean:
    """The test that decides whether anyone keeps the check.

    A false positive here is worse than no check at all: it gets the check disabled, and
    the next export goes in under a green tick.
    """

    def test_no_tracked_file_is_reported(self):
        result = run_cli()
        assert result.returncode == 0, (
            "the check fires on legitimate committed content, which is how a check gets "
            f"switched off:\n{result.stdout}\n{result.stderr}")

    def test_it_really_did_look_at_every_tracked_file(self):
        """A check that silently scanned nothing would also pass the test above."""
        tracked = subprocess.run(["git", "ls-files"], cwd=ROOT,
                                 capture_output=True, text=True).stdout.split()
        assert len(tracked) > 150
        assert f"{len(tracked)} file(s) checked" in run_cli().stdout

    @pytest.mark.parametrize("rel", [
        # The content the task of calibration named, one test each so a failure says which.
        "reference_lists/svig_uk_canonical_variants.tsv",
        "reference_lists/svig_uk_functional_assay_scores.tsv",
        "reference_lists/svig_uk_functional_assays.tsv",
        "reference_lists/svig_uk_gene_specific_splice.tsv",
        "reference_lists/svig_uk_vcep_population_thresholds.tsv",
        "reference_lists/oncokb_transcripts_summary.tsv",
        "docs/guidelines/svig-uk_guidelines_v10.pdf",
        "docs/guidelines/svig-uk_supplementary_material.pdf",
        "docs/example-output.html",
        "docs/fields.md",
        "docs/SMART_pipeline_metadata.docx",
        "tests/verification1/verification1.vcf",
        "tests/verification1/verification1.vcf.gz",
        "tests/verification1/empty_columns_allowed.tsv",
        "tests/verification2/FFG_GZ_T_24h-B_VS_WGS_IL_N_1.bwa.strelka.subsample.vcf.gz",
        "tests/verification3/section_312.docx",
        "tests/verification4/vcfs/par_sample_A.vcf.gz",
        "tests/verification5/data/dragen_redacted_subset.vcf",
        "tests/verification5/data/oncokb_response_frozen.json",
    ])
    def test_named_legitimate_files_are_not_reported(self, rel):
        assert os.path.exists(os.path.join(ROOT, rel)), f"{rel} has moved; retune the check"
        with open(os.path.join(ROOT, rel), "rb") as handle:
            found = check.check_file(rel, handle.read())
        assert found == [], f"{rel}: {[f.detail for f in found]}"

    def test_there_is_no_data_directory_in_the_checkout(self):
        """The cohorts, their classifications, every run and the post-run analysis moved to
        SMART_data/, outside the repository. They used to sit under data/, gitignored but
        present, and "gitignored but present" survives neither a `git add -f` nor an edited
        pattern nor a `COPY . /app` -- all three of which have now happened to this group in
        one repository or another. Outside the checkout there is nothing left to get wrong."""
        assert not os.path.isdir(os.path.join(ROOT, "data")), (
            "data/ is back in the checkout. Real cohort data belongs in SMART_data/, outside "
            "the repository; see the ALLOWED_PATHS comment in utils/check_no_sensitive_data.py")

    def test_the_allowlist_is_empty(self):
        """Every exception is a path the checker is blind to, so the number of exceptions is
        the size of the blind spot. It was four; it is now none."""
        assert check.ALLOWED_PATHS == (), (
            f"{len(check.ALLOWED_PATHS)} allowlisted path(s): {check.ALLOWED_PATHS}. "
            "An exception needs a comment saying why the file is legitimate.")


class TestEveryForbiddenShapeIsCaught:
    """One test per rule, against a dummy that mimics the real thing."""

    def test_a_curation_export_with_no_header_is_caught_by_its_content(self, tmp_path):
        """A curation export's shape. The filename here is innocuous, so the names rule is
        the only thing that can catch it -- which is the point: the next export will not
        be called anything the filename backstop recognises."""
        assert "person-names-beside-dates" in rules_for(
            curation_export_without_a_header(tmp_path))

    def test_a_curation_export_with_a_header_is_caught_three_ways(self, tmp_path):
        rules = rules_for(curation_export_with_a_header(tmp_path))
        assert {"person-names-beside-dates", "who-did-it-column",
                "cohort-sized-variant-table"} <= rules

    def test_a_tier1_maf_is_caught_by_its_column_set(self, tmp_path):
        rules = rules_for(tier1_maf(tmp_path))
        assert "pipeline-output-columns" in rules
        assert "cohort-sized-variant-table" in rules

    def test_a_tier4_table_is_caught_on_its_column_set_alone(self, tmp_path):
        """Ten rows, so the row count cannot be what catches it: committing a short slice
        of real output is the same disclosure as committing all of it."""
        assert "pipeline-output-columns" in rules_for(tier4_table(tmp_path))

    def test_a_cohort_sized_vcf_is_caught(self, tmp_path):
        rules = rules_for(vcf(tmp_path, "cohort.vcf", 60, "D24_12345_190524_Thyroid"))
        assert "cohort-sized-vcf" in rules

    def test_a_single_patient_vcf_is_caught_by_its_barcode(self, tmp_path):
        """Five records: under every size threshold. The barcode is what gives it away."""
        rules = rules_for(vcf(tmp_path, "one.vcf", 5, "D24_12345_190524_Thyroid"))
        assert "real-sample-barcode" in rules
        assert "cohort-sized-vcf" not in rules

    def test_an_nhs_number_in_a_person_column_is_caught_on_one_value(self, tmp_path):
        assert "nhs-number" in rules_for(nhs_worklist(tmp_path))

    @pytest.mark.parametrize("name", ["summary.docx", "run_notes.pdf", "cohort.xlsx"])
    def test_a_report_binary_outside_docs_and_tests_is_caught(self, tmp_path, name):
        """A clinical report or an exported workbook would land here."""
        path = tmp_path / name
        path.write_bytes(b"%PDF-1.4\n")
        assert "report-binary" in rules_for(path)

    @pytest.mark.parametrize("rel,rule", [
        ("jack_list_v2.txt", "known-bad-path"),
        ("jack2.csv", "known-bad-path"),
        ("Final_result_tier3.tsv", "known-bad-path"),
        ("x.oncoKB.maf", "known-bad-path"),
        ("variant_counts.txt", "known-bad-path"),
        ("output/FINAL_Table/anything.txt", "known-bad-path"),
        ("output_v201/anything.txt", "known-bad-path"),
        ("results/anything.txt", "known-bad-path"),
        ("OriginalVcf/anything.txt", "known-bad-path"),
    ])
    def test_the_filename_backstop(self, rel, rule):
        """The cheapest rule and the easiest to evade -- rename the file and it is gone.
        It is here for the case where the content rules cannot see inside (an empty file, a
        format nothing parses), not as the mechanism."""
        assert {f.rule for f in check.check_file(rel, b"")} == {rule}

    def test_an_empty_file_in_an_output_directory_is_still_caught(self):
        """Pointing --output_dir inside the checkout is the mechanism to guard against. The
        path is evidence even when the file has no content yet."""
        found = check.check_file("data/run_2026/output_v201/variant_counts.txt", b"")
        assert found and found[0].rule == "known-bad-path"


class TestTheFalsePositivesFoundWhileCalibrating:
    """Each of these fired on legitimate content while the check was being written. They
    are regression tests, not hypotheticals."""

    def test_a_tsv_whose_data_contains_commas_is_parsed_by_tabs(self, tmp_path):
        """Final_result_tier2.tsv: 604 tabs and no commas in the header, commas inside the
        OncoKB citation and treatment columns. Counting separators over the whole file
        chose ',', every column shifted, and the barcode rule then reported a sentence of
        prose as a sample barcode."""
        text = ("Hugo_Symbol\tCitation\tLevel\n"
                "TP53\tFortuno et al. 2021, An updated model, with commas\t1\n" * 1)
        path = write(tmp_path, "citations.tsv", text)
        assert check.pick_delimiter(str(path), path.read_text()) == "\t"

    def test_the_tier2_metadata_row_is_not_mistaken_for_a_barcode(self, tmp_path):
        """The Tier 2 and Tier 3 tables carry one metadata row under the header, in which
        Tumor_Sample_Barcode holds "Tumour sample identifier | VCF | vcf_v2.4". A barcode
        is a single token; prose in that column is the metadata row."""
        assert check.is_placeholder_barcode("Tumour sample identifier | VCF | vcf_v2.4")
        path = write(tmp_path, "tier2.tsv",
                     "Hugo_Symbol\tTumor_Sample_Barcode\n"
                     "Gene symbol | VEP | 114.2\tTumour sample identifier | VCF | vcf_v2.4\n"
                     "TP53\tCURATED\n")
        assert "real-sample-barcode" not in rules_for(path)

    def test_oncokb_tumour_type_names_do_not_look_like_people(self, tmp_path):
        """ONCOKB_DIAG_n_tumorType.name holds "Polycythemia Vera" and its neighbours:
        person-shaped, in no vocabulary list, and sitting in the same row as a datetime
        column somewhere among 604 columns. Requiring the date column to be *adjacent* is
        what fixed it -- in an export, the date of a decision is the next column along."""
        lines = ["Hugo_Symbol\tONCOKB_DIAG_0_tumorType.name\tONCOKB_DATA_VERSION\tRetrieved"]
        for i in range(30):
            disease = ["Polycythemia Vera", "Essential Thrombocythemia",
                       "Blastic Plasmacytoid Dendritic", "Hairy Cell"][i % 4]
            lines.append(f"TP53\t{disease}\tv4.28\t2026-09-17")
        path = write(tmp_path, "annotated.tsv", "\n".join(lines) + "\n")
        assert "person-names-beside-dates" not in rules_for(path)

    def test_ten_digit_dbsnp_ids_are_not_nhs_numbers(self, tmp_path):
        """ClinVar_RS is an rs number with its prefix stripped. Seven of them satisfied the
        NHS check digit in a Tier 2 table measured here -- about one in eleven, as expected."""
        passing = [n for n in ["1478319097", "1569008655", "1576744604", "1601516118",
                               "1064793256", "1554373959", "1555290468"]
                   if check.nhs_checksum_ok(n)]
        assert passing, "pick rs numbers that do pass, or this proves nothing"
        lines = ["Hugo_Symbol\tClinVar_RS\tREVEL"] + [f"TP53\t{n}\t0.9" for n in passing * 2]
        path = write(tmp_path, "ids.tsv", "\n".join(lines) + "\n")
        assert "nhs-number" not in rules_for(path)

    def test_verdict_words_that_look_like_names_are_not_names(self, tmp_path):
        """"Likely Oncogenic" in reference_lists/svig_uk_canonical_variants.tsv is two
        capitalised words next to a retrieval date."""
        lines = ["gene\tassessment\tretrieved"]
        for i in range(60):
            lines.append(f"TP53\t{'Likely Oncogenic' if i % 2 else 'Not Available'}"
                         f"\t2026-09-17")
        assert "person-names-beside-dates" not in rules_for(
            write(tmp_path, "assessments.tsv", "\n".join(lines) + "\n"))

    def test_real_caller_format_fields_are_not_a_trigger_on_their_own(self, tmp_path):
        """`tests/verification5/data/dragen_redacted_subset.vcf` is five records of genuine
        DRAGEN output with GT:SQ:AD:AF:F1R2:F2R1:DP:SB:MB, kept deliberately. FORMAT shape
        therefore cannot discriminate, and the VCF rules use size and sample name instead."""
        assert rules_for(vcf(tmp_path, "fixture.vcf", 5, "D00_00000_000000_Thyroid")) == set()

    def test_a_large_reference_table_without_variants_is_not_a_cohort(self, tmp_path):
        """reference_lists/svig_uk_functional_assay_scores.tsv has 2,318 rows and
        oncokb_transcripts_summary.tsv has 1,008; row count alone must report nothing, or
        every curated reference table becomes a finding."""
        lines = ["assay_id\tprotein\tpct_wt"] + [f"TP53_median\tA{i}D\t14.45" for i in range(2318)]
        assert rules_for(write(tmp_path, "scores.tsv", "\n".join(lines) + "\n")) == set()

    def test_prose_naming_two_people_is_not_an_export(self, tmp_path):
        """A methods note or a README legitimately says who did what."""
        assert rules_for(write(tmp_path, "methods.md",
                               "Curated by Ada Lovelace on 08/03/2026 and reviewed by "
                               "Grace Hopper on 09/03/2026.\n")) == set()


class TestTheRulesAreNarrowWhereTheyNeedToBe:

    @pytest.mark.parametrize("barcode", [
        "TUMOR", "TUMOUR", "NORMAL", "CURATED", "PISCIS_test",     # used in tests/ and runs
        "D00_00000_000000_Thyroid",                                # the redaction convention
        "D00_Thyroid", "TEST_SAMPLE", "EXAMPLE_1", "SampA",
    ])
    def test_the_placeholders_this_repository_uses_are_placeholders(self, barcode):
        assert check.is_placeholder_barcode(barcode)

    @pytest.mark.parametrize("barcode", [
        "D24_12345_190524_Thyroid", "D26_00123_120326_Lung", "WGS_IL_N_1_47382",
    ])
    def test_a_barcode_with_real_digits_in_it_is_not_a_placeholder(self, barcode):
        assert not check.is_placeholder_barcode(barcode)

    def test_the_nhs_check_digit_is_the_real_one(self):
        """Weights 10..2 over the first nine digits, modulus 11. 9434765919 is the number
        used in the NHS Digital documentation as a valid example."""
        assert check.nhs_checksum_ok("9434765919")
        assert not check.nhs_checksum_ok("9434765918")
        assert not check.nhs_checksum_ok("0000000000"), "a repdigit is a placeholder"
        assert not check.nhs_checksum_ok("943476591")

    def test_nine_digit_coordinates_cannot_be_nhs_numbers(self, tmp_path):
        """The longest human chromosome ends at 248,956,422 -- nine digits. A genomic
        coordinate can never be ten digits wide, which is why the rule requires exactly
        ten and refuses partial matches."""
        lines = ["Chromosome\tStart_Position"] + ["chr1\t248956422"] * 20
        assert "nhs-number" not in rules_for(
            write(tmp_path, "coords.tsv", "\n".join(lines) + "\n"))

    def test_a_single_unexplained_ten_digit_number_is_not_reported(self, tmp_path):
        """One passing value in an unnamed column is more likely an accession than a
        disclosure, so two are required. Stated as a test because it is a real gap: a
        single NHS number in an unlabelled column is not caught."""
        lines = ["Hugo_Symbol\tsome_number"] + [f"TP53\t{valid_nhs_number(500000000)}"]
        assert "nhs-number" not in rules_for(
            write(tmp_path, "one.tsv", "\n".join(lines) + "\n"))

    def test_two_distinct_names_are_not_enough(self, tmp_path):
        """A two-valued column is a vocabulary, not a staff list. The two exports had 13
        and 12 distinct names."""
        lines = []
        for i in range(30):
            lines.append("\t".join([DATES[i % 2], NAMES[i % 2], "TP53"]))
        assert "person-names-beside-dates" not in rules_for(
            write(tmp_path, "two.tsv", "\n".join(lines) + "\n"))

    def test_four_rows_are_not_enough(self, tmp_path):
        """An example in a doc is a handful of rows; an export is not."""
        lines = ["\t".join([DATES[i], NAMES[i], "TP53"]) for i in range(4)]
        assert rules_for(write(tmp_path, "few.tsv", "\n".join(lines) + "\n")) == set()

    def test_the_row_count_rule_is_exactly_at_the_fixture_ceiling(self, tmp_path):
        """45 records is a fixture; 46 is not. A real cohort and its tables carry around a
        thousand each, so the exact boundary is not load-bearing -- but it must not drift downwards into the
        fixtures."""
        head = "Hugo_Symbol\tHGVSc\n"
        at = head + "".join("TP53\tc.281C>G\n" for _ in range(check.FIXTURE_MAX_RECORDS))
        over = at + "TP53\tc.281C>G\n"
        assert "cohort-sized-variant-table" not in rules_for(write(tmp_path, "at.tsv", at))
        assert "cohort-sized-variant-table" in rules_for(write(tmp_path, "over.tsv", over))

    def test_no_finding_reprints_the_data_it_objects_to(self, tmp_path):
        """A CI log is published too. Evidence is redacted to initials for that reason."""
        findings = findings_for(curation_export_with_a_header(tmp_path))
        assert findings
        blob = " ".join(f.detail for f in findings)
        for name in NAMES:
            assert name not in blob, "a finding printed a person's name"
            assert name.split()[1] not in blob, "a finding printed a surname"
        assert "A** L*****" in blob or "A**" in blob, "the evidence should still be legible"


class TestTheVcfHeaderIsReadForProvenance:
    """The header is where an identifier hides.

    The sample column is the obvious place to look and `rule_cohort_sized_vcf` already
    reads it. Nobody reads the `##` lines. A variant caller writes its own command line up
    there, the command line names the input BAM, and the BAM is named after the sequencing
    run and the specimen it came from. One committed fixture in this repository carried
    exactly that, with the sample column tidy and the header untouched.

    Every identifier below is invented. It has the shape of the real thing and is not one.
    """

    RUN_FOLDER = "251104_M00999_0042_000000000-AB1CD"
    SPECIMEN = "W2599999-01"

    def header(self, *extra, body=True):
        """A small VCF: the two header lines a caller always writes, plus `extra`."""
        lines = ["##fileformat=VCFv4.2", "##source=SomeCaller 1.0", *extra,
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
        if body:
            lines.append("chr17\t7676088\t.\tG\tC\t.\tPASS\tDP=412")
        return "\n".join(lines) + "\n"

    def rules(self, text):
        return [f.rule for f in check.rule_provenance_in_vcf_header("x.vcf", text)]

    def test_a_sequencing_run_in_a_header_line_is_reported(self):
        text = self.header(f"##reference=/mnt/runs/{self.RUN_FOLDER}/genome/hg38.fa")
        assert self.rules(text) == ["run-id-in-vcf-header"]

    def test_a_specimen_number_joined_by_an_underscore_is_reported(self):
        """The case a `\\b` anchor silently misses, and the one that actually happened.

        A specimen number does not arrive on its own. It arrives inside a BAM filename,
        with an underscore on either side of it. An underscore is a word character, so
        `\\bW2599999\\b` never fires there and the rule would have reported nothing at all.
        The regex uses a lookbehind for that reason; this test is what holds it to it.
        """
        text = self.header(
            f"##SomeCaller_cmdline=-b panel_{self.SPECIMEN}_S7.bam -g /mnt/refs/hg38")
        assert self.rules(text) == ["specimen-id-in-vcf-header"]

    def test_both_shapes_in_one_line_are_reported_separately(self):
        text = self.header(
            f"##SomeCaller_cmdline=-b /mnt/out/{self.RUN_FOLDER}/BAMs/x_{self.SPECIMEN}_S7.bam")
        assert sorted(self.rules(text)) == ["run-id-in-vcf-header", "specimen-id-in-vcf-header"]

    @pytest.mark.parametrize("placeholder", [
        "000000_M00000_0000_000000000-00000",
        "W0000000",
        "W0000000-00",
    ])
    def test_an_all_zeros_placeholder_is_not_reported(self, placeholder):
        """This repository redacts by zeroing the digits and keeping the shape -- the same
        convention `is_placeholder_barcode` follows for sample names. A rule that fired on
        a redacted name would punish the person who did the redacting."""
        text = self.header(f"##SomeCaller_cmdline=-b panel_{placeholder}_S0.bam")
        assert self.rules(text) == []

    def test_a_line_below_the_header_is_not_scanned(self):
        """The rule stops at the first line that is not a `##` line. A body row is read by
        the column rules, which know what its fields mean; scanning a whole 8,922-record
        VCF for these two shapes would cost more than it finds."""
        lines = ["##fileformat=VCFv4.2",
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                 f"chr17\t7676088\t.\tG\tC\t.\tPASS\tSRC=panel_{self.SPECIMEN}_S7.bam"]
        assert self.rules("\n".join(lines) + "\n") == []

    def test_a_file_that_is_not_a_vcf_is_left_alone(self):
        assert self.rules(f"some notes about panel_{self.SPECIMEN}_S7.bam\n") == []

    def test_the_finding_does_not_reprint_the_identifier(self):
        """A CI log is published. Saying which rule fired is the point; saying the run
        number out loud would republish what the rule exists to keep out."""
        text = self.header(f"##reference=/mnt/runs/{self.RUN_FOLDER}/hg38.fa")
        blob = " ".join(f.detail for f in
                        check.rule_provenance_in_vcf_header("x.vcf", text))
        assert self.RUN_FOLDER not in blob
        assert "M00999" not in blob
        assert "2*****" in blob, "the evidence should still be legible"

    @pytest.mark.parametrize("rel", [
        "tests/verification2/FFG_GZ_T_24h-B_VS_WGS_IL_N_1.bwa.muTect2.subsample.vcf.gz",
        "tests/verification2/FFG_GZ_T_24h-B_VS_WGS_IL_N_1.bwa.somaticSniper.subsample.vcf.gz",
        "tests/verification2/FFG_GZ_T_24h-B_VS_WGS_IL_N_1.bwa.strelka.subsample.vcf.gz",
    ])
    def test_the_benchmark_vcfs_stay_clean(self, rel):
        """The three SEQC2 subsamples carry the consortium's own directory paths and input
        BAM names in their headers. Those are published, and the rule must not touch them:
        it looks for two identifier shapes, not for absolute paths, because no rule can
        tell a consortium's path from a local mount without an exception list.
        """
        path = os.path.join(ROOT, rel)
        assert os.path.exists(path), f"{rel} has moved; this test needs the new path"
        with open(path, "rb") as handle:
            text = check.as_text(check.decompress(path, handle.read()))
        assert "##fileformat=VCF" in text[:4096], "not read as a VCF; the test proves nothing"
        assert check.rule_provenance_in_vcf_header(rel, text) == []

    def test_the_rule_reaches_a_vcf_under_an_allowlisted_prefix(self):
        """This is the whole point, and it did not hold at first. Every VCF in this
        repository lives under tests/, which is allowlisted, and `check_file` used to
        return before any content rule ran. The commit hook therefore could not have
        caught the header that prompted this rule, at the only path where a VCF here
        actually sits. `check_allowlisted_vcf` is the exception that closes it.
        """
        text = self.header(f"##reference=/mnt/runs/{self.RUN_FOLDER}/hg38.fa")
        assert check.is_allowed("tests/verification2/anything.vcf")
        inside = check.check_file("tests/verification2/anything.vcf", text.encode())
        assert [f.rule for f in inside] == ["run-id-in-vcf-header"]
        outside = check.check_file("anything.vcf", text.encode())
        assert [f.rule for f in outside] == ["run-id-in-vcf-header"]

    def test_the_allowlist_exception_is_only_this_one_rule(self):
        """The exception is deliberately narrow. A fixture VCF with more records than any
        hand-built fixture, under the consortium's own sample name, is exactly what the
        three SEQC2 files under tests/ are, and reporting those on every run is how a
        check stops being read. So the cohort-size and sample-name rules stay behind the
        allowlist, and only the header rule comes through.
        """
        lines = ["##fileformat=VCFv4.2", "##source=SomeCaller 1.0",
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNOT_A_PLACEHOLDER"]
        lines += [f"chr1\t{1000 + i}\t.\tA\tG\t.\tPASS\tDP=30\tGT\t0/1"
                  for i in range(check.FIXTURE_MAX_RECORDS + 50)]
        text = "\n".join(lines) + "\n"

        inside = check.check_file("tests/verification2/big.vcf", text.encode())
        assert inside == [], f"the allowlist exception let more through: {inside}"

        outside = {f.rule for f in check.check_file("big.vcf", text.encode())}
        assert "cohort-sized-vcf" in outside, "the fixture does not trip the rule it should"
        assert "real-sample-barcode" in outside


class TestTheAllowlistEarnsItsPlace:
    """An allowlist is where a check goes to die. These tests keep it honest."""

    def test_every_allowlisted_prefix_exists(self):
        for prefix in check.ALLOWED_PREFIXES:
            assert os.path.isdir(os.path.join(ROOT, prefix)), prefix

    def test_every_allowlisted_path_exists_and_is_tracked(self):
        tracked = set(subprocess.run(["git", "ls-files"], cwd=ROOT,
                                     capture_output=True, text=True).stdout.split())
        for rel in check.ALLOWED_PATHS:
            assert os.path.exists(os.path.join(ROOT, rel)), rel
            assert rel in tracked, f"{rel} is allowlisted but not committed; drop the entry"

    def test_no_data_directory_is_allowlisted(self):
        """ALLOWED_PATHS is empty and must stay that way unless something is argued into it;
        `data/` must never become a prefix, because that is where a run would land."""
        assert check.ALLOWED_PATHS == ()
        assert not check.is_allowed("data/any_run/export.txt")
        assert not check.is_allowed("data/any_run/output/Final_result_tier1.maf")
        assert "data/" not in check.ALLOWED_PREFIXES

    def test_a_forbidden_shaped_file_under_an_allowlisted_prefix_is_not_reported(self, tmp_path):
        """Said out loud because it is the cost of the allowlist: pipeline output committed
        under tests/ is invisible to this check. That is deliberate -- verification1's
        45-record VCF and its MAF outputs live there -- and it is the one place where a
        reviewer, not this script, is the control."""
        assert check.check_file("tests/verification9/Final_result_tier1.maf", b"x") == []
        assert check.check_file("docs/anything.pdf", b"%PDF-") == []

    def test_configs_and_code_are_not_parsed_for_columns(self):
        """Config.yaml declares every MAF column by name, nine copies of it are committed,
        and docs/fields.md documents all of them. A rule that fired on those would be
        switched off within the week; the cost is that a cohort pasted into YAML or
        Markdown is not caught."""
        yaml_text = b"fields:\n  Tumor_Sample_Barcode:\n    tier: 3\n  Hugo_Symbol:\n"
        assert check.check_file("some/Config.yaml", yaml_text) == []
        assert check.check_file("scripts/post_analysis.py",
                                b"Tumor_Sample_Barcode Hugo_Symbol Chromosome") == []


class TestTheCalibrationConstantsStillHold:
    """The script's thresholds are measurements of this repository. Re-measure them, so
    that a future commit cannot quietly invalidate the numbers written in the comments."""

    #: Three committed VCFs are much larger than any other fixture, and legitimately: they
    #: are public subsamples of one benchmarking dataset, kept so that verification2 can
    #: compare three somatic callers on the same input. They were measured while writing
    #: this test, which is the only reason the numbers are here rather than guessed at.
    CALLER_SUBSAMPLES = {
        "tests/verification2/FFG_GZ_T_24h-B_VS_WGS_IL_N_1.bwa.muTect2.subsample.vcf.gz": 8922,
        "tests/verification2/FFG_GZ_T_24h-B_VS_WGS_IL_N_1.bwa.somaticSniper.subsample.vcf.gz": 1751,
        "tests/verification2/FFG_GZ_T_24h-B_VS_WGS_IL_N_1.bwa.strelka.subsample.vcf.gz": 232,
    }

    def fixture_record_counts(self):
        import glob
        import gzip
        counts = {}
        patterns = ["tests/verification*/*.vcf", "tests/verification*/*.vcf.gz",
                    "tests/verification*/vcfs/*.vcf.gz", "tests/verification5/data/*.vcf"]
        for pattern in patterns:
            for path in glob.glob(os.path.join(ROOT, pattern)):
                opener = gzip.open if path.endswith(".gz") else open
                try:
                    with opener(path, "rt", errors="replace") as handle:
                        counts[os.path.relpath(path, ROOT)] = sum(
                            1 for line in handle if line.strip() and not line.startswith("#"))
                except OSError:
                    continue
        return counts

    def test_no_single_sample_fixture_exceeds_the_declared_ceiling(self):
        """The ceiling describes the hand-built fixtures, not the caller subsamples."""
        counts = self.fixture_record_counts()
        assert counts, "no fixture VCFs found; the paths in this test have moved"
        over = {k: v for k, v in counts.items()
                if v > check.FIXTURE_MAX_RECORDS and k not in self.CALLER_SUBSAMPLES}
        assert not over, (
            f"these fixtures exceed FIXTURE_MAX_RECORDS={check.FIXTURE_MAX_RECORDS}: {over}. "
            "Either the fixture is too big to be a fixture, or the constant in "
            "utils/check_no_sensitive_data.py needs raising -- deliberately, with the new "
            "number recorded here.")

    def test_the_ceiling_is_actually_attained(self):
        """45 is not a round number plucked out of the air: it is what verification1.vcf and
        par_sample_A.vcf.gz carry. If no fixture reaches it, it has drifted upwards and the
        check is looser than it needs to be."""
        counts = {k: v for k, v in self.fixture_record_counts().items()
                  if k not in self.CALLER_SUBSAMPLES}
        assert max(counts.values()) == check.FIXTURE_MAX_RECORDS

    def test_the_large_caller_subsamples_are_still_where_they_are_assumed_to_be(self):
        """The row-count rule survives these three files only because they sit under the
        allowlisted tests/ prefix. If one is ever moved out of tests/, the rule will report
        it -- correctly, on the evidence available to it -- and this test is the warning
        that it is about to happen."""
        counts = self.fixture_record_counts()
        for rel, expected in self.CALLER_SUBSAMPLES.items():
            assert counts.get(rel) == expected, (
                f"{rel} now has {counts.get(rel)} records, not {expected}")
            assert check.is_allowed(rel), f"{rel} has left the allowlisted prefixes"

    def test_the_four_methodology_files_are_the_only_data_files_committed(self):
        """The forward-looking half of the audit: if a fifth file appears under data/, this
        test says so before the check's allowlist silently blesses it."""
        tracked = subprocess.run(["git", "ls-files", "data/"], cwd=ROOT,
                                 capture_output=True, text=True).stdout.split()
        assert set(tracked) == set(check.ALLOWED_PATHS), (
            f"what is committed under data/ has changed: {sorted(set(tracked))}")


class TestTheCommandLineContract:
    """What a hook and a CI step depend on."""

    def test_exit_status_is_zero_when_clean(self, tmp_path):
        write(tmp_path, "readme.md", "nothing here\n")
        assert run_cli(str(tmp_path), cwd=str(tmp_path)).returncode == 0

    def test_exit_status_is_one_when_something_is_found(self, tmp_path):
        tier1_maf(tmp_path)
        assert run_cli(str(tmp_path), cwd=str(tmp_path)).returncode == 1

    def test_findings_go_to_stderr_and_name_the_rule_and_the_path(self, tmp_path):
        tier1_maf(tmp_path)
        result = run_cli(str(tmp_path), cwd=str(tmp_path))
        assert "table_one.maf" in result.stderr
        assert "[pipeline-output-columns]" in result.stderr
        assert "git restore --staged" in result.stderr, "it must say what to do"

    def test_a_directory_argument_is_walked(self, tmp_path):
        tier1_maf(tmp_path / "deep" / "deeper")
        assert run_cli(str(tmp_path), cwd=str(tmp_path)).returncode == 1

    def test_it_runs_on_the_standard_library_alone(self):
        """A git hook runs with whatever `python3` is on PATH and no environment
        activated, so the script may not import pandas, yaml or cyvcf2."""
        with open(SCRIPT, encoding="utf-8") as handle:
            source = handle.read()
        for forbidden in ("import pandas", "import yaml", "import cyvcf2", "import numpy",
                          "from pandas", "from yaml"):
            assert forbidden not in source, f"{forbidden} would break the hook"

    def test_staged_mode_reads_the_index_rather_than_the_working_tree(self, tmp_path):
        """`git add` then edit must not hide what is about to be committed. This is the
        case the hook has to get right, so it is asserted rather than assumed."""
        repo = tmp_path / "repo"
        repo.mkdir()
        for args in (["init", "-q"], ["config", "user.email", "t@example.invalid"],
                     ["config", "user.name", "t"]):
            subprocess.run(["git", *args], cwd=str(repo), check=True, capture_output=True)
        tier1_maf(repo)
        subprocess.run(["git", "add", "-A"], cwd=str(repo), check=True, capture_output=True)
        staged = subprocess.run([sys.executable, SCRIPT, "--staged"], cwd=str(repo),
                                capture_output=True, text=True)
        assert staged.returncode == 1
        (repo / "table_one.maf").write_text("")      # emptied on disk, still staged
        after = subprocess.run([sys.executable, SCRIPT, "--staged"], cwd=str(repo),
                               capture_output=True, text=True)
        assert after.returncode == 1, "the check read the working tree, not the index"
        assert "table_one.maf" in after.stderr
