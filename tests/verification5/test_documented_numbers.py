"""The numbers in the READMEs must match what the repository actually contains.

Every headline figure in the test documentation had drifted, some by a factor of two:
"632 tests" against 1,033; "722 tests" in a second README for the same suite; the
cohort as "22 records" against 45; the classifier's "146 unit tests" against 211.

The worst was not a count but a claim: **"219 columns against the sources' own APIs"**.
219 is a count of source attributions in Config.yaml, not of anything verified. The API
verifier compares **47** distinct columns. It overstated API-verified coverage by 4.7x,
in the README section a reader consults to decide how much to trust the output.

Counts are compared with a tolerance, because a suite that grows by three tests should
not fail its own documentation; staleness of the kind above is far outside it. The
cohort and column figures are exact, because they come from committed files.
"""

import csv
import os
import re
import subprocess
import sys

import pytest

ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), "..", ".."))
TOLERANCE = 0.10          # a tenth: catches 632-vs-1033, forgives adding a few tests
csv.field_size_limit(10 ** 7)


def documented_numbers(path, pattern):
    """Every integer the docs state for `pattern`, commas stripped."""
    text = open(os.path.join(ROOT, path), encoding="utf-8").read()
    return [int(m.replace(",", "")) for m in re.findall(pattern, text)]


def collected_tests(target):
    out = subprocess.run([sys.executable, "-m", "pytest", target, "--collect-only", "-q"],
                         cwd=ROOT, capture_output=True, text=True).stdout
    m = re.search(r"(\d+) tests? collected", out)
    return int(m.group(1)) if m else None


def close(documented, actual):
    return abs(documented - actual) <= max(1, actual * TOLERANCE)


class TestTheSuiteSizeIsStatedHonestly:
    @pytest.mark.parametrize("path,pattern", [
        ("README.md", r"\*\*([\d,]+) tests\*\*"),
        ("tests/README.md", r"the logic, ([\d,]+) tests"),
        ("tests/verification5/README.md", r"\*\*([\d,]+) tests[:,]"),
    ])
    def test_the_documented_count_is_current(self, path, pattern):
        claimed = documented_numbers(path, pattern)
        assert claimed, f"{path} no longer states a test count in the expected form"
        actual = collected_tests("tests/verification5")
        assert actual, "could not collect the suite"
        for n in claimed:
            assert close(n, actual), (
                f"{path} says {n:,} tests; the suite collects {actual:,}. "
                f"Update the doc -- a reader uses this to judge coverage.")

    def test_the_two_readmes_do_not_disagree_with_each_other(self):
        """`tests/README.md` said 722 while `tests/verification5/README.md` said 632,
        for the same suite. Two wrong numbers are worse than one, because neither can
        be trusted even as an order of magnitude."""
        a = documented_numbers("tests/README.md", r"the logic, ([\d,]+) tests")
        b = documented_numbers("tests/verification5/README.md",
                               r"\*\*([\d,]+) tests[:,]")
        if a and b:
            assert close(a[0], b[0]), f"{a[0]:,} vs {b[0]:,} for the same suite"


class TestTheVerifiedColumnCountsAreNotInflated:
    """These come from the committed results files, so they are exact."""

    def distinct_columns(self, results):
        path = os.path.join(ROOT, "tests", "verification1", results)
        if not os.path.exists(path):
            pytest.skip(f"{results} has not been generated")
        with open(path, encoding="utf-8") as fh:
            return {r["MAF_Field"] for r in csv.DictReader(fh, delimiter="\t")}

    @pytest.mark.parametrize("path", ["README.md", "tests/README.md"])
    def test_the_api_column_count_matches_the_results_file(self, path):
        claimed = documented_numbers(path, r"\*\*(\d+) columns\*\* against the sources")
        actual = len(self.distinct_columns("results.tsv"))
        assert claimed, (
            f"{path} no longer states the API column count. It previously said 219, "
            f"which was a Config.yaml attribution count, not a verified-column count.")
        for n in claimed:
            assert n == actual, f"{path} says {n}, the results file holds {actual}"

    @pytest.mark.parametrize("path", ["README.md", "tests/README.md"])
    def test_the_file_verified_count_matches(self, path):
        claimed = documented_numbers(path, r"a further \*\*(\d+) columns\*\*")
        actual = len(self.distinct_columns("local_source_results.tsv"))
        assert claimed, f"{path} no longer states the file-verified column count"
        for n in claimed:
            assert n == actual, f"{path} says {n}, the results file holds {actual}"

    def test_219_appears_nowhere_as_a_verified_count(self):
        """The specific inflated figure, named so it cannot creep back.

        This used to scan three named files, and the figure survived for months in a
        fourth -- tests/verification1/README.md, the suite's own README, which is where
        a reader of that suite looks. Scan everything tracked instead.
        """
        tracked = subprocess.run(
            ["git", "ls-files", "*.md", "*.py", "*.sh", "*.yaml"],
            cwd=ROOT, capture_output=True, text=True, check=True).stdout.split()
        # Prose that owns up to the error is allowed to name it; a live claim is not.
        retraction = ("was wrong", "earlier version", "overstated", "not of anything verified",
                      "cannot creep back", "attribution")
        offenders = []
        for path in tracked:
            full = os.path.join(ROOT, path)
            try:
                text = open(full, encoding="utf-8").read()
            except (OSError, UnicodeDecodeError):
                continue
            for m in re.finditer(r"\b219\b", text):
                window = text[max(0, m.start() - 200):m.start() + 200]
                claims = "against the sources" in window or "verified here" in window
                if claims and not any(r in window for r in retraction):
                    offenders.append(f"{path}:{text.count(chr(10), 0, m.start()) + 1}")
        assert not offenders, (
            "219 is presented as a verified-column count in: " + ", ".join(offenders))


class TestTheCohortSizeIsStatedExactly:
    def actual_records(self):
        path = os.path.join(ROOT, "tests", "verification1", "verification1.vcf")
        return sum(1 for l in open(path, encoding="utf-8")
                   if l.strip() and not l.startswith("#"))

    @pytest.mark.parametrize("path", ["tests/verification1/README.md"])
    def test_the_record_count_is_right(self, path):
        actual = self.actual_records()
        claimed = documented_numbers(path, r"\| (\d+) variants \(")
        claimed += documented_numbers(path, r"the same (\d+) records")
        assert claimed, f"{path} no longer states the cohort size"
        for n in claimed:
            assert n == actual, f"{path} says {n} records; the fixture holds {actual}"

    def test_no_readme_still_says_twenty_two_records(self):
        """The cohort grew from 22 to 45 in stages, and each stage left the figure
        behind in a different file."""
        for path in ("README.md", "tests/README.md", "tests/verification1/README.md"):
            text = open(os.path.join(ROOT, path), encoding="utf-8").read()
            for line in text.split("\n"):
                if not re.search(r"\b22(?:(?:\s|&nbsp;|&middot;)+\w+){0,2}(?:\s|&nbsp;)+(?:records|variants|synthetic|output rows|rows)\b", line):
                    continue
                # A dated note about what the fixture *had* is history, not staleness --
                # the #19 write-up needs to say 22 to explain what changed.
                if line.lstrip().startswith(">") or re.search(r"\bhad\b", line):
                    continue
                pytest.fail(f"{path} still says 22 in the present tense: {line.strip()[:90]!r}; "
                            f"the fixture holds {self.actual_records()}")


class TestTheVariantsTableListsEveryRecord:
    """`tests/verification1/README.md` has a table that says it lists the cohort.

    It listed 29 rows while the fixture held 45, and the prose above it said "29 records"
    while line 16 of the same file said 45. Sixteen variants -- the TERT promoter trio, the
    splice records, the MNV, four indels, both `Resistance` calls -- were in the VCF, were
    annotated on every run, and appeared nowhere a reader would look for them. A count is
    easy to update and easy to forget; comparing the table against the VCF is neither.
    """

    def table_ids(self):
        path = os.path.join(ROOT, "tests", "verification1", "README.md")
        lines = open(path, encoding="utf-8").read().split("\n")
        start = next(i for i, l in enumerate(lines) if l.strip() == "## Variants")
        end = next(i for i in range(start + 1, len(lines)) if lines[i].startswith("## "))
        out = set()
        for l in lines[start:end]:
            if not l.startswith("| ") or l.startswith("| Gene |"):
                continue
            if re.match(r"^\|[\s\-:|]+\|$", l):
                continue
            cells = [c.strip() for c in l.strip("|").split("|")]
            if len(cells) >= 2:
                out.add(cells[1].strip("`"))
        return out

    def vcf_ids(self):
        path = os.path.join(ROOT, "tests", "verification1", "verification1.vcf")
        return {l.split("\t")[2] for l in open(path, encoding="utf-8")
                if l.strip() and not l.startswith("#")}

    def test_every_variant_in_the_fixture_has_a_row(self):
        missing = self.vcf_ids() - self.table_ids()
        assert not missing, (
            f"{len(missing)} variant(s) are in verification1.vcf and not in the Variants "
            f"table: {sorted(missing)}. A reader uses that table to find out what the "
            f"cohort covers.")

    def test_no_row_describes_a_variant_that_was_removed(self):
        ghosts = self.table_ids() - self.vcf_ids()
        assert not ghosts, (
            f"the Variants table has {len(ghosts)} row(s) for records the fixture no longer "
            f"holds: {sorted(ghosts)}")

    def test_no_row_is_still_waiting_to_be_annotated(self):
        """Seven rows read "*not yet annotated*" long after the run that annotated them."""
        path = os.path.join(ROOT, "tests", "verification1", "README.md")
        text = open(path, encoding="utf-8").read()
        assert "not yet annotated" not in text, (
            "a row still says 'not yet annotated'; read the value back from "
            "output/FINAL_Table/verification1.oncoKB.maf and put it in")


class TestTheEmptyColumnFiguresAreCurrent:
    """`tests/README.md` quoted 1,148 columns and 106 empties against 1,153 and 101.

    The figure is how a reader judges whether the audit is still watching anything, so a
    stale one reads as a claim about today's output.
    """

    MAF = os.path.join(ROOT, "tests", "verification1", "output", "FINAL_Table",
                       "verification1.oncoKB.maf")
    ALLOW = os.path.join(ROOT, "tests", "verification1", "empty_columns_allowed.tsv")

    def measured(self):
        if not os.path.exists(self.MAF):
            pytest.skip("verification1 has not been run (needs Docker, refs, token)")
        import fnmatch
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "aec_doc", os.path.join(ROOT, "scripts", "audit_empty_columns.py"))
        aec = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(aec)
        header, rows = aec.read_table(self.MAF)
        empty = aec.always_empty(header, rows)
        allow = aec.load_allowlist(self.ALLOW)
        kinds = {"structural": 0, "cohort": 0}
        for col in empty:
            for pattern, kind, _ in allow:
                if fnmatch.fnmatchcase(col, pattern):
                    if kind in kinds:
                        kinds[kind] += 1
                    break
        return len(header), len(empty), kinds["structural"], kinds["cohort"]

    def test_the_sentence_matches_the_audit(self):
        cols, empty, structural, cohort = self.measured()
        text = open(os.path.join(ROOT, "tests", "README.md"), encoding="utf-8").read()
        m = re.search(r"On the current output: ([\d,]+) columns, ([\d,]+) never carry a "
                      r"value — (\d+) structural, (\d+) `cohort`", text)
        assert m, "tests/README.md no longer states the audit figures in the expected form"
        claimed = tuple(int(g.replace(",", "")) for g in m.groups())
        assert claimed == (cols, empty, structural, cohort), (
            f"tests/README.md says {claimed}; the audit measures "
            f"{(cols, empty, structural, cohort)}")


class TestTheDescribedColumnCountMatchesConfig:
    """"Of the 427 described columns" against Config.yaml's 433."""

    def test_the_count_is_current(self):
        import yaml
        cfg = yaml.safe_load(open(os.path.join(ROOT, "Config.yaml"), encoding="utf-8"))
        actual = len(cfg["fields"])
        text = open(os.path.join(ROOT, "tests", "README.md"), encoding="utf-8").read()
        claimed = [int(n.replace(",", ""))
                   for n in re.findall(r"Of the ([\d,]+) described columns", text)]
        assert claimed, "tests/README.md no longer states how many columns are described"
        for n in claimed:
            assert n == actual, (
                f"tests/README.md says {n} described columns; Config.yaml describes {actual}")


class TestTheOncoKBShareOfChecksIsRight:
    """"506 of the 813 committed checks" against 897 of 1,535."""

    def test_both_halves_match_the_results_file(self):
        path = os.path.join(ROOT, "tests", "verification1", "results.tsv")
        if not os.path.exists(path):
            pytest.skip("results.tsv has not been generated")
        with open(path, encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        total = len(rows)
        oncokb = sum(1 for r in rows if r["Module"] == "OncoKB")
        text = open(os.path.join(ROOT, "tests", "README.md"), encoding="utf-8").read()
        m = re.search(r"([\d,]+) of the ([\d,]+) committed\s+checks are OncoKB fields", text)
        assert m, "tests/README.md no longer states the OncoKB share of the checks"
        got = (int(m.group(1).replace(",", "")), int(m.group(2).replace(",", "")))
        assert got == (oncokb, total), (
            f"tests/README.md says {got[0]} of {got[1]}; results.tsv holds "
            f"{oncokb} of {total}")


class TestThePublishedExamplePageMatchesTheCurrentOutput:
    """The one stale document a reader reaches from outside the repository.

    This page is linked from the README as the thing to click to see what SMART
    produces. It sat at v0.2.0 for the whole of 1.x and 2.x, built from the 22-record
    fixture from before the REF-allele corrections -- so it showed the GNAQ Q209L
    hotspot with its alleles the wrong way round and the consequence as synonymous,
    which is the exact defect legacy issue 19 records as fixed. A reader following
    the README's own link saw SMART getting a hotspot wrong.

    Regenerate with: python3 docs/gen_example_output.py
    """

    PAGE = os.path.join(ROOT, "docs", "example-output.html")

    def page(self):
        if not os.path.exists(self.PAGE):
            pytest.skip("docs/example-output.html is not in this tree")
        return open(self.PAGE, encoding="utf-8").read()

    def test_the_page_does_not_still_describe_the_old_cohort(self):
        stale = re.findall(r"\b22(?:&nbsp;|\s)+output rows", self.page())
        assert not stale, (
            f"the published example page still reports {len(stale)} badge(s) over 22 rows; "
            f"the fixture holds 45")

    def test_the_page_states_the_released_version(self):
        version = open(os.path.join(ROOT, "VERSION"), encoding="utf-8").read().strip()
        text = self.page()
        stamped = set(re.findall(r"#SMART_VERSION ([\d.]+)", text))
        assert stamped, "the page no longer shows a #SMART_VERSION line"
        assert stamped == {version}, (
            f"the page was generated by SMART {sorted(stamped)}, but this tree is {version}. "
            f"Run: python3 docs/gen_example_output.py")

    def test_the_page_shows_the_cohort_it_claims_to(self):
        vcf = os.path.join(ROOT, "tests", "verification1", "verification1.vcf")
        records = sum(1 for l in open(vcf, encoding="utf-8")
                      if l.strip() and not l.startswith("#"))
        claimed = documented_numbers("docs/example-output.html",
                                     r"(\d+)(?:&nbsp;|\s)+annotated variants")
        assert claimed, "the page no longer states how many variants it shows"
        for n in claimed:
            assert n == records, f"the page says {n} variants; the fixture holds {records}"

    def test_the_page_does_not_show_the_corrected_alleles_the_old_way_round(self):
        """Legacy issue 19, checked on the page itself rather than on the fixture.

        The three fixture alleles that were corrected are the ones a stale page gets
        wrong, and GNAQ Q209L is the one where wrong alleles turn a missense hotspot
        into a silent variant -- visibly, in a column a reader is looking at.
        """
        text = self.page()
        assert "GNAQ" in text, "the page no longer shows the GNAQ row"
        assert "cAa/cTa" in text, (
            "the page does not show GNAQ Q209L's corrected codon change (cAa/cTa). "
            "A page built before the REF-allele fix shows cAa/cAa -- no change at all -- "
            "and calls the row Silent. Regenerate it.")
        assert "cAa/cAa" not in text, (
            "the page still contains the pre-correction GNAQ codons (cAa/cAa), which "
            "present a missense hotspot as synonymous")
