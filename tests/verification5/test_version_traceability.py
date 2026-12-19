"""What a laboratory needs to prove about a run, checked mechanically.

SMART cannot "pass ISO 15189". Accreditation is granted to a laboratory, against its own
quality management system, for a defined scope of testing -- not to a piece of software.
What a laboratory *can* be asked for, at its annual assessment, is evidence about the
software it used, and some of that evidence SMART either emits or does not.

UKAS LAB 60 Edition 1 (October 2025), the policy for laboratories performing genomic tests,
puts it directly at section 3.3.9:

    "medical laboratory services shall validate/verify any changes between each version.
     These records will be assessed by UKAS during the annual assessments."

and, for software the laboratory does not control:

    "the accredited medical laboratory service shall validate and/or verify the functioning
     of the software and be able to demonstrate to UKAS that they have control over /
     awareness of changes made to the externally managed software."

Every annotation source SMART reads is externally managed software in that sense. OncoKB,
ClinVar, CIViC and COSMIC are all curated elsewhere and all change without asking.

These tests check the part of that a machine can check: that a run says which versions
produced it, that the version is stated in one place rather than several, and that the way
out of the reference check cannot be taken quietly. They do not check -- and no test can --
clinical validation against a truth set, acceptance criteria agreed before the fact,
authorised sign-off, document control, training records or EQA. Those are laboratory
activities with human signatures on them.
"""

import os
import re
import subprocess

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def entrypoint():
    return open(os.path.join(ROOT, "entrypoint.sh"), encoding="utf-8").read()


def provenance_files():
    """Every run_provenance.txt any verification run has left behind."""
    found = []
    for dirpath, _, filenames in os.walk(os.path.join(ROOT, "tests")):
        if "run_provenance.txt" in filenames:
            found.append(os.path.join(dirpath, "run_provenance.txt"))
    return found


class TestTheVersionIsStatedInOnePlace:
    """A version repeated in five files is a version that will disagree with itself.

    `VERSION` is the single source: the entrypoint reads it at runtime and stamps it into
    the provenance header, so an image cannot report a version its own tree does not hold.
    """

    def test_the_entrypoint_reads_the_version_file(self):
        assert re.search(r'SMART_VERSION="\$\(cat "\$\(dirname', entrypoint()), (
            "entrypoint.sh no longer reads VERSION at runtime; if the version is hardcoded "
            "anywhere, an image can report a version that is not the one it was built from")

    def test_no_script_hardcodes_a_release_version(self):
        version = open(os.path.join(ROOT, "VERSION"), encoding="utf-8").read().strip()
        offenders = []
        for sub in ("scripts", "utils"):
            d = os.path.join(ROOT, sub)
            for name in sorted(os.listdir(d)) if os.path.isdir(d) else []:
                if not name.endswith((".py", ".sh")):
                    continue
                path = os.path.join(d, name)
                for i, line in enumerate(open(path, encoding="utf-8"), 1):
                    if version in line and not line.lstrip().startswith("#"):
                        offenders.append(f"{sub}/{name}:{i}: {line.strip()[:70]}")
        assert not offenders, (
            "the release version is written into code rather than read from VERSION:\n  "
            + "\n  ".join(offenders))

    def test_the_changelog_has_an_entry_for_the_released_version(self):
        version = open(os.path.join(ROOT, "VERSION"), encoding="utf-8").read().strip()
        changelog = open(os.path.join(ROOT, "CHANGELOG.md"), encoding="utf-8").read()
        assert f"[{version}]" in changelog, (
            f"VERSION says {version} and CHANGELOG.md has no [{version}] section. A "
            f"laboratory asked what changed between versions has nothing to show.")


class TestARunSaysWhatProducedIt:
    """The provenance record is the artefact a laboratory hands over at assessment."""

    EXPECTED_TOOLS = ["VEP:", "GATK:", "bcftools:", "Python:", "OncoKB API:"]
    EXPECTED_SOURCES = ["ClinVar:", "CIViC:", "CancerHotSpots:", "SpliceAI SNV:",
                        "SpliceAI INDEL:", "REVEL:", "LOEUF:", "OncoKB data:"]

    def test_the_runs_in_this_tree_left_a_provenance_record(self):
        found = provenance_files()
        if not found:
            pytest.skip("no verification run has been executed in this tree")
        assert found

    def test_every_provenance_record_names_the_smart_version(self):
        found = provenance_files()
        if not found:
            pytest.skip("no verification run has been executed in this tree")
        for path in found:
            text = open(path, encoding="utf-8").read()
            assert re.search(r"SMART .*v\d+\.\d+\.\d+", text), (
                f"{path} does not state which SMART version wrote it")

    def test_every_provenance_record_names_every_tool_and_source(self):
        found = provenance_files()
        if not found:
            pytest.skip("no verification run has been executed in this tree")
        for path in found:
            text = open(path, encoding="utf-8").read()
            missing = [k for k in self.EXPECTED_TOOLS + self.EXPECTED_SOURCES
                       if k not in text]
            assert not missing, f"{path} does not record: {missing}"

    def test_the_provenance_records_the_settings_that_steered_the_run(self):
        """Two runs of the same version over the same VCF differ if the flags differ."""
        found = provenance_files()
        if not found:
            pytest.skip("no verification run has been executed in this tree")
        for path in found:
            text = open(path, encoding="utf-8").read()
            for key in ("PASS filter:", "Transcript file:", "Config file:"):
                assert key in text, f"{path} does not record '{key}'"


class TestTheWayOutOfTheReferenceCheckIsLoud:
    """`SMART_SKIP_REF_VERIFY=1` disables the only check on the annotation sources.

    It has to stay possible -- a reference set mid-rebuild would otherwise block every run --
    but a run that used it must never be mistaken for a normal one.
    """

    def test_skipping_the_check_declares_the_results_unreportable(self):
        text = entrypoint()
        assert "SMART_SKIP_REF_VERIFY" in text, "the escape hatch has been renamed or removed"
        block = text[text.index("SMART_SKIP_REF_VERIFY"):][:1200]
        assert "not clinically reportable" in block, (
            "SMART_SKIP_REF_VERIFY no longer prints that the run's results are not "
            "clinically reportable. Without that line a run with no reference check looks "
            "exactly like a run that passed one.")

    def test_a_failed_reference_check_stops_the_run(self):
        text = entrypoint()
        assert re.search(r"reference verification failed", text), (
            "the entrypoint no longer refuses to annotate after a failed reference check")


@pytest.mark.xfail(
    strict=True,
    reason="Known gap, not a flake: run_provenance.txt records 10 of its 11 reference "
           "sources as a bare filename (entrypoint.sh:474-484 uses basename). A filename "
           "that stays 'clinvar.vcf.gz' across every weekly ClinVar release cannot show "
           "which data produced a result, which is what UKAS LAB 60 Sec 3.3.9 asks a "
           "laboratory to demonstrate. Fixing it means emitting a version or digest per "
           "source, which changes the pipeline and needs a re-run, so it is tracked here "
           "rather than silently.")
class TestEveryReferenceSourceIsIdentifiableByVersion:
    """A reference source must be identified by something that changes with the data."""

    def test_no_source_is_recorded_by_filename_alone(self):
        found = provenance_files()
        if not found:
            pytest.skip("no verification run has been executed in this tree")
        bare = []
        for path in found:
            for line in open(path, encoding="utf-8"):
                m = re.match(r"\s{2}([A-Za-z0-9 ]+):\s{2,}(\S.*)$", line)
                if not m:
                    continue
                key, value = m.group(1).strip(), m.group(2).strip()
                if key not in TestARunSaysWhatProducedIt.EXPECTED_SOURCES and \
                        f"{key}:" not in TestARunSaysWhatProducedIt.EXPECTED_SOURCES:
                    continue
                # A value carries identity if it has a version, a date or a digest.
                if re.search(r"v?\d+\.\d+|\d{4}|[0-9a-f]{8,}", value):
                    continue
                bare.append(f"{os.path.relpath(path, ROOT)}: {key} = {value}")
        assert not bare, (
            "reference sources recorded by filename only:\n  " + "\n  ".join(sorted(set(bare))))
