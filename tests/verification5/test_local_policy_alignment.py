"""Where SMART follows a local policy rather than the guideline alone.

The ACGS/SVIG-UK guideline is deliberately generic: it says in several places that a
decision is "at the discretion of individual laboratories". A deploying laboratory makes
those decisions, and some of them are narrower or wider than the guideline's default. These
tests pin the places where SMART follows such a decision, so that a later edit to the
guideline-derived code cannot silently undo one -- and so that every local decision is
listed somewhere a reviewer can find it.

The policy documents themselves are not in this repository. Each test states the operative
rule and nothing else.
"""

import csv
import importlib.util
import os
import sys

import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.normpath(os.path.join(_HERE, "..", ".."))
_SCRIPT = os.path.join(_ROOT, "scripts", "svig_uk_classifier.py")
_spec = importlib.util.spec_from_file_location("svig_uk_classifier", _SCRIPT)
sv = importlib.util.module_from_spec(_spec)
sys.modules["svig_uk_classifier"] = sv
_spec.loader.exec_module(sv)

CANONICAL = os.path.join(_ROOT, "reference_lists", "svig_uk_canonical_variants.tsv")
OVERRIDES = os.path.join(_ROOT, "reference_lists", "svig_uk_canonical_local_overrides.tsv")


def resources():
    for name in dir(sv):
        obj = getattr(sv, name)
        if isinstance(obj, type) and hasattr(obj, "load_canonical"):
            return obj()
    pytest.fail("no class with load_canonical in svig_uk_classifier")


class TestO3ChipGenes:
    """O3 is re-assessed after excluding likely CHIP alleles, because in these genes a
    gnomAD allele may be a clonal expansion in a healthy older donor rather than a germline
    polymorphism. Which genes get that treatment decides whether O3 applies at all.

    The rule: in a gene associated with CHIP, low-frequency alleles with VAF <0.3 or >0.65
    may be excluded from the count and the allele frequency recalculated. Which genes are
    in scope is the local decision, and the list is explicitly open-ended.

    SMART had four of them. The other eleven make O3 absent where it would otherwise be
    applied -- in the code that fires more often than any other (52% of the development
    cohort).
    """

    #: Exactly the genes the local policy lists. KMT2D and MLL2 are the same gene under two
    #: names and both are kept, because a MAF may carry either.
    SOP_CHIP_GENES = {
        "ASXL1", "ATM", "CBL", "CHEK2", "DNMT3A", "JAK2", "KMT2D", "MLL2",
        "MPL", "MYD88", "PPM1D", "SF3B1", "SRSF2", "TET2", "TP53", "U2AF1",
    }

    def test_every_gene_the_sop_names_is_present(self):
        missing = sorted(self.SOP_CHIP_GENES - set(sv.CHIP_GENES))
        assert not missing, (
            f"CHIP_GENES is missing {missing}, which the local policy names for O3. O3 will not be "
            f"recalculated for them, so a CHIP allele counts as a population allele and O3 is "
            f"withheld where the laboratory would apply it.")

    def test_nothing_was_added_without_a_source(self):
        """The rule is "including but not limited to", so the list may grow -- but every
        addition should be traceable to something. Growth is allowed; silent growth is not."""
        extra = sorted(set(sv.CHIP_GENES) - self.SOP_CHIP_GENES)
        assert not extra, (
            f"CHIP_GENES has {extra}, which the local policy does not name. That list is "
            f"'including but not limited to', so additions are legitimate -- but add the "
            f"source in the comment above CHIP_GENES and then add them here.")

    def test_kmt2d_and_its_alias_are_both_there(self):
        """The policy writes it "KMT2D/MLL2". A MAF carries whichever symbol its annotation
        used, so matching on only one of the two loses the gene for half the inputs."""
        assert {"KMT2D", "MLL2"} <= set(sv.CHIP_GENES)


class TestCanonicalListLocalOverrides:
    """O1 is stand-alone: a hit on the SVIG-UK canonical list sets the class directly, with
    no score. So the assessment recorded against each list entry *is* the answer, and a
    laboratory that disagrees with one needs somewhere to say so.

    Three entries are classified Oncogenic by local assessment of the same evidence, where
    SVIG-UK assigns Likely Oncogenic: CALR p.Leu367ThrfsTer46 (Type 1), CALR
    p.Lys385AsnfsTer47 (Type 2) and KIT p.Asn822Lys.
    """

    def test_the_published_list_is_not_edited(self):
        """The whole point of a separate override file. svig_uk_canonical_variants.tsv is a
        transcription of the published Supplementary Table 3; changing an assessment in it
        would misrepresent the guideline, and the next person to diff it against the PDF
        would find a discrepancy with no explanation."""
        with open(CANONICAL) as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        published = {(r["gene"], r["protein"]): r["assessment"] for r in rows}
        for gene, protein in (("CALR", "p.Leu367ThrfsTer46"),
                              ("CALR", "p.Lys385AsnfsTer47"),
                              ("KIT", "p.Asn822Lys")):
            assert published[(gene, protein)] == "Likely Oncogenic", (
                f"{gene} {protein} has been edited in the published list to "
                f"{published[(gene, protein)]!r}. Local disagreement belongs in "
                f"svig_uk_canonical_local_overrides.tsv, not here.")

    def test_the_three_overrides_are_applied(self):
        res = resources()
        res.load_canonical(CANONICAL, OVERRIDES)
        got = {(c["gene"], c["protein"]): c["assessment"] for c in res.canonical}
        for gene, protein in (("CALR", "p.Leu367ThrfsTer46"),
                              ("CALR", "p.Lys385AsnfsTer47"),
                              ("KIT", "p.Asn822Lys")):
            assert got[(gene, protein)] == "Oncogenic", (
                f"{gene} {protein} is {got[(gene, protein)]!r}; local assessment classifies it "
                f"Oncogenic by local assessment")

    def test_each_override_is_reported_with_its_reason(self):
        """An override that applies silently is indistinguishable from a transcription error
        in the published list. The run has to say which published assessments it departed
        from and why."""
        res = resources()
        res.load_canonical(CANONICAL, OVERRIDES)
        assert len(res.canonical_overrides) == 3, res.canonical_overrides
        joined = " ".join(res.canonical_overrides)
        assert "Likely Oncogenic -> Oncogenic" in joined
        assert "local assessment" in joined
        assert "WARNING" not in joined

    def test_every_override_carries_a_reason(self):
        with open(OVERRIDES) as handle:
            rows = list(csv.DictReader(
                (l for l in handle if not l.startswith("#")), delimiter="\t"))
        assert rows, "the override file has no rows"
        for row in rows:
            assert (row.get("reason") or "").strip(), (
                f"override for {row.get('gene')} {row.get('protein')} has no reason. An "
                f"override without a reason cannot be reviewed or reversed by anyone else.")

    def test_an_override_that_matches_nothing_is_reported_not_ignored(self, tmp_path):
        """Either the published list has moved on, or the override names the variant
        differently. Both are mistakes, and both are invisible if the loader shrugs."""
        bad = tmp_path / "overrides.tsv"
        bad.write_text(
            "gene\ttranscript\thgvsc\tprotein\tassessment\treason\n"
            "NOTAGENE\tNM_1.1\tc.1A>T\tp.Met1Leu\tOncogenic\ttest\n", encoding="utf-8")
        res = resources()
        res.load_canonical(CANONICAL, str(bad))
        assert any("WARNING" in line and "NOTAGENE" in line
                   for line in res.canonical_overrides), res.canonical_overrides

    def test_a_missing_override_file_is_not_an_error(self):
        """A deployment without local overrides must still run: the guideline's own
        assessments are a complete, valid answer."""
        res = resources()
        res.load_canonical(CANONICAL, os.path.join(str(_ROOT), "does_not_exist.tsv"))
        assert res.canonical
        assert res.canonical_overrides == []

    def test_an_override_agreeing_with_the_list_is_not_reported(self, tmp_path):
        """Only departures are interesting. An override that restates the published
        assessment is noise in the run log."""
        agree = tmp_path / "overrides.tsv"
        agree.write_text(
            "gene\ttranscript\thgvsc\tprotein\tassessment\treason\n"
            "CALR\tNM_004343.4\tc.1099_1150del\tp.Leu367ThrfsTer46\tLikely Oncogenic\tsame\n",
            encoding="utf-8")
        res = resources()
        res.load_canonical(CANONICAL, str(agree))
        assert res.canonical_overrides == []


class TestWhatLocalPolicyAgreesWithAndWeShouldNotBreak:
    """Not every comparison found a gap. These are places where SMART already matches local
    policy, pinned so that a future change does not drift away from it by accident.
    """

    def test_the_nmd_penultimate_exon_boundary_is_50bp(self):
        """The rule: if the resulting STOP codon is not in the last exon and not within the
        last 50 bp of the penultimate exon, NMD is predicted and O2 applies at full
        strength."""
        assert sv.NMD_PENULTIMATE_EXON_BP == 50

    def test_nmd_is_predicted_outside_the_last_50bp_of_the_penultimate_exon(self):
        """The rule has three branches and the middle one is the one with a number in it, so
        it is the one that can be got wrong. Exons of 100 bp each, five of them."""
        lengths = [100] * 5
        # final exon -> no NMD
        assert sv.nmd_predicted(lengths, 450)[0] is False
        # penultimate exon, 10 bp from its end -> inside the 50 bp window -> no NMD
        assert sv.nmd_predicted(lengths, 390)[0] is False
        # penultimate exon, 90 bp from its end -> outside the window -> NMD predicted
        assert sv.nmd_predicted(lengths, 310)[0] is True
        # well upstream -> NMD predicted
        assert sv.nmd_predicted(lengths, 150)[0] is True

    def test_o6_thresholds_are_the_ones_the_sop_states(self):
        """The rule: O6_supporting applies at REVEL >= 0.7, or when at least one SpliceAI
        score is >= 0.20."""
        source = open(_SCRIPT, encoding="utf-8").read()
        assert "REVEL >=0.7 or SpliceAI >=0.2" in source, (
            "the documented O6 thresholds have moved; local policy states REVEL >= 0.7 and "
            "SpliceAI >= 0.20")
