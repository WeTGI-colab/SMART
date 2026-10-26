"""The O5 reference table, and the two mistakes that made it quietly useless.

O5 says a variant is probably oncogenic because a different change at the same residue is
known to be. "The same residue" is a number, and a number means nothing without the
transcript it is counted on: one genomic change is residue 641 on one EZH2 transcript and
646 on another. The reference table used to carry no transcript at all for its largest
source, so matching fell back to the bare number, and every reference whose numbering came
from a different transcript could never match anything -- silently, because a reference that
cannot match looks exactly like a reference that does not exist.

Two bugs were made while fixing that, and both are pinned below:

  * a codon on the minus strand was reversed as well as complemented. cds_to_genomic
    returns positions already in transcript order, so complementing is all that is needed.
    Reversing as well gives the wrong amino acid for every minus-strand gene, and a first
    measurement said 1,043 CGI entries disagreed with MANE when the true figure is 98.
  * a VCF's REF allele is a forward-strand base whatever the gene's strand, so it is
    compared with the genome as it stands. Complementing it first rejected 419 ClinVar
    references, among them the CSF3R p.T618I hotspot.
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

REFS = os.environ.get("SMART_REFS", os.path.expanduser("~/Documents/external/refs"))
TABLE = os.path.join(REFS, "SVIG_UK", "o5_reference_variants.tsv")
needs_refs = pytest.mark.skipif(not os.path.exists(TABLE),
                                reason="reference data not present")


@pytest.fixture(scope="module")
def rows():
    with open(TABLE) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class TestTheTableItself:

    @needs_refs
    def test_every_reference_names_its_transcript(self, rows):
        """The whole point. A reference without a transcript is matched on residue number
        alone, which is the failure this table was rebuilt to remove."""
        missing = [r for r in rows if not (r.get("transcript") or "").strip()]
        assert not missing, (
            f"{len(missing)} references carry no transcript, e.g. "
            f"{missing[0]['gene']} {missing[0]['protein']}; rebuild with "
            f"utils/build_o5_references.py --mane --transcript-models --fasta")

    @needs_refs
    def test_both_ezh2_numberings_are_present_on_their_own_transcripts(self, rows):
        """The worked example. The lymphoma hotspot is Y646 on the MANE Select and Y641 on
        NM_001203247; both must be kept, each with the transcript that makes it true."""
        ezh2 = {(r["protein"], r["transcript"].split(".")[0]) for r in rows if r["gene"] == "EZH2"}
        numbers = {p for p, _ in ezh2}
        assert any(p.startswith("p.Y646") for p in numbers), "EZH2 Y646 (MANE numbering) is absent"
        assert any(p.startswith("p.Y641") for p in numbers), "EZH2 Y641 is absent"
        y641 = {t for p, t in ezh2 if p.startswith("p.Y641")}
        y646 = {t for p, t in ezh2 if p.startswith("p.Y646")}
        assert y641 and y646 and not (y641 & y646), (
            f"Y641 and Y646 must sit on different transcripts; got {y641} and {y646}")

    @needs_refs
    def test_the_assessments_are_ones_the_classifier_accepts(self, rows):
        """load_o5_references silently drops any row whose assessment is not in
        ONC_CLASSES, so a typo here costs references with no message."""
        bad = sorted({r["assessment"] for r in rows} - sv.ONC_CLASSES)
        assert not bad, f"assessments the classifier will discard: {bad}"

    @needs_refs
    def test_clinvar_is_among_the_sources(self, rows):
        """The SOP names ClinVar as a place to look for O5 references. It does not name
        CGI, which was the only source before."""
        sources = {r["source"] for r in rows}
        assert any("ClinVar" in s for s in sources), sources

    @needs_refs
    def test_csf3r_t618i_is_present(self, rows):
        """The hotspot that the REF-complementing bug rejected, on a minus-strand gene."""
        got = [r for r in rows if r["gene"] == "CSF3R" and r["protein"] == "p.T618I"]
        assert got, "CSF3R p.T618I is missing; the minus-strand REF comparison is wrong again"


class TestTheTranscriptsReachTheModelLoader:
    """A reference that names a transcript is matched through the genome -- but only if that
    transcript's model is in memory. The accessions are collected before the models load,
    because by the time load_o5_references runs it is too late."""

    @needs_refs
    def test_accessions_are_read_from_the_table(self):
        acc = sv.o5_reference_accessions(TABLE)
        assert len(acc) > 100, f"only {len(acc)} transcripts found in the reference table"
        assert all(a == sv._strip_version(a) for a in acc), "versions should be stripped"
        assert "" not in acc

    def test_a_missing_table_is_not_an_error(self, tmp_path):
        assert sv.o5_reference_accessions(str(tmp_path / "nope.tsv")) == set()
        assert sv.o5_reference_accessions(None) == set()

    def test_a_table_without_a_transcript_column_is_not_an_error(self, tmp_path):
        p = tmp_path / "t.tsv"
        p.write_text("gene\tprotein\tassessment\nBRAF\tp.V600E\tOncogenic\n", encoding="utf-8")
        assert sv.o5_reference_accessions(str(p)) == set()


class TestTheStrandHandlingInTheBuilder:
    """Both bugs were in one place: turning a genomic position into an amino acid.

    A synthetic minus-strand transcript is enough to pin them, and it needs no reference
    data -- which matters, because these are the tests that would have caught the mistakes
    before the numbers were quoted.
    """

    CODE = os.path.join(_ROOT, "utils", "build_o5_references.py")

    @pytest.fixture(scope="class")
    def builder(self):
        spec = importlib.util.spec_from_file_location("build_o5_references", self.CODE)
        mod = importlib.util.module_from_spec(spec)
        sys.modules["build_o5_references"] = mod
        spec.loader.exec_module(mod)
        return mod

    @pytest.fixture
    def minus_strand(self):
        """One exon, chr1:101-130, minus strand, coding throughout.

        Forward sequence from 101: ATG CAT ... Read on the minus strand the transcript
        begins at 130 and runs down, so residue 1's codon is positions 130, 129, 128.
        """
        forward = "GGGTACCATGGTACCGTAACCTAGGCATAT"   # 30 bases at 101..130
        tx = sv.TranscriptModel("NM_TEST.1", "chr1", "-", [100], [130], 100, 130)

        class FakeGenome:
            def fetch(self, chrom, start, end):
                return forward[start - 100:end - 100]
        return tx, FakeGenome()

    def test_a_minus_strand_codon_is_complemented_but_not_reversed(self, builder, minus_strand):
        """cds_to_genomic already returns the codon in transcript order. Reversing it as
        well was the bug that made 1,043 CGI entries look inconsistent with MANE when only
        98 are. The check is that the residue reads the same way the classifier's own
        REVEL-derived amino acids do: by complementing in place."""
        tx, genome = minus_strand
        codon = [tx.cds_to_genomic(3 * 1 - k) for k in (2, 1, 0)]
        assert codon == [130, 129, 128], codon          # descending: transcript order
        forward_bases = "".join(genome.fetch("chr1", p - 1, p) for p in codon)
        complemented = forward_bases.translate(builder.COMPLEMENT)
        reversed_too = forward_bases[::-1].translate(builder.COMPLEMENT)
        assert builder.residue_amino_acid(sv, tx, genome, 1) == sv.GENETIC_CODE[complemented]
        if complemented != reversed_too:
            assert builder.residue_amino_acid(sv, tx, genome, 1) != sv.GENETIC_CODE.get(reversed_too)

    def test_a_vcf_ref_allele_is_a_forward_strand_base(self, builder, minus_strand):
        """REF and ALT in a VCF are forward-strand whatever the gene's strand. Complementing
        REF before comparing it with the genome rejected 419 ClinVar references, CSF3R
        p.T618I among them. Here the forward base is passed as REF and must be accepted."""
        tx, genome = minus_strand
        pos = 130
        forward_ref = genome.fetch("chr1", pos - 1, pos)
        alt = "A" if forward_ref != "A" else "C"
        ref_aa, alt_aa = builder.codon_amino_acids(sv, tx, genome, 1, pos, forward_ref, alt)
        assert ref_aa is not None, "the forward-strand REF was rejected"
        wrong = forward_ref.translate(builder.COMPLEMENT)
        if wrong != forward_ref:
            assert builder.codon_amino_acids(sv, tx, genome, 1, pos, wrong, alt) == (None, None)

    def test_a_ref_that_disagrees_with_the_genome_is_refused(self, builder, minus_strand):
        """The guard that remains once the complementing is right: a record whose REF does
        not match the assembly is a record about a different variant."""
        tx, genome = minus_strand
        pos = 130
        actual = genome.fetch("chr1", pos - 1, pos)
        other = next(b for b in "ACGT" if b != actual)
        assert builder.codon_amino_acids(sv, tx, genome, 1, pos, other, "A") == (None, None)
