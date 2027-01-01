"""One genomic change keeps one verdict, however many transcripts you ask for.

This is the claim the 2.1.1 CHANGELOG makes about `tests/verification3/transcripts_AB.txt`:
put two preferred accessions per gene in a single run and each variant comes back once per
transcript, with a different protein change on each row and the same OncoKB answer on all of
them. A scientist reading two rows that disagree about the residue has to be able to trust
that they do not disagree about whether the variant is oncogenic.

Until this test existed the claim rested on `output_AB/`, a directory produced by hand on
13 December against v2.1.0 while every other output in the tree had moved to v2.1.1. Nothing
regenerated it and nothing checked it, so the behaviour the CHANGELOG described, the slide
deck illustrated and the manuscript cited was evidenced by a stale artefact. The run is now
part of `run_verification3.sh`; this is what reads it.

FGFR1 is the case worth keeping an eye on. OncoKB curates it on NM_001174067, which is not
the MANE transcript, so there it is MANE that needs the genomic fallback -- the reverse of
EGFR. Preferring MANE is not what makes the knowledgebases agree with you.
"""

import collections
import os

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MAF = os.path.join(ROOT, "tests", "verification3", "output_AB", "output",
                   "Final_result_tier1.maf")


def rows():
    if not os.path.exists(MAF):
        pytest.skip("verification3 has not been run (needs Docker, refs and a token)")
    parsed = [l.rstrip("\n").split("\t") for l in open(MAF, encoding="utf-8")
              if not l.startswith("#")]
    header, data = parsed[0], parsed[1:]
    return header, [dict(zip(header, r)) for r in data]


def by_position():
    _, data = rows()
    groups = collections.defaultdict(list)
    for r in data:
        groups[(r.get("Chromosome"), r.get("Start_Position"))].append(r)
    return groups


class TestOneChangePerTranscript:

    def test_every_variant_came_back_once_per_preferred_transcript(self):
        """Two accessions per gene in the whitelist, so two rows per change."""
        groups = by_position()
        assert groups, "the AB run produced no rows"
        singles = {k: v for k, v in groups.items() if len(v) != 2}
        assert not singles, (
            "every gene in transcripts_AB.txt has two preferred accessions, so every "
            f"genomic change should produce two rows; these did not: "
            f"{ {k: len(v) for k, v in singles.items()} }")

    def test_the_rows_disagree_about_the_protein_change(self):
        """If both transcripts gave the same residue the fixture would prove nothing."""
        groups = by_position()
        differing = 0
        for rs in groups.values():
            prots = {r.get("HGVSp_Short", "") for r in rs}
            if len([p for p in prots if p.strip()]) > 1:
                differing += 1
        assert differing >= 3, (
            f"only {differing} of {len(groups)} changes report a different protein change "
            f"between transcripts; the point of this fixture is that the coordinates move")


class TestTheVerdictDoesNotMoveWithTheTranscript:

    def test_oncogenicity_is_identical_across_transcripts(self):
        for (chrom, pos), rs in by_position().items():
            verdicts = {r.get("ONCOGENIC", "") for r in rs}
            assert len(verdicts) == 1, (
                f"{chrom}:{pos} returns {verdicts} depending on which transcript was "
                f"preferred. One genomic change, one answer.")

    def test_the_therapy_level_is_identical_across_transcripts(self):
        for (chrom, pos), rs in by_position().items():
            levels = {r.get("HIGHEST_LEVEL", "") for r in rs}
            assert len(levels) == 1, (
                f"{chrom}:{pos} returns therapy levels {levels} depending on the preferred "
                f"transcript")

    # Heads up when output_AB/ is regenerated: this test and
    # test_oncogenicity_is_identical_across_transcripts read a MAF captured on 19 December
    # 2026, and they pass because that file is fixed. Against OncoKB as it stands they would
    # not. The genomic-change fallback the MANE row depends on now returns Unknown for FGFR1
    # -- https://github.com/WeTGI-colab/SMART/issues/8 -- so regenerating the artefact will
    # trip both. That is the external problem surfacing, not a regression in SMART; mark them
    # the way verification3 marks the same failure rather than relaxing the assertion.
    def test_fgfr1_is_annotated_on_both_accessions_and_agrees(self):
        """The mirror case: OncoKB curates FGFR1 on the non-MANE accession."""
        _, data = rows()
        fgfr1 = [r for r in data
                 if (r.get("Hugo_Symbol") or r.get("SYMBOL")) == "FGFR1"]
        assert len(fgfr1) == 2, f"expected FGFR1 on two transcripts, got {len(fgfr1)}"
        accessions = {r.get("NM_Transcript", "").split(".")[0] for r in fgfr1}
        assert accessions == {"NM_023110", "NM_001174067"}, (
            f"FGFR1 came back on {accessions}; the fixture asks for the MANE accession "
            f"NM_023110 and OncoKB's curated NM_001174067")
        assert len({r.get("ONCOGENIC") for r in fgfr1}) == 1, (
            "FGFR1's verdict depends on which accession was preferred, which is the failure "
            "this whole fixture exists to catch")
