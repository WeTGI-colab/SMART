#!/usr/bin/env python3
"""Verification 7 — one variant, several preferred transcripts, one run.

What this closes
----------------
`verification3` runs the pipeline twice, once per transcript list, and shows that the
whitelist drives the annotation. That is two runs with one transcript each. The behaviour
the manuscript claims -- put two accessions for the same gene in one whitelist and SMART
annotates and reports both, each with its own knowledgebase query -- was covered only by
`tests/test_multi_transcript.py`, whose integration case starts from a VCF that *already*
holds two records. Nothing ran the whole chain (VEP -> oncokb2.0.py -> vcf2table) against a
whitelist with two accessions for one gene, which is exactly the claim a reader would want
to see demonstrated.

The fixture
-----------
One variant, `chr7:55191822 T>G`, and four RefSeq accessions for EGFR. The same DNA change
is named four different ways, because the four transcripts start at different places and so
number their residues differently:

    NM_005228.5      c.2573T>G   p.Leu858Arg    MANE Select, and OncoKB's curated transcript
    NM_001346897.2   c.2438T>G   p.Leu813Arg
    NM_001346900.2   c.2414T>G   p.Leu805Arg
    NM_001346941.2   c.1772T>G   p.Leu591Arg

One patient, one mutation, four names. Only the first is the one OncoKB curates.

Why the fallback matters, and what would go wrong without it
------------------------------------------------------------
OncoKB's mutation endpoint takes `hugoSymbol` and `alteration`. There is no transcript
parameter: the API has no way to express "this protein change, on that transcript". So
`alteration=L591R` is read as residue 591 of OncoKB's *own* transcript -- a different amino
acid, somewhere else in the protein. Asking that question is not asking about our variant.

SMART therefore compares the reported accession against OncoKB's curated one (fetched from
`/utils/allCuratedGenes`) and, where they differ, queries by genomic change instead. The
coordinates admit no interpretation, so OncoKB resolves them against its own transcript and
says which protein change it matched. The translation is done by whoever holds the curation.

This test asserts that, so that a regression cannot quietly return the pipeline to asking
the wrong question.
"""

import argparse
import csv
import sys

# The accession OncoKB curates EGFR on. Asserted rather than fetched: the point of the test
# is that SMART routes around this transcript, and reading the answer from the same API the
# code reads it from would let both move together and still pass.
ONCOKB_EGFR_TRANSCRIPT = "NM_005228"

EXPECTED = {
    "NM_005228":    dict(hgvsc="c.2573T>G", protein="p.L858R", direct=True),
    "NM_001346897": dict(hgvsc="c.2438T>G", protein="p.L813R", direct=False),
    "NM_001346900": dict(hgvsc="c.2414T>G", protein="p.L805R", direct=False),
    "NM_001346941": dict(hgvsc="c.1772T>G", protein="p.L591R", direct=False),
}


def read_maf(path):
    with open(path, errors="replace") as fh:
        if not fh.readline().startswith("#"):
            fh.seek(0)
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--maf", required=True)
    ap.add_argument("--output", help="write the per-check table here")
    a = ap.parse_args()

    rows = read_maf(a.maf)
    checks = []

    def check(name, ok, detail=""):
        checks.append((name, "PASS" if ok else "FAIL", detail))

    # 1. one row per whitelisted transcript, from a single input variant
    check("one_row_per_transcript", len(rows) == len(EXPECTED),
          f"{len(rows)} rows from 1 variant, expected {len(EXPECTED)}")

    by_tx = {(r.get("NM_Transcript") or "").split(".")[0]: r for r in rows}
    check("all_transcripts_present", set(by_tx) == set(EXPECTED),
          f"got {sorted(by_tx)}")

    verdicts, levels = set(), set()
    for tx, want in EXPECTED.items():
        r = by_tx.get(tx)
        if r is None:
            check(f"row_present:{tx}", False, "missing")
            continue

        # 2. each row carries its own transcript's nomenclature
        check(f"hgvsc:{tx}", (r.get("HGVSc") or "") == want["hgvsc"],
              f"{r.get('HGVSc')!r} vs {want['hgvsc']!r}")
        check(f"protein:{tx}", (r.get("HGVSp_Short") or "") == want["protein"],
              f"{r.get('HGVSp_Short')!r} vs {want['protein']!r}")

        # 3. the query route is the one the transcript calls for
        route = r.get("ONCOKB_QUERY_TYPE") or ""
        want_route = "MUTATION" if want["direct"] else "MUTATION_BY_GENOMIC_CHANGE"
        check(f"query_type:{tx}", route == want_route, f"{route!r} vs {want_route!r}")

        is_oncokb_tx = tx == ONCOKB_EGFR_TRANSCRIPT
        check(f"route_follows_curated_transcript:{tx}",
              (route == "MUTATION") == is_oncokb_tx,
              f"transcript {'is' if is_oncokb_tx else 'is not'} OncoKB's, route {route}")

        # 4. whatever the row is called, OncoKB was asked about its own protein change
        check(f"queried_alteration_is_oncokbs:{tx}",
              (r.get("ONCOKB_QUERY_ALTERATION") or "") == "L858R",
              f"{r.get('ONCOKB_QUERY_ALTERATION')!r}")

        # 4b. and the row says which accession that protein change belongs to, in RefSeq, the
        #     same way the whitelist is written. Without it the row admits the evidence came
        #     from another transcript but not which one, and you have to go and look it up.
        #     Compared without the version, because the comparison that routes the query is.
        check(f"oncokb_transcript_named:{tx}",
              (r.get("ONCOKB_TRANSCRIPT") or "").split(".")[0] == ONCOKB_EGFR_TRANSCRIPT,
              f"{r.get('ONCOKB_TRANSCRIPT')!r} vs {ONCOKB_EGFR_TRANSCRIPT!r}")

        # 4c. and it makes that comparison for you. "Yes" where the query went by protein
        #     change, "No" where it went by genomic change. The second check is the one that
        #     matters: if this column and ONCOKB_MAF_QUERY can ever disagree, the column is
        #     worse than useless, so they are checked against each other on every row.
        want_in_oncokb = "Yes" if want["direct"] else "No"
        check(f"selected_transcript_in_oncokb:{tx}",
              (r.get("SELECTED_TRANSCRIPT_IN_ONCOKB") or "") == want_in_oncokb,
              f"{r.get('SELECTED_TRANSCRIPT_IN_ONCOKB')!r}, wanted {want_in_oncokb!r}")
        check(f"in_oncokb_agrees_with_query:{tx}",
              ((r.get("SELECTED_TRANSCRIPT_IN_ONCOKB") or "") == "No")
              == ("Genomic_Change" in (r.get("ONCOKB_MAF_QUERY") or "")),
              f"{r.get('SELECTED_TRANSCRIPT_IN_ONCOKB')!r} vs {r.get('ONCOKB_MAF_QUERY')!r}")

        # 5. a fallback row says so, and records the protein change OncoKB resolved to, so a
        #    reader is never shown evidence without being told which name it belongs to
        if not want["direct"]:
            check(f"fallback_disclosed:{tx}",
                  "Genomic_Change" in (r.get("ONCOKB_MAF_QUERY") or ""),
                  f"{r.get('ONCOKB_MAF_QUERY')!r}")
            check(f"reference_protein_recorded:{tx}",
                  (r.get("ONCOKB_PROTEIN_CHANGE") or "") == "L858R",
                  f"{r.get('ONCOKB_PROTEIN_CHANGE')!r}")

        verdicts.add(r.get("ONCOGENIC") or "")
        levels.add(r.get("HIGHEST_LEVEL") or "")

    # 6. one genomic change, one answer: the evidence must not depend on the name
    check("verdict_identical_across_transcripts", len(verdicts) == 1, f"{sorted(verdicts)}")
    check("level_identical_across_transcripts", len(levels) == 1, f"{sorted(levels)}")
    check("verdict_is_oncogenic", verdicts == {"Oncogenic"}, f"{sorted(verdicts)}")
    check("level_is_1", levels == {"LEVEL_1"}, f"{sorted(levels)}")

    failed = [c for c in checks if c[1] == "FAIL"]
    width = max(len(c[0]) for c in checks)
    for name, status, detail in checks:
        mark = "    " if status == "PASS" else " >> "
        print(f"{mark}[{status}] {name:<{width}}  {detail}")
    print(f"\nSummary: {len(checks) - len(failed)}/{len(checks)} checks passed")
    print("VERIFICATION 7: " + ("PASS" if not failed else "FAIL"))

    if a.output:
        with open(a.output, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["check", "result", "detail"])
            w.writerows(checks)
        print(f"written: {a.output}")

    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
