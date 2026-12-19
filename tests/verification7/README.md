# Verification 7 — one variant, several preferred transcripts, one run

## What this covers that nothing else did

`verification3` runs the pipeline twice, once per transcript list, with **one** accession per
gene in each. It proves the whitelist drives the annotation.

The behaviour the application note claims is different: put **two or more accessions for the
same gene in one whitelist**, and SMART annotates and reports each of them, every row with
its own knowledgebase query. Until this suite existed that claim was covered only by
`tests/test_multi_transcript.py`, whose integration case starts from a VCF that *already*
holds two records — it never exercised VEP → `oncokb2.0.py` → `vcf2table` against a
two-accession whitelist.

## The fixture

One variant, `chr7:55191822 T>G`, and four RefSeq accessions for EGFR. The same DNA change
is named four different ways, because the transcripts start at different places and number
their residues differently:

| accession | HGVSc | protein | |
|---|---|---|---|
| `NM_005228.5` | c.2573T>G | p.Leu858Arg | MANE Select, **and OncoKB's curated transcript** |
| `NM_001346897.2` | c.2438T>G | p.Leu813Arg | |
| `NM_001346900.2` | c.2414T>G | p.Leu805Arg | |
| `NM_001346941.2` | c.1772T>G | p.Leu591Arg | |

One patient, one mutation, four names. Only the first is the one anybody recognises, and
only the first is the one OncoKB curates.

## Why the genomic fallback is the thing under test

OncoKB's mutation endpoint takes `hugoSymbol` and `alteration` and **has no transcript
parameter**. `alteration=L591R` is therefore read as residue 591 of OncoKB's *own* EGFR
transcript — a different amino acid, elsewhere in the protein. Sending it is not asking about
this patient's variant.

SMART compares the reported accession against OncoKB's curated one (from
`/utils/allCuratedGenes`) and, where they differ, queries by genomic change instead.
Coordinates admit no interpretation: OncoKB resolves them against its own transcript and
reports which protein change it matched.

Before 2.0 the protein string was sent as named by whichever transcript was reported, and a
non-curated transcript came back `Unknown`. That reads as lost information, but it was a
question about a different variant that happened to have no answer — had OncoKB held an entry
at that residue, SMART would have returned evidence belonging to a mutation the patient does
not have. This suite exists so that a regression cannot quietly reinstate that.

## What `verify.py` asserts

44 checks, all of which must pass:

- one input variant with four whitelisted accessions produces **four output rows**;
- each row carries its own `HGVSc` and `HGVSp_Short`;
- the query route follows whether the accession is OncoKB's curated one — `MUTATION` for
  `NM_005228`, `MUTATION_BY_GENOMIC_CHANGE` for the other three — and this is checked against
  the accession rather than hard-coded per row;
- **every** row records `ONCOKB_QUERY_ALTERATION = L858R`, so what OncoKB was actually asked
  is on the row whatever the row is called;
- fallback rows disclose the fallback in `ONCOKB_MAF_QUERY` and record `ONCOKB_PROTEIN_CHANGE`;
- every row names the accession that protein change belongs to in `ONCOKB_TRANSCRIPT`, in the
  same namespace as the whitelist the user supplied, so the comparison is RefSeq against
  RefSeq;
- every row answers that comparison outright in `SELECTED_TRANSCRIPT_IN_ONCOKB`, and the
  answer is checked to agree with `ONCOKB_MAF_QUERY` on every row — a Yes/No that could
  contradict how the query was routed would be worse than no column at all;
- the verdict and therapy level are **identical across all four rows** — one genomic change,
  one answer. The evidence must not depend on the name.

## Running it

```bash
export ONCOKB_TOKEN="<your-token>"
bash tests/verification7/run_verification7.sh
```

or through the suite:

```bash
bash tests/run_all_verifications.sh --only verification7 \
    --image monkiky/smart:2.1.2 --refs /path/to/refs
```

It needs the reference directory and a live OncoKB token, because the point is the real API's
behaviour rather than a recorded one.

## A note on the fixture files

Only `verification7.vcf.gz` and its index are tracked; there is deliberately no plain-text
twin. `verification1` shipped both, they drifted to 18 records against 22, and the stale copy
became a wrong figure in the manuscript. One file, one source of truth.
