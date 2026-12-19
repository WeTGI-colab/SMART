# verification6 — does the tumour type reach OncoKB?

Two runs, the same six variants, one difference: whether SMART is told the tumour type.

```bash
bash tests/run_all_verifications.sh --only verification6 --refs <refs-dir>
```

Twelve OncoKB queries and two VEP passes, so it runs in a few minutes on its own.

## What it is for

SMART accepts a tumour type three ways — `--tumour-type`, a per-variant `TUMOUR_TYPE`
column, or the filename — and uses it for the Tier 4 SVIG-UK classification (under development
and validation), specifically
O4. It does **not** pass it to OncoKB. `entrypoint.sh` calls `MafAnnotator.py` with no `-t`
and no `ONCOTREE_CODE` column, so every OncoKB query is pan-cancer. The annotator's own
help states the three routes it would accept:

```
Cancer type will be assigned based on the following priority:
    1) ONCOTREE_CODE in clinical data file
    2) ONCOTREE_CODE exist in MAF
    3) default tumor type (-t)
```

OncoKB is behaving correctly — it answers the question it was asked. The gap is that SMART
asks a pan-cancer question for a patient who has a specific tumour.

That matters because the pan-cancer answer is the **maximum across all tumour types**, not
the patient's. Measured against the live API:

| variant | pan-cancer | AML |
|---|---|---|
| `EGFR L858R` | LEVEL_1, 11 treatments | **no evidence at all**, 0 treatments |
| `BRAF V600E` | LEVEL_1, 30 treatments | LEVEL_3B, 2 treatments |
| `KRAS G12C` | LEVEL_1, 32 treatments | LEVEL_3B, 2 treatments |
| `KIT D816V` | LEVEL_1, 10 treatments | LEVEL_3B, 1 treatment |
| `IDH1 R132H` | LEVEL_1, 13 treatments | LEVEL_1, 3 treatments |
| `FLT3 D835Y` | LEVEL_1, 2 treatments | LEVEL_1, 2 treatments |

So for an AML sample carrying `EGFR L858R`, SMART reports LEVEL_1 and eleven lung-cancer
drugs, where OncoKB's AML answer is that there is no therapeutic evidence. And `LEVEL_3B` —
"FDA-approved in a *different* tumour type", which is exactly the caveat a reporting
scientist needs — is only ever returned when a tumour type is supplied, so it can never
appear in SMART's output as it stands. Tracked as legacy issue 26.

There is a mitigation worth knowing: SMART does expand all of OncoKB's treatments with
their `levelAssociatedCancerType`, so the fact that the LEVEL_1 belongs to melanoma is
present in `ONCOKB_TX_0_levelAssociatedCancerType.code`. The information is not missing. What
is wrong is the headline field, and the headline field is what gets read.

## The files

| | |
|---|---|
| `verification6_pan.vcf` | six variants, no tumour type anywhere |
| `verification6_aml.vcf` | the same six, with `TUMOUR_TYPE=AML` in INFO |
| `run_verification6.sh` | runs both — the second with `--tumour-type AML` as well |
| `verify.py` | queries the live API for both answers and compares |
| `results.tsv` | one row per fact compared |

The `aml` run supplies the tumour type by **both** routes at once, flag and column. They
agree, so the run is well defined either way. Which route takes precedence is a separate
question and belongs in its own test; this suite asks only whether the value reaches OncoKB
at all.

## `FLT3 D835Y` is the control, and it is the important row

It is an AML drug target, so its level and treatment count are the same pan-cancer and in
AML. **A test where every row moves proves nothing.** Four of its five facts must not move,
and if they ever do, the comparison itself is broken and the other rows mean nothing either.

Four, not five — and that distinction is the suite correcting its own first draft. The
original version marked FLT3 expected-PASS on *every* field, on the reasoning that its AML
answer equals its pan-cancer answer. The first run failed on one row and was right to:
`tumorTypeSummary` is populated for **every** variant once a tumour type is supplied, FLT3
included. The control had been given an expectation it could never meet.

## Expectations are derived, not hand-written

| check | what it compares | expected |
|---|---|---|
| `pan_vs_api` | the pan-cancer run against the pan-cancer answer | **PASS**, every field |
| `aml_vs_api` | the AML run against the AML answer | **per field** (see below) |
| `pan_vs_aml` | the two runs against each other | **XFAIL** where the API's answers differ |

For `aml_vs_api` the expectation belongs to the *field*, not the variant: where OncoKB's
pan-cancer and tumour-specific answers agree on a field, SMART's pan-cancer-derived value is
correctly equal to the tumour-specific truth and must **PASS**. Only where the two answers
differ can the missing tumour type cost anything, and only there is **XFAIL** right. That is
computed from the two API responses, so there is no hand-written special case to get wrong —
which is exactly how the FLT3 mistake above was removed rather than patched.

`XFAIL` rather than `FAIL` because a permanently red suite teaches people to ignore it, and
then it protects nothing.

`pan_vs_api` is what keeps the other two honest. If it fails, the comparison is wrong, not
SMART, and nothing else in the file should be believed.

The useful inversion: on the day SMART does pass the tumour type, the XFAILs become
**XPASS**, which the runner counts as a failure and which says so in plain words. The suite
tells you when the bug is fixed, not only when it regresses.

## Current result

```
PASS   41      of which pan_vs_api 30/30 — the comparison is sound
XFAIL  38      12 tumour-type summary, 10 treatment count, 8 highest level, 8 LEVEL_3B
FAIL    0
XPASS   0
```

Those four XFAIL groups are precisely what the missing tumour type costs.

## What it compares, and what it deliberately does not

Compared: the oncogenicity call, the highest sensitive level, the number of treatments,
whether `LEVEL_3B` appears, and whether a tumour-type summary exists.

Not compared: drug names, descriptions, citations. Those change as OncoKB is curated, and a
test that pins them breaks on every release for no reason. What must be stable is the
*shape* of the answer, because that is what changes when a tumour type is or is not given.

## What this suite does not cover

The three OncoVI benchmark cohorts carry **no tumour type** — verified across their truth
tables, their VCFs, the paper's annotation file and all seventeen supplementary files. So
they are run pan-cancer of necessity, which is fair to both tools but means the benchmark
cannot exercise this path at all. verification6 and the OncoVI comparison cover disjoint
things.

Worth recording while here: with `--tumour-type unknown`, `resolve_tumour_type` returns
`(None, None, None)` and `genie_target` falls through to `lambda e: True, "all tumour
types"`. O4 therefore counts every GENIE entry regardless of tumour type — the most
permissive setting, not the `lineage` default. That is the configuration the published
OncoVI comparison figures were produced under, and it belongs in their methods.
