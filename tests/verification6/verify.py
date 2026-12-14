#!/usr/bin/env python3
"""verification6 — does the tumour type reach OncoKB, and does the answer change?

Why this suite exists
---------------------
SMART accepts a tumour type three ways (`--tumour-type`, a per-variant `TUMOUR_TYPE`
column, the filename) and uses it for the Tier 4 SVIG-UK classification, specifically O4.
It does **not** pass it to OncoKB: `entrypoint.sh` calls `MafAnnotator.py` with no `-t` and
no `ONCOTREE_CODE` column, so every OncoKB query is pan-cancer.

That is not a cosmetic gap. OncoKB's answer for the *same* variant differs by tumour type,
and the pan-cancer answer is the maximum across all tumour types rather than the patient's.
Measured against the live API:

    BRAF V600E   pan-cancer: LEVEL_1, 30 treatments     AML: LEVEL_3B, 2 treatments
    KRAS G12C    pan-cancer: LEVEL_1, 32 treatments     AML: LEVEL_3B, 2 treatments
    KIT  D816V   pan-cancer: LEVEL_1, 10 treatments     AML: LEVEL_3B, 1 treatment
    IDH1 R132H   pan-cancer: LEVEL_1, 13 treatments     AML: LEVEL_1,  3 treatments
    EGFR L858R   pan-cancer: LEVEL_1, 11 treatments     AML: none,     0 treatments
    FLT3 D835Y   pan-cancer: LEVEL_1,  2 treatments     AML: LEVEL_1,  2 treatments

So for an AML sample carrying EGFR L858R, SMART reports LEVEL_1 and eleven lung-cancer
drugs, where OncoKB's AML answer is that there is no therapeutic evidence at all. And
LEVEL_3B — "FDA-approved in a *different* tumour type", which is exactly the caveat a
reporting scientist needs — is only ever returned when a tumour type is supplied, so it can
never appear in SMART's output as it stands.

FLT3 D835Y is the control. It is an AML drug target, so its level and treatment count are
the same pan-cancer and in AML. A test where every row moves proves nothing; this row must
not move, and if it ever does the comparison itself is broken.

How it checks
-------------
The live OncoKB API is the ground truth, queried twice per variant: once with no tumour
type, once with `tumorType=AML`. Then:

  pan_vs_api   the pan-cancer run against the pan-cancer answer     -> must PASS
  aml_vs_api   the AML run against the AML answer                   -> XFAIL, legacy issue 26
  pan_vs_aml   the two runs against each other                      -> XFAIL, legacy issue 26

`aml_vs_api` and `pan_vs_aml` are expected to fail *today*, and are recorded as XFAIL rather
than FAIL. A permanently red suite teaches people to ignore it; a recorded expectation does
not, and it inverts usefully: on the day SMART starts passing the tumour type, these turn
into XPASS and say so. Only unexpected results count as failures.

Exit codes: 0 every check met its expectation, 1 otherwise, 2 could not run.
"""

import argparse
import csv
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

API = "https://www.oncokb.org/api/v1/annotate/mutations/byProteinChange"

#: The six variants, their protein change for the API, and why each one is here.
VARIANTS = [
    ("IDH1_R132H", "IDH1", "R132H", "same level in AML, fewer treatments: the subtle case"),
    ("KIT_D816V",  "KIT",  "D816V", "LEVEL_1 pan-cancer, LEVEL_3B in AML"),
    ("EGFR_L858R", "EGFR", "L858R", "LEVEL_1 pan-cancer, NO evidence in AML: the strongest case"),
    ("BRAF_V600E", "BRAF", "V600E", "LEVEL_1 pan-cancer, LEVEL_3B in AML"),
    ("KRAS_G12C",  "KRAS", "G12C",  "LEVEL_1 pan-cancer, LEVEL_3B in AML"),
    ("FLT3_D835Y", "FLT3", "D835Y", "CONTROL: AML drug target, so pan == AML"),
]

TUMOUR = "AML"


# ----------------------------------------------------------------------------------------
# The ground truth
# ----------------------------------------------------------------------------------------

def api_query(token, gene, alteration, tumour_type=None, tries=3):
    """One OncoKB annotation. Returns the parsed body, or raises."""
    params = {"hugoSymbol": gene, "alteration": alteration, "referenceGenome": "GRCh38"}
    if tumour_type:
        params["tumorType"] = tumour_type
    url = API + "?" + urllib.parse.urlencode(params)
    request = urllib.request.Request(url, headers={"Authorization": f"Bearer {token}"})
    last = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=45) as response:
                return json.loads(response.read().decode("utf-8"))
        except (urllib.error.URLError, urllib.error.HTTPError, json.JSONDecodeError) as exc:
            last = exc
            if attempt < tries - 1:
                time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"OncoKB query failed after {tries} tries for "
                       f"{gene} {alteration} {tumour_type or 'pan-cancer'}: {last}")


def api_facts(body):
    """The few facts worth comparing, reduced from OncoKB's full answer.

    Deliberately not the whole body: the response carries drug names, descriptions and
    citation lists that change as OncoKB is curated, and a test that compares those breaks
    every release for no reason. What must be stable is the *shape* of the answer -- which
    level, how many treatments, which level tiers appear, whether a tumour-type summary
    exists -- because that is what changes when a tumour type is or is not supplied.
    """
    treatments = body.get("treatments") or []
    levels = sorted({(t.get("level") or "").strip() for t in treatments} - {""})
    return {
        "oncogenic": (body.get("oncogenic") or "").strip(),
        "highest_sensitive": (body.get("highestSensitiveLevel") or "").strip(),
        "n_treatments": len(treatments),
        "levels": ",".join(levels),
        "has_3b": "LEVEL_3B" in levels,
        "has_tumour_summary": bool((body.get("tumorTypeSummary") or "").strip()),
    }


# ----------------------------------------------------------------------------------------
# What SMART wrote
# ----------------------------------------------------------------------------------------

def read_maf(path):
    """{variant_id: row} from a Final_result_tier1.maf, keyed on the VCF ID column."""
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    with open(path, newline="", encoding="utf-8", errors="replace") as handle:
        first = handle.readline()
        if not first.startswith("#"):
            handle.seek(0)
        rows = {}
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row.get("Variant_ID") or row.get("ID") or "").strip()
            if not key or key == ".":
                # Fall back to gene + protein change, which is what the VCF ID encodes.
                gene = (row.get("Hugo_Symbol") or "").strip()
                prot = (row.get("HGVSp_Short") or "").lstrip("p.").strip()
                key = f"{gene}_{prot}" if gene and prot else ""
            if key:
                rows.setdefault(key, row)
    return rows


def blank(value):
    return (value or "").strip() in ("", ".", "nan", "NA", "None")


def maf_facts(row):
    """The same few facts, read out of SMART's MAF row."""
    levels = set()
    n_treatments = 0
    index = 0
    while True:
        key = f"ONCOKB_TX_{index}_level"
        if key not in row:
            break
        if not blank(row.get(key)):
            n_treatments += 1
            levels.add(row[key].strip())
        index += 1
    # The flat LEVEL_* columns MafAnnotator writes, as a cross-check on the TX_* blocks.
    for key in row:
        if key.startswith("LEVEL_") and not blank(row.get(key)):
            levels.add(key)
    return {
        "oncogenic": (row.get("ONCOGENIC") or "").strip(),
        "highest_sensitive": (row.get("HIGHEST_SENSITIVE_LEVEL")
                              or row.get("HIGHEST_LEVEL") or "").strip(),
        "n_treatments": n_treatments,
        "levels": ",".join(sorted(levels)),
        "has_3b": "LEVEL_3B" in levels,
        "has_tumour_summary": not blank(row.get("ONCOKB_TUMOR_TYPE_SUMMARY")),
    }


# ----------------------------------------------------------------------------------------
# Comparison
# ----------------------------------------------------------------------------------------

#: The facts compared, and what a difference in each one means.
COMPARED = (
    ("oncogenic",          "oncogenicity call"),
    ("highest_sensitive",  "highest sensitive level"),
    ("n_treatments",       "number of treatments"),
    ("has_3b",             "LEVEL_3B present"),
    ("has_tumour_summary", "tumour-type summary present"),
)


def compare(label, left, right, left_name, right_name, variant, note, out,
            expectation=None, expect_per_field=None):
    """One row per fact compared.

    `expectation` fixes the expectation for every field. `expect_per_field` instead gives
    a {field: 'PASS'|'XFAIL'} mapping, which is what `aml_vs_api` needs: the expectation
    there is not a property of the variant but of the *field*. Where OncoKB's pan-cancer
    and tumour-specific answers agree on a field, SMART's pan-cancer-derived value is
    correctly equal to the tumour-specific truth and must PASS; only where they differ can
    the missing tumour type show up, and only there is XFAIL right.

    The first run of this suite got that wrong. FLT3 D835Y was marked expected-PASS for
    every field because its AML level and treatment count equal its pan-cancer ones -- but
    `tumorTypeSummary` is populated for *every* variant once a tumour type is supplied, so
    the control failed on a field it was never going to match. Deriving the expectation
    from the two answers removes the hand-written special case and the mistake with it.
    """
    for field, description in COMPARED:
        expect = (expect_per_field or {}).get(field, expectation or "PASS")
        a, b = left.get(field), right.get(field)
        agree = (a == b)
        if agree:
            result = "PASS" if expect == "PASS" else "XPASS"
        else:
            result = "FAIL" if expect == "PASS" else "XFAIL"
        out.append({
            "check": label, "variant": variant, "field": description,
            left_name: a, right_name: b,
            "expected": expect, "result": result, "note": note,
        })


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pan-maf", required=True, help="Final_result_tier1.maf of the pan-cancer run")
    parser.add_argument("--aml-maf", required=True, help="Final_result_tier1.maf of the --tumour-type AML run")
    parser.add_argument("--results", required=True, help="where to write the results TSV")
    parser.add_argument("--token", default=os.environ.get("ONCOKB_TOKEN", ""),
                        help="OncoKB token (default: $ONCOKB_TOKEN)")
    parser.add_argument("--tumour-type", default=TUMOUR)
    args = parser.parse_args(argv)

    if not args.token:
        print("[FAIL] no OncoKB token: set ONCOKB_TOKEN or pass --token")
        return 2

    try:
        pan_rows = read_maf(args.pan_maf)
        aml_rows = read_maf(args.aml_maf)
    except FileNotFoundError as exc:
        print(f"[FAIL] cannot read a run's output: {exc}")
        print("       run run_verification6.sh first")
        return 2

    print(f"[INFO] pan-cancer run: {len(pan_rows)} variants in {args.pan_maf}")
    print(f"[INFO] {args.tumour_type} run      : {len(aml_rows)} variants in {args.aml_maf}")

    out = []
    for variant_id, gene, alteration, why in VARIANTS:
        print(f"\n>>> {variant_id}  ({why})")
        try:
            truth_pan = api_facts(api_query(args.token, gene, alteration))
            truth_tt = api_facts(api_query(args.token, gene, alteration, args.tumour_type))
        except RuntimeError as exc:
            print(f"    [SKIP] {exc}")
            out.append({"check": "api", "variant": variant_id, "field": "query",
                        "smart": "", "truth": "", "expected": "PASS",
                        "result": "SKIP", "note": str(exc)[:120]})
            continue

        print(f"    API pan-cancer : level={truth_pan['highest_sensitive'] or 'none':9s} "
              f"n={truth_pan['n_treatments']:<3d} 3B={truth_pan['has_3b']} "
              f"summary={truth_pan['has_tumour_summary']}")
        print(f"    API {args.tumour_type:<11s}: level={truth_tt['highest_sensitive'] or 'none':9s} "
              f"n={truth_tt['n_treatments']:<3d} 3B={truth_tt['has_3b']} "
              f"summary={truth_tt['has_tumour_summary']}")

        pan_row, aml_row = pan_rows.get(variant_id), aml_rows.get(variant_id)
        if pan_row is None or aml_row is None:
            missing = "pan-cancer" if pan_row is None else args.tumour_type
            print(f"    [FAIL] {variant_id} is absent from the {missing} run's MAF")
            out.append({"check": "present", "variant": variant_id, "field": "row in MAF",
                        "smart": "absent", "truth": "expected", "expected": "PASS",
                        "result": "FAIL", "note": f"missing from the {missing} run"})
            continue

        smart_pan, smart_aml = maf_facts(pan_row), maf_facts(aml_row)

        # 1. The pan-cancer run must reproduce the pan-cancer answer. This is the check
        #    that keeps the other two honest: if it fails, the comparison is wrong, not
        #    SMART.
        compare("pan_vs_api", smart_pan, truth_pan, "smart", "truth",
                variant_id, "pan-cancer run vs OncoKB with no tumour type", out,
                expectation="PASS")

        # 2. The AML run against the AML answer, field by field. Expect a match wherever
        #    OncoKB's two answers agree -- there the pan-cancer query is accidentally
        #    right -- and a mismatch only where they differ, which is where the missing
        #    tumour type actually costs something.
        per_field = {}
        for field, _ in COMPARED:
            per_field[field] = ("PASS" if truth_pan.get(field) == truth_tt.get(field)
                                else "XFAIL")
        compare("aml_vs_api", smart_aml, truth_tt, "smart", "truth", variant_id,
                "legacy issue 26: no -t and no ONCOTREE_CODE reaches MafAnnotator, so the AML "
                "run asks a pan-cancer question", out, expect_per_field=per_field)

        # 3. And the two runs should differ from each other wherever the API's answers do.
        if truth_pan == truth_tt:
            compare("pan_vs_aml", smart_pan, smart_aml, "smart", "truth",
                    variant_id, "the API gives the same answer either way, so the two "
                    "runs agreeing is correct", out, expectation="PASS")
        else:
            for field, description in COMPARED:
                differs_in_api = truth_pan.get(field) != truth_tt.get(field)
                same_in_smart = smart_pan.get(field) == smart_aml.get(field)
                if not differs_in_api:
                    continue
                out.append({
                    "check": "pan_vs_aml", "variant": variant_id, "field": description,
                    "smart": f"pan={smart_pan.get(field)} aml={smart_aml.get(field)}",
                    "truth": f"pan={truth_pan.get(field)} aml={truth_tt.get(field)}",
                    "expected": "XFAIL",
                    "result": "XFAIL" if same_in_smart else "XPASS",
                    "note": "legacy issue 26: the API's two answers differ here; SMART's two runs "
                            "should differ too",
                })

    # --- write and summarise ---
    columns = ["check", "variant", "field", "smart", "truth", "expected", "result", "note"]
    with open(args.results, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(out)

    counts = {}
    for row in out:
        counts[row["result"]] = counts.get(row["result"], 0) + 1

    print("\n" + "=" * 70)
    print("  verification6 — tumour type through to OncoKB")
    print("=" * 70)
    for result in ("PASS", "XFAIL", "XPASS", "FAIL", "SKIP"):
        if counts.get(result):
            print(f"  {result:6s} {counts[result]:4d}")
    print(f"\n  written: {args.results}")

    unexpected = counts.get("FAIL", 0) + counts.get("XPASS", 0)
    if counts.get("XPASS"):
        print(f"\n  {counts['XPASS']} check(s) passed that were expected to fail. If SMART now "
              f"passes the\n  tumour type to OncoKB, legacy issue 26 is fixed and this suite's "
              f"expectations need\n  updating -- change the XFAILs to PASS.")
    if counts.get("FAIL"):
        print(f"\n  {counts['FAIL']} unexpected failure(s):")
        for row in out:
            if row["result"] == "FAIL":
                print(f"    {row['variant']:12s} {row['check']:12s} {row['field']}: "
                      f"smart={row.get('smart')!r} truth={row.get('truth')!r}")
    if not unexpected:
        print("\n  [OK] every check met its expectation")
    return 1 if unexpected else 0


if __name__ == "__main__":
    sys.exit(main())
