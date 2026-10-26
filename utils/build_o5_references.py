#!/usr/bin/env python3

# =============================================================================
# build_o5_references.py
# =============================================================================
#
# DESCRIPTION:
#   Builds an optional table of (likely) oncogenic missense reference variants for
#   the SVIG-UK O5 missense route in svig_uk_classifier.py. The SVIG-UK canonical
#   variants list is always used by the classifier; this table adds others.
#
#   TWO SOURCES, AND THEY ARE NOT EQUIVALENT
#
#   --clinvar   ClinVar's ONC field: an *oncogenicity* classification, distinct from
#               the germline CLNSIG, following the ClinGen/VICC framework that SVIG-UK
#               derives from. The SOP names ClinVar as a place to look for O5
#               references; it does not name CGI. Entries carry genomic coordinates,
#               so this builder translates each one on the gene's MANE Select
#               transcript and writes the transcript out with it. A reference that
#               names its transcript is matched through the genome by the classifier
#               rather than on residue number alone.
#
#   --cgi-dictionary   the Cancer Genome Interpreter catalogue, read from the
#               gene:protein dictionary distributed with OncoVI
#               (resources/cgi_dictionary.txt, https://github.com/MGCarta/oncovi).
#               CGI entries carry no transcript and no coordinate, so the classifier
#               can only match them on residue number, guarded by the reference amino
#               acid agreeing. 98 of its 2,782 entries are numbered on a transcript
#               that is not the gene's MANE Select -- EZH2 Y641, the lymphoma hotspot
#               that MANE numbers Y646, among them -- and those can never match.
#               CGI data are subject to CGI's terms of use.
#
# OUTPUT (tab-separated): gene transcript protein assessment source
# =============================================================================

import argparse
import gzip
import importlib.util
import json
import os
import re
import sys

MISSENSE = re.compile(r"^p\.[A-Z]\d+[A-Z]$")
ONC_WANTED = {"Oncogenic": "Oncogenic", "Likely_oncogenic": "Likely Oncogenic"}
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def load_classifier():
    """The classifier's own transcript, genome and codon code, rather than a second copy.

    A reimplementation here would be measuring itself: the point of this table is that the
    residues in it are the residues the classifier will compute."""
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "scripts", "svig_uk_classifier.py")
    spec = importlib.util.spec_from_file_location("svig_uk_classifier", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["svig_uk_classifier"] = mod
    spec.loader.exec_module(mod)
    return mod


def mane_select(summary_path):
    """gene symbol -> MANE Select RefSeq accession, with version."""
    out = {}
    with open(summary_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[9] == "MANE Select":
                out[f[3]] = f[5]
    return out


def codon_amino_acids(sv, tx, genome, residue, pos, ref, alt):
    """(reference, alternate) amino acid for a SNV at `pos` in `residue`'s codon.

    cds_to_genomic returns 1-based genomic positions already in transcript order, so a
    minus-strand codon is complemented but NOT reversed -- reversing it as well silently
    yields the wrong amino acid for every minus-strand gene, which a control against
    references whose transcript is known will catch."""
    codon = [tx.cds_to_genomic(3 * residue - k) for k in (2, 1, 0)]
    if None in codon or pos not in codon:
        return None, None
    bases = [genome.fetch(tx.chrom, p - 1, p).upper() for p in codon]
    # A VCF's REF and ALT are forward-strand bases, whatever the gene's strand, so REF is
    # compared with the genome as it stands. Only once the codon is put into transcript
    # orientation does ALT need complementing with it.
    if bases[codon.index(pos)] != ref:
        return None, None
    sub = alt.translate(COMPLEMENT) if tx.strand == "-" else alt
    if tx.strand == "-":
        bases = [b.translate(COMPLEMENT) for b in bases]
    ref_codon = "".join(bases)
    bases[codon.index(pos)] = sub
    return sv.GENETIC_CODE.get(ref_codon), sv.GENETIC_CODE.get("".join(bases))


def gene_transcripts(models_path):
    """gene symbol -> every coding RefSeq accession on a primary contig, from the same
    table the classifier reads. Used to find which transcript a residue number belongs to
    when it is not the MANE Select."""
    out = {}
    opener = gzip.open if models_path.endswith(".gz") else open
    with opener(models_path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 13 or not f[1].startswith("NM_") or "_" in f[2]:
                continue
            out.setdefault(f[12], set()).add(f[1].split(".")[0])
    return out


def residue_amino_acid(sv, tx, genome, residue):
    """The reference amino acid at `residue`, or None if it cannot be read."""
    codon = [tx.cds_to_genomic(3 * residue - k) for k in (2, 1, 0)]
    if None in codon:
        return None
    bases = "".join(genome.fetch(tx.chrom, p - 1, p).upper() for p in codon)
    if tx.strand == "-":
        bases = bases.translate(COMPLEMENT)   # already in transcript order; complement only
    return sv.GENETIC_CODE.get(bases)


def stamp_cgi_transcripts(sv, entries, mane, by_gene, res, genome, report):
    """Give every CGI reference the transcript its residue numbering actually belongs to.

    CGI records a gene and a protein change and nothing else, so the classifier can only
    match it on residue number, guarded by the reference amino acid agreeing. That guard
    stops wrong matches but not silent misses: EZH2 Y641 is numbered on a transcript MANE
    numbers Y646, so it can never match anything. Here each entry is checked against the
    MANE Select first and then the gene's other transcripts, and the one whose residue
    carries the stated amino acid is written out with it. An entry that matches none is
    dropped, because it cannot match at run time either."""
    for gene, change in entries:
        parts = sv.protein_parts(sv.normalise_protein(change))
        if not parts or parts[1] != parts[2]:
            report["unparseable"] += 1
            continue
        ref_aa, pos = parts[0], parts[1]
        candidates = []
        if gene in mane:
            candidates.append(mane[gene].split(".")[0])
        candidates += sorted(by_gene.get(gene, set()) - set(candidates))
        for acc in candidates:
            tx = (res.transcripts.get(acc) or [None])[0]
            if tx is None:
                continue
            if residue_amino_acid(sv, tx, genome, pos) == ref_aa:
                report["MANE Select" if acc == candidates[0] else "another transcript"] += 1
                yield gene, acc, change, "Oncogenic"
                break
        else:
            report["no transcript carries that residue"] += 1


def clinvar_references(sv, path, mane, models_path, fasta, report):
    """(likely) oncogenic ClinVar missense variants, as (gene, transcript, protein, class)."""
    genome = sv.Genome(fasta)
    res = None
    for name in dir(sv):
        obj = getattr(sv, name)
        if isinstance(obj, type) and hasattr(obj, "load_transcript_models"):
            res = obj()
            break
    wanted = {a.split(".")[0] for a in mane.values()}
    res.load_transcript_models(models_path, accessions=wanted)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt, info = f[0], int(f[1]), f[3], f[4], f[7]
            m = re.search(r"(?:^|;)ONC=([^;]*)", info)
            if not m or m.group(1) not in ONC_WANTED:
                continue
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                report["not a SNV"] += 1
                continue
            assessment = ONC_WANTED[m.group(1)]
            g = re.search(r"(?:^|;)GENEINFO=([^;:]*)", info)
            gene = g.group(1) if g else None
            if not gene or gene not in mane:
                report["gene has no MANE Select"] += 1
                continue
            acc = mane[gene]
            tx = (res.transcripts.get(acc.split(".")[0]) or [None])[0]
            if tx is None:
                report["no transcript model"] += 1
                continue
            chrom = chrom if chrom.startswith("chr") else "chr" + chrom
            if chrom != tx.chrom:
                report["different contig"] += 1
                continue
            residue = tx.residue_at(pos)
            if residue is None:
                report["not in the coding sequence"] += 1
                continue
            ref_aa, alt_aa = codon_amino_acids(sv, tx, genome, residue, pos, ref, alt)
            if ref_aa is None or alt_aa is None:
                report["codon could not be read"] += 1
                continue
            if ref_aa == alt_aa or "*" in (ref_aa, alt_aa):
                report["not missense"] += 1
                continue
            report["written"] += 1
            yield gene, acc, f"p.{ref_aa}{residue}{alt_aa}", assessment


def main(argv=None):
    ap = argparse.ArgumentParser(description="O5 missense reference variants")
    ap.add_argument("--cgi-dictionary", help="OncoVI resources/cgi_dictionary.txt")
    ap.add_argument("--cgi-table", help="an existing o5_reference_variants.tsv to re-stamp; "
                                        "use when the upstream CGI dictionary is not to hand")
    ap.add_argument("--clinvar", help="ClinVar VCF (clinvar.vcf.gz); uses its ONC field")
    ap.add_argument("--mane", help="MANE summary (required with --clinvar)")
    ap.add_argument("--transcript-models", help="ncbiRefSeq.hg38.txt.gz (required with --clinvar)")
    ap.add_argument("--fasta", help="hg38.fa, faidx-indexed (required with --clinvar)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    if not (args.cgi_dictionary or args.cgi_table or args.clinvar):
        ap.error("give --clinvar, --cgi-dictionary, --cgi-table, or a combination")
    if args.cgi_dictionary and args.cgi_table:
        ap.error("--cgi-dictionary and --cgi-table are two ways to read the same thing")
    if args.clinvar and not (args.mane and args.transcript_models and args.fasta):
        ap.error("--clinvar needs --mane, --transcript-models and --fasta")

    rows, report = [], {}
    if args.clinvar:
        sv = load_classifier()
        report = {k: 0 for k in ("written", "not a SNV", "gene has no MANE Select",
                                 "no transcript model", "different contig",
                                 "not in the coding sequence", "codon could not be read",
                                 "not missense")}
        for gene, acc, protein, assessment in clinvar_references(
                sv, args.clinvar, mane_select(args.mane), args.transcript_models,
                args.fasta, report):
            rows.append((gene, acc, protein, assessment, "ClinVar oncogenicity (ONC)"))
    if args.cgi_dictionary or args.cgi_table:
        if args.cgi_dictionary:
            with open(args.cgi_dictionary) as fh:
                entries = json.load(fh)
            pairs = [tuple(k.split(":", 1)) for k in sorted(entries)
                     if MISSENSE.match(k.split(":", 1)[1])]
        else:
            import csv as _csv
            with open(args.cgi_table) as fh:
                pairs = [(r["gene"], r["protein"]) for r in _csv.DictReader(fh, delimiter="\t")
                         if "CGI" in (r.get("source") or "") and MISSENSE.match(r["protein"])]
        if args.mane and args.transcript_models and args.fasta:
            sv = sv if args.clinvar else load_classifier()
            by_gene = gene_transcripts(args.transcript_models)
            genes = {g for g, _ in pairs}
            wanted = {a.split(".")[0] for g, a in mane_select(args.mane).items() if g in genes}
            for g in genes:
                wanted |= by_gene.get(g, set())
            res2 = None
            for name in dir(sv):
                obj = getattr(sv, name)
                if isinstance(obj, type) and hasattr(obj, "load_transcript_models"):
                    res2 = obj()
                    break
            res2.load_transcript_models(args.transcript_models, accessions=wanted)
            cgi_report = {k: 0 for k in ("MANE Select", "another transcript",
                                         "no transcript carries that residue", "unparseable")}
            for gene, acc, change, assessment in stamp_cgi_transcripts(
                    sv, pairs, mane_select(args.mane), by_gene, res2,
                    sv.Genome(args.fasta), cgi_report):
                rows.append((gene, acc, change, assessment,
                             "CGI validated oncogenic mutations"))
            print("  CGI entries, by the transcript their numbering fits:")
            for k, v in sorted(cgi_report.items()):
                if v:
                    print(f"       {v:6d}  {k}")
        else:
            for gene, change in pairs:
                rows.append((gene, "", change, "Oncogenic",
                             "CGI validated oncogenic mutations"))

    # ClinVar first: where both name the same change, the classifier takes the strongest
    # evidence it finds, but a reference carrying a transcript is the one worth having.
    with open(args.out, "w") as out:
        out.write("gene\ttranscript\tprotein\tassessment\tsource\n")
        for r in rows:
            out.write("\t".join(r) + "\n")
    by_source = {}
    for r in rows:
        by_source[r[4]] = by_source.get(r[4], 0) + 1
    for k, v in sorted(by_source.items()):
        print(f"  {v:6d}  {k}")
    if report:
        print("  ClinVar records not written:")
        for k, v in sorted(report.items()):
            if k != "written" and v:
                print(f"       {v:6d}  {k}")
    print(f"wrote {len(rows)} references -> {args.out}")


if __name__ == "__main__":
    main()
