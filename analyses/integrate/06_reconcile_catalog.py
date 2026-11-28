#!/usr/bin/env python3
"""Reconcile Selenoprofiles 4.4.9 predictions with the OctDeg2.0 working GFF3.

For every Selenoprofiles prediction (one .gff per prediction) we find the
annotated genes it overlaps. A prediction is assigned to a selenoprotein gene
when it overlaps an annotated gene whose Name matches a selenoprotein gene
symbol. Predictions that overlap no annotated selenoprotein gene are listed as
unassigned (mostly single-exon, retrocopy-like hits).

Output:
  table2_catalog_v2.tsv          one row per assigned gene
  table_s1_all_predictions.tsv   every prediction with its overlap
"""
import csv
import glob
import os
import re
import sys

SP_OUT = os.path.expanduser(
    "~/seleno_analysis/full/Octodon_degus.odegus_genome/output")
HERE = os.path.dirname(os.path.abspath(__file__))
GFF3 = os.path.join(HERE, "..", "..", "..", "DEGUS GENOME 2.0",
                    "hifiasm_041425_denovoEnhanced_peaks2utr_sorted.gff3")

SELENO_RE = re.compile(
    r"^(Gpx[1-8]|Txnrd[1-3]|Dio[1-3]|Seleno[fhikmnopstvw]|Msrb1|Sephs2|"
    r"Secisbp2|Eefsec|Pstk|Sepsecs|Trnau1ap)$")


def load_genes(path):
    genes = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            m = re.search(r"Name=([^;]+)", f[8])
            name = m.group(1) if m else "?"
            genes.setdefault(f[0], []).append(
                (int(f[3]), int(f[4]), f[6], name))
    return genes


def load_prediction(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)
            if l.strip() and not l.startswith("#")]
    cds = [r for r in rows if r[2] in ("CDS", "exon")] or rows
    chrom = cds[0][0]
    start = min(int(r[3]) for r in cds)
    end = max(int(r[4]) for r in cds)
    return chrom, start, end, cds[0][6], len(cds)


def main():
    genes = load_genes(GFF3)
    preds = []
    for p in sorted(glob.glob(os.path.join(SP_OUT, "*.gff"))):
        family, idx, label = os.path.basename(p)[:-4].split(".")
        chrom, s, e, strand, n_ex = load_prediction(p)
        hits = [g for g in genes.get(chrom, []) if g[0] <= e and g[1] >= s]
        names = sorted({g[3] for g in hits})
        sel = [n for n in names if SELENO_RE.match(n)]
        preds.append(dict(prediction=f"{family}.{idx}", family=family,
                          label=label, chrom=chrom, start=s, end=e,
                          strand=strand, n_exons=n_ex,
                          span_kb=round((e - s + 1) / 1000, 1),
                          overlapping_genes=",".join(names) or "none",
                          assigned_gene=sel[0] if len(sel) == 1 else
                          ("|".join(sel) if sel else "")))

    with open(os.path.join(HERE, "table_s1_all_predictions.tsv"), "w",
              newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(preds[0]), delimiter="\t")
        w.writeheader()
        w.writerows(preds)

    assigned = {}
    for p in preds:
        g = p["assigned_gene"]
        if not g or "|" in g:
            continue
        # keep the prediction with most exons if several hit the same gene
        if g not in assigned or p["n_exons"] > assigned[g]["n_exons"]:
            assigned[g] = p
    with open(os.path.join(HERE, "table2_catalog_v2.tsv"), "w",
              newline="") as fh:
        cols = ["gene", "prediction", "label", "chrom", "start", "end",
                "strand", "n_exons", "span_kb"]
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for g in sorted(assigned):
            p = assigned[g]
            w.writerow([g] + [p[c] for c in cols[1:]])

    print(f"{len(preds)} predictions; {len(assigned)} assigned genes")
    for g in sorted(assigned):
        p = assigned[g]
        print(f"{g:9s} {p['prediction']:12s} {p['label']:15s} {p['chrom']}:"
              f"{p['start']}-{p['end']} {p['strand']} ex={p['n_exons']} "
              f"{p['span_kb']}kb")
    print("\nUnassigned / ambiguous:")
    for p in preds:
        if not p["assigned_gene"] or "|" in p["assigned_gene"]:
            print(f"  {p['prediction']:12s} {p['label']:15s} {p['chrom']}:"
                  f"{p['start']} ex={p['n_exons']} -> "
                  f"{p['overlapping_genes']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
