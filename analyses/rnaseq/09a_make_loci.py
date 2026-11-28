#!/usr/bin/env python3
"""Coding exons and read-counting regions for the RNA-seq analysis.

Loci: the 29 assigned predictions of the catalogue (table2_catalog_v2.tsv) and
the 13 Sec-labelled predictions that overlap no annotated selenoprotein gene
(table_s1_all_predictions.tsv, label 'selenocysteine', no assigned gene),
named retro_<prediction>.

Input : ../integrate/table2_catalog_v2.tsv, ../integrate/table_s1_all_predictions.tsv,
        Selenoprofiles GFF files in SP_OUT
Output: cds_exons.tsv  locus, prediction, chrom, start, end, strand (1-based CDS exons)
        regions.bed    each locus from 1 kb upstream to 5 kb downstream of the CDS
"""
import csv
import glob
import os

HERE = os.path.dirname(os.path.abspath(__file__))
INTEGRATE = os.path.join(HERE, "..", "integrate")
SP_OUT = os.path.expanduser(
    "~/seleno_analysis/full/Octodon_degus.odegus_genome/output")
UP, DOWN = 1000, 5000


def gff_exons(pred):
    files = glob.glob(os.path.join(SP_OUT, f"{pred}.*.gff"))
    assert len(files) == 1, (pred, files)
    out = []
    for line in open(files[0]):
        f = line.rstrip("\n").split("\t")
        if len(f) > 6 and f[2] == "CDS":
            out.append((f[0], int(f[3]), int(f[4]), f[6]))
    return sorted(out, key=lambda x: x[1])


def main():
    loci = [(r["gene"], r["prediction"]) for r in csv.DictReader(
        open(os.path.join(INTEGRATE, "table2_catalog_v2.tsv")), delimiter="\t")]
    loci += [(f"retro_{r['prediction']}", r["prediction"])
             for r in csv.DictReader(open(os.path.join(
                 INTEGRATE, "table_s1_all_predictions.tsv")), delimiter="\t")
             if r["label"] == "selenocysteine" and not r["assigned_gene"]]
    with open(os.path.join(HERE, "cds_exons.tsv"), "w") as ce, \
            open(os.path.join(HERE, "regions.bed"), "w") as bed:
        ce.write("locus\tprediction\tchrom\tstart\tend\tstrand\n")
        regions = []
        for name, pred in loci:
            ex = gff_exons(pred)
            for c, s, e, st in ex:
                ce.write(f"{name}\t{pred}\t{c}\t{s}\t{e}\t{st}\n")
            c, st = ex[0][0], ex[0][3]
            s, e = ex[0][1], ex[-1][2]
            lo, hi = (s - UP, e + DOWN) if st == "+" else (s - DOWN, e + UP)
            regions.append((c, max(lo - 1, 0), hi, name))
        for r in sorted(regions, key=lambda x: (x[0], x[1])):
            bed.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main()
