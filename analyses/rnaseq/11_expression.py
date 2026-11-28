#!/usr/bin/env python3
"""Reads on the coding exons of each selenoprotein locus in the seven brain
RNA-seq runs (PRJNA326273).

Input : ~/seleno_analysis/rnaseq/bam/<run>.seleno.bam and <run>.mapped
        cds_exons.tsv
Output: table_rnaseq_expression.tsv
        one row per locus: reads per run (MAPQ >= 1, overlapping a CDS exon),
        total, number of runs with >= 1 read, median RPKM over the runs.
        table_rnaseq_selenop_depth.tsv
        read depth per base, summed over the runs, across the last Selenop
        exon and 1.2 kb beyond the predicted stop (SELENOP_WINDOW).
Requires samtools on PATH (conda env 'degu-rnaseq').
"""
import csv
import os
import statistics
import subprocess
import sys
import tempfile

W = os.path.expanduser("~/seleno_analysis/rnaseq")
HERE = os.path.dirname(os.path.abspath(__file__))
# sample names used in Altimiras et al. 2017 (Table 1 of the manuscript)
RUNS = {"SRR6324455": "gb1", "SRR6324454": "gb2", "SRR6324453": "gb3",
        "SRR6324452": "pb1", "SRR6324458": "pb2", "SRR6324457": "pb3",
        "SRR6324456": "pb4"}
SELENOP_WINDOW = ("chr23", 52402598, 52404400)


def main():
    loci = {}
    for r in csv.DictReader(open(os.path.join(HERE, "cds_exons.tsv")),
                            delimiter="\t"):
        loci.setdefault(r["locus"], []).append(
            (r["chrom"], int(r["start"]), int(r["end"])))
    mapped = {r: int(open(f"{W}/bam/{r}.mapped").read()) for r in RUNS}
    rows = []
    for name, exons in loci.items():
        cds_len = sum(e - s + 1 for _, s, e in exons)
        with tempfile.NamedTemporaryFile("w", suffix=".bed",
                                         delete=False) as bed:
            for c, s, e in exons:
                bed.write(f"{c}\t{s - 1}\t{e}\n")
        counts = {}
        for run in RUNS:
            out = subprocess.run(
                ["samtools", "view", "-c", "-q", "1", "-L", bed.name,
                 f"{W}/bam/{run}.seleno.bam"],
                check=True, capture_output=True, text=True).stdout
            counts[run] = int(out)
        os.unlink(bed.name)
        rpkm = [counts[r] / (cds_len / 1e3) / (mapped[r] / 1e6) for r in RUNS]
        rows.append(dict(locus=name, cds_bp=cds_len,
                         **{RUNS[r]: counts[r] for r in RUNS},
                         total=sum(counts.values()),
                         runs_detected=sum(1 for v in counts.values() if v),
                         median_rpkm=f"{statistics.median(rpkm):.2f}"))
    rows.sort(key=lambda x: -float(x["median_rpkm"]))
    with open(os.path.join(HERE, "table_rnaseq_expression.tsv"), "w",
              newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    c, a, b = SELENOP_WINDOW
    out = subprocess.run(
        ["samtools", "depth", "-a", "-Q", "1", "-r", f"{c}:{a}-{b}",
         *[f"{W}/bam/{r}.seleno.bam" for r in RUNS]],
        check=True, capture_output=True, text=True).stdout
    with open(os.path.join(HERE, "table_rnaseq_selenop_depth.tsv"), "w") as fh:
        fh.write("chrom\tpos\tdepth\n")
        for line in out.splitlines():
            f = line.split("\t")
            fh.write(f"{f[0]}\t{f[1]}\t{sum(int(x) for x in f[2:])}\n")
    for r in rows:
        print("\t".join(str(v) for v in r.values()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
