#!/usr/bin/env python3
"""SECIS search with Infernal cmsearch and the five Rfam SECIS models
(RF00031, RF01988-RF01991); the best hit per locus (lowest E-value) is kept.

For each gene in analyses/integrate/table2_catalog_v2.tsv, and for the
Sec-labelled predictions that overlap no annotated selenoprotein gene, we take
the 5 kb downstream of the 3' end of the Selenoprofiles prediction, oriented on
the gene strand, and search it with cmsearch (--toponly). The Cys homologs
(Gpx5-8) and the machinery genes act as internal negative controls.

Output: table_s3_secis_cmsearch.tsv (best hit per locus).
Requires cmsearch (Infernal 1.1.5, conda env 'selenoproteoma').
"""
import csv
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
GENOME = os.path.join(ROOT, "..", "DEGUS GENOME 2.0",
                      "assembly_final.sorted.headerRenamed.chrAssigned."
                      "contamFiltered.fasta")
# Rfam SECIS models and their gathering thresholds (bits)
MODELS = {"RF00031": 35.0, "RF01988": 70.0, "RF01989": 63.0,
          "RF01990": 38.0, "RF01991": 50.0}
CMSEARCH = os.path.expanduser("~/miniforge3/envs/selenoproteoma/bin/cmsearch")
FLANK = 5000

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def load_fai(path):
    fai = {}
    for line in open(path + ".fai"):
        name, length, offset, lb, lbytes = line.split("\t")[:5]
        fai[name] = (int(length), int(offset), int(lb), int(lbytes))
    return fai


def fetch(fh, fai, chrom, start, end):
    """1-based inclusive coordinates."""
    length, offset, lb, lbytes = fai[chrom]
    start, end = max(1, start), min(length, end)
    out = []
    pos = start - 1
    while pos < end:
        line_i, col = divmod(pos, lb)
        fh.seek(offset + line_i * lbytes + col)
        take = min(lb - col, end - pos)
        out.append(fh.read(take).decode())
        pos += take
    return "".join(out).upper()


def loci():
    rows = list(csv.DictReader(open(os.path.join(
        ROOT, "analyses", "integrate", "table2_catalog_v2.tsv")),
        delimiter="\t"))
    for r in rows:
        yield r["gene"], r["prediction"], r["label"], r["chrom"], \
            int(r["start"]), int(r["end"]), r["strand"], int(r["n_exons"])
    for r in csv.DictReader(open(os.path.join(
            ROOT, "analyses", "integrate", "table_s1_all_predictions.tsv")),
            delimiter="\t"):
        if r["label"] == "selenocysteine" and not r["assigned_gene"]:
            yield "unassigned", r["prediction"], r["label"], r["chrom"], \
                int(r["start"]), int(r["end"]), r["strand"], \
                int(r["n_exons"])


def main():
    fai = load_fai(GENOME)
    records = []
    with open(GENOME, "rb") as fh, tempfile.TemporaryDirectory() as tmp:
        fasta = os.path.join(tmp, "down.fa")
        with open(fasta, "w") as out:
            for gene, pred, label, chrom, s, e, strand, nex in loci():
                if strand == "+":
                    seq = fetch(fh, fai, chrom, e + 1, e + FLANK)
                else:
                    seq = fetch(fh, fai, chrom, s - FLANK, s - 1)
                    seq = seq.translate(COMP)[::-1]
                key = f"{gene}|{pred}"
                records.append(dict(gene=gene, prediction=pred, label=label,
                                    chrom=chrom, strand=strand, n_exons=nex))
                out.write(f">{key}\n{seq}\n")
        best = {}
        for acc, ga in MODELS.items():
            tbl = os.path.join(tmp, acc + ".tbl")
            subprocess.run([CMSEARCH, "--toponly", "--cpu", "4", "-E", "10",
                            "--tblout", tbl,
                            os.path.join(HERE, "rfam", acc + ".cm"), fasta],
                           check=True, stdout=subprocess.DEVNULL)
            for line in open(tbl):
                if line.startswith("#"):
                    continue
                f = line.split()
                key, sfrom, score, evalue = f[0], int(f[7]), \
                    float(f[14]), float(f[15])
                # rank by E-value so models with different bit scales compare
                if key not in best or evalue < best[key][3]:
                    best[key] = (sfrom, acc, score, evalue, score >= ga)

    cols = ["gene", "prediction", "label", "chrom", "strand", "n_exons",
            "secis_dist_nt", "model", "score_bits", "evalue", "passes_GA"]
    path = os.path.join(HERE, "table_s3_secis_cmsearch.tsv")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in records:
            h = best.get(f"{r['gene']}|{r['prediction']}")
            row = [r[c] for c in cols[:6]]
            if h:
                row += [h[0], h[1], h[2], f"{h[3]:.2g}",
                        "yes" if h[4] else "no"]
            else:
                row += ["", "", "", "", "no"]
            w.writerow(row)
            print("\t".join(str(x) for x in row))
    return 0


if __name__ == "__main__":
    sys.exit(main())
