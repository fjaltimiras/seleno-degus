#!/usr/bin/env python3
"""Look up the Maipu/Bocatoma (IEB) missense variants in the brain RNA-seq.

The IEB protein sequences are numbered from their own reference, which can
start or end at a different codon than the Selenoprofiles CDS. Each variant is
moved onto the CDS by aligning the Sec residues (the last Sec; for SELENOP the
first), and kept only if the reference residue then matches the variant label.
Reads supporting each base at the three codon positions are counted per run
with bcftools mpileup (MAPQ >= 1, base quality >= 20).

Input : ../snp_analysis/table4_variants_v2.tsv, cds_exons.tsv,
        ~/seleno_analysis/rnaseq/bam/*.seleno.bam
Output: table_rnaseq_ieb_variants.tsv
Requires bcftools on PATH (conda env 'degu-rnaseq').
"""
import csv
import importlib.util
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "ann", os.path.join(HERE, "10_annotate_variants.py"))
ann = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ann)
RUNS = {"SRR6324455": "gb1", "SRR6324454": "gb2", "SRR6324453": "gb3",
        "SRR6324452": "pb1", "SRR6324458": "pb2", "SRR6324457": "pb3",
        "SRR6324456": "pb4"}


def build_cds():
    fai = ann.load_fai()
    loci = {}
    for r in csv.DictReader(open(os.path.join(HERE, "cds_exons.tsv")),
                            delimiter="\t"):
        loci.setdefault(r["locus"], []).append(
            (r["chrom"], int(r["start"]), int(r["end"]), r["strand"]))
    cds = {}
    with open(ann.GENOME, "rb") as fh:
        for n, ex in loci.items():
            st, seq, pos = ex[0][3], "", []
            for c, s, e, _ in sorted(ex, key=lambda x: x[1]):
                seq += ann.fetch(fh, fai, c, s, e)
                pos += list(range(s, e + 1))
            if st == "-":
                seq, pos = seq.translate(ann.COMP)[::-1], pos[::-1]
            prot = "".join(ann.CODE.get(seq[i:i + 3], "X")
                           for i in range(0, len(seq) - 2, 3))
            cds[n] = (ex[0][0], st, seq, prot, pos)
    return cds


def pileup(chrom, positions):
    bams = [f"{ann.W}/bam/{r}.seleno.bam" for r in RUNS]
    out = subprocess.run(
        ["bcftools", "mpileup", "-f", ann.GENOME, "-q", "1", "-Q", "20",
         "-d", "10000", "-a", "FORMAT/AD", "-r",
         f"{chrom}:{min(positions)}-{max(positions)}", *bams, "-Ou"],
        check=True, capture_output=True)
    q = subprocess.run(
        ["bcftools", "query", "-f", "%POS\t%REF\t%ALT[\t%AD]\n"],
        input=out.stdout, check=True, capture_output=True).stdout.decode()
    res = {}
    for line in q.splitlines():
        f = line.split("\t")
        p, alts = int(f[0]), [a for a in f[2].split(",")]
        res[p] = (f[1], alts, [[int(x) for x in ad.split(",")]
                               for ad in f[3:]])
    return res


def main():
    cds = build_cds()
    rows = []
    for v in csv.DictReader(open(os.path.join(
            HERE, "..", "snp_analysis", "table4_variants_v2.tsv")),
            delimiter="\t"):
        chrom, st, seq, prot, pos = cds[v["gene"]]
        our_sec = [i + 1 for i, a in enumerate(prot) if a == "U"]
        off = 0
        if v["sec_positions"] and our_sec:
            ieb = [int(x) for x in v["sec_positions"].split(",")]
            off = (our_sec[0] - ieb[0] if v["gene"] == "Selenop"
                   else max(our_sec) - ieb[-1])
        q = int(v["pos"]) + off
        ref_ok = (0 < q <= len(prot) and
                  ann.AA3.get(prot[q - 1]) == v["aa_from"])
        row = dict(gene=v["gene"], population=v["population"],
                   variant_ieb=v["variant"],
                   variant_cds=f"{v['aa_from']}{q}{v['aa_to']}",
                   ref_matches=ref_ok, chrom=chrom, codon="", **{
                       RUNS[r]: "" for r in RUNS})
        if ref_ok:
            gp = pos[(q - 1) * 3:(q - 1) * 3 + 3]
            row["codon"] = ",".join(map(str, gp))
            pile = pileup(chrom, gp)
            # per run: reads with a non-reference base at any codon position,
            # out of the deepest position
            for k, r in enumerate(RUNS):
                depth, alt = 0, 0
                for p in gp:
                    if p not in pile:
                        continue
                    ad = pile[p][2][k]
                    depth = max(depth, sum(ad))
                    alt = max(alt, sum(ad[1:]))
                row[RUNS[r]] = f"{alt}/{depth}"
        rows.append(row)
    with open(os.path.join(HERE, "table_rnaseq_ieb_variants.tsv"), "w",
              newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print("\t".join(str(x) for x in r.values()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
