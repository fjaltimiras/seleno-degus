#!/usr/bin/env python3
"""Annotate RNA-seq SNVs in selenoprotein coding sequences.

Input : ~/seleno_analysis/rnaseq/vcf/seleno.raw.vcf.gz (bcftools, multi-sample)
        cds_exons.tsv (Selenoprofiles CDS exons per locus)
Output: table_rnaseq_variants.tsv   one row per SNV in a CDS
        table_rnaseq_cds_check.tsv  reference CDS translation per locus

Genotypes are counted only where a sample has DP >= MIN_DP. A variant is
retained in the 'pass' set when it is called in >= MIN_CARRIERS samples, or in
one sample with >= MIN_ALT_READS alternative reads.
"""
import csv
import gzip
import os
import sys

W = os.path.expanduser("~/seleno_analysis/rnaseq")
GENOME = os.path.expanduser("~/seleno_analysis/odegus_genome.fasta")
HERE = os.path.dirname(os.path.abspath(__file__))
MIN_DP, MIN_CARRIERS, MIN_ALT_READS = 8, 2, 5

CODE = {}
_b = "TCAG"
_aa = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
for i, a in enumerate(_b):
    for j, b in enumerate(_b):
        for k, c in enumerate(_b):
            CODE[a + b + c] = _aa[16 * i + 4 * j + k]
CODE["TGA"] = "U"  # selenocysteine in these genes; only internal TGAs
COMP = str.maketrans("ACGT", "TGCA")
AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
       "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
       "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
       "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
       "U": "Sec", "*": "Ter"}


def load_fai():
    fai = {}
    for line in open(GENOME + ".fai"):
        f = line.split("\t")
        fai[f[0]] = tuple(int(x) for x in f[1:5])
    return fai


def fetch(fh, fai, chrom, start, end):
    length, offset, lb, lbytes = fai[chrom]
    out, pos = [], start - 1
    while pos < end:
        li, col = divmod(pos, lb)
        fh.seek(offset + li * lbytes + col)
        take = min(lb - col, end - pos)
        out.append(fh.read(take).decode())
        pos += take
    return "".join(out).upper()


def main():
    fai = load_fai()
    loci = {}
    for r in csv.DictReader(open(os.path.join(HERE, "cds_exons.tsv")),
                            delimiter="\t"):
        loci.setdefault(r["locus"], []).append(
            (r["chrom"], int(r["start"]), int(r["end"]), r["strand"]))

    # build CDS: list of genomic positions in transcript order
    cds = {}
    with open(GENOME, "rb") as fh, open(os.path.join(
            HERE, "table_rnaseq_cds_check.tsv"), "w") as out:
        out.write("locus\tcds_len\tframe_ok\tsec_positions\tprotein\n")
        for name, exons in loci.items():
            strand = exons[0][3]
            pos, seq = [], ""
            for c, s, e, _ in sorted(exons, key=lambda x: x[1]):
                seq += fetch(fh, fai, c, s, e)
                pos += list(range(s, e + 1))
            if strand == "-":
                seq = seq.translate(COMP)[::-1]
                pos = pos[::-1]
            prot = "".join(CODE.get(seq[i:i + 3], "X")
                           for i in range(0, len(seq) - 2, 3))
            sec = [i + 1 for i, a in enumerate(prot[:-1]) if a == "U"]
            cds[name] = dict(chrom=exons[0][0], strand=strand, seq=seq,
                             pos=pos, idx={p: i for i, p in enumerate(pos)},
                             sec=sec)
            out.write(f"{name}\t{len(seq)}\t{len(seq) % 3 == 0}\t"
                      f"{','.join(map(str, sec))}\t{prot}\n")

    rows = []
    samples = []
    with gzip.open(os.path.join(W, "vcf", "seleno.raw.vcf.gz"), "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]
                continue
            chrom, p, ref, alts = f[0], int(f[1]), f[3], f[4].split(",")
            if len(ref) != 1 or any(len(a) != 1 for a in alts):
                continue  # SNVs only
            alt = alts[0]
            fmt = f[8].split(":")
            gts = []
            for s in f[9:]:
                d = dict(zip(fmt, s.split(":")))
                dp = int(d.get("DP", "0") or 0)
                ad = [int(x) for x in d.get("AD", "0,0").split(",")
                      if x != "."] or [0, 0]
                gt = d.get("GT", "./.")
                gts.append((gt, dp, ad))
            for name, c in cds.items():
                if c["chrom"] != chrom or p not in c["idx"]:
                    continue
                i = c["idx"][p]
                codon_start = i - i % 3
                codon = c["seq"][codon_start:codon_start + 3]
                b = alt if c["strand"] == "+" else alt.translate(COMP)
                mut = list(codon)
                mut[i % 3] = b
                mut = "".join(mut)
                aa_ref, aa_alt = CODE.get(codon, "X"), CODE.get(mut, "X")
                aapos = codon_start // 3 + 1
                carriers = [(s, g) for s, g in zip(samples, gts)
                            if g[1] >= MIN_DP and g[0] not in
                            ("0/0", "./.", "0|0")]
                covered = sum(1 for g in gts if g[1] >= MIN_DP)
                alt_reads = sum(g[2][1] if len(g[2]) > 1 else 0
                                for g in gts)
                alleles = sum(2 for g in gts if g[1] >= MIN_DP)
                alt_alleles = sum(g[0].replace("|", "/").split("/").count("1")
                                  for g in gts if g[1] >= MIN_DP)
                keep = (len(carriers) >= MIN_CARRIERS or
                        any(g[2][1] >= MIN_ALT_READS for _, g in carriers
                            if len(g[2]) > 1))
                rows.append(dict(
                    locus=name, chrom=chrom, pos=p, ref=ref, alt=alt,
                    qual=f[5],
                    effect="synonymous" if aa_ref == aa_alt else "missense"
                    if aa_alt not in "*" else "nonsense",
                    aa_change=f"{AA3.get(aa_ref, aa_ref)}{aapos}"
                              f"{AA3.get(aa_alt, aa_alt)}",
                    dist_to_sec=min((abs(aapos - s) for s in c["sec"]),
                                    default=""),
                    samples_covered=covered, carriers=len(carriers),
                    carrier_ids=",".join(s for s, _ in carriers),
                    alt_allele_freq=f"{alt_alleles / alleles:.2f}"
                    if alleles else "",
                    alt_reads=alt_reads, passes=keep))
    if not rows:
        print("no coding SNVs")
        return 0
    with open(os.path.join(HERE, "table_rnaseq_variants.tsv"), "w",
              newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print("\t".join(str(r[k]) for k in (
            "locus", "aa_change", "effect", "dist_to_sec", "carriers",
            "samples_covered", "alt_allele_freq", "passes")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
