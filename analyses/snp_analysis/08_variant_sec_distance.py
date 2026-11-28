#!/usr/bin/env python3
"""Variant table computed from the protein FASTA files themselves.

Each file holds a reference protein (with U at Sec positions) and one record
per missense variant, named like 'SNP:Pro249Ala'. For every variant we report
the residue found at that position in the reference (to check the label), the
Sec positions of the reference, and the distance in residues to the nearest
Sec. No domain annotation is inferred.

Output: table4_variants_v2.tsv
"""
import csv
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "..", "..", "IEB COGRAM", "SELENOPROT DEGUS")
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
       "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
       "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
       "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
       "Sec": "U"}
NAMES = {"selenof": "Selenof", "selenon": "Selenon", "selenoo": "Selenoo",
         "selenop": "Selenop", "selenow": "Selenow"}


def read_fasta(path):
    recs, cur = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            cur = line[1:]
            recs[cur] = []
        elif cur is not None:
            recs[cur].append(line)
    return {k: "".join(v) for k, v in recs.items()}


def main():
    rows = []
    for path in sorted(glob.glob(os.path.join(SRC, "*_protein_SNP*.txt"))):
        base = os.path.basename(path)
        gene = base.split("_")[0]
        gene = NAMES.get(gene.lower(), gene)
        pop = "Maipu" if "Maipu" in base else "Bocatoma"
        recs = read_fasta(path)
        ref_key = next(k for k in recs if "REF" in k.upper())
        ref = recs[ref_key]
        sec = [i + 1 for i, c in enumerate(ref) if c == "U"]
        for key in recs:
            m = re.search(r"([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", key)
            if not m:
                continue
            aa_from, pos, aa_to = m.group(1), int(m.group(2)), m.group(3)
            ref_res = ref[pos - 1] if pos <= len(ref) else "?"
            dist = min(abs(pos - s) for s in sec) if sec else ""
            rows.append(dict(
                gene=gene, population=pop, variant=m.group(0),
                ref_length=len(ref), sec_positions=",".join(map(str, sec)),
                ref_residue_at_pos=ref_res,
                label_matches_ref="yes" if AA3[aa_from] == ref_res else "no",
                distance_to_sec=dist, aa_from=aa_from, pos=pos,
                aa_to=aa_to))
    rows.sort(key=lambda r: (r["gene"], r["population"], r["pos"]))
    out = os.path.join(HERE, "table4_variants_v2.tsv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r["gene"], r["population"], r["variant"], r["ref_length"],
              r["sec_positions"], r["ref_residue_at_pos"],
              r["label_matches_ref"], r["distance_to_sec"])
    by_pop = {}
    for r in rows:
        by_pop[r["population"]] = by_pop.get(r["population"], 0) + 1
    print(len(rows), "variants", by_pop,
          len({r["gene"] for r in rows}), "genes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
