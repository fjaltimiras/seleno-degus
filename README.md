# Selenoprotein genes of *Octodon degus* (OctDeg2.0)

Code, result tables and manuscript for the preprint

> Altimiras F, Travisany D, Pavez L, García JA (2026). The selenoprotein genes of the degu (*Octodon degus*) in the chromosome-scale OctDeg2.0 assembly. bioRxiv (in preparation).

Correspondence: Francisco Altimiras, Universidad de Las Américas (faltimiras@udla.cl).

## Main results

- **22 Sec-encoding genes** on 13 chromosomes. *Gpx5*–*8* encode Cys. *Selenos* was found but its Sec codon could not be resolved, and *Sephs2* was not searched.
- ***Gpx6* has a Cys codon (TGT)** and no SECIS, as in mouse and rat. Five brain RNA-seq reads cover the codon, and all read TGT.
- **SECIS** (Infernal + Rfam): 15 of the 22 Sec genes have a hit with E ≤ 1e-3. None of the 6 Cys homologs and machinery genes has one.
- **tRNA[Ser]Sec**: one gene, at chr2:29,337,122–29,337,207 (−), with E = 4.9e-20.
- **13 Sec-labelled hits lie outside annotated genes.** Twelve are single-exon and 9 carry a SECIS, so they are probably processed retrocopies. Five of them are transcribed in the brain.
- ***Selenop***: the open reading frame continues 14 codons past the prediction. It has five in-frame UGA codons, four of them in the last 15 codons, and brain reads cover the whole region.
- **Variants**: 21 missense variants in 11 genes in one Maipú and one Bocatoma degu; none changes a Sec residue. SELENOP Pro249Ala (Maipú) also appears in 3 of the 7 brain RNA-seq libraries.

## Input data (not included; download from NCBI)

| Data | Accession |
|---|---|
| OctDeg2.0 assembly | GCA_062070571.1 (chromosomes CM205853.1–CM205882.1), BioProject PRJNA1393203 |
| Brain RNA-seq, 7 SOLiD libraries (Altimiras et al. 2017) | BioProject PRJNA326273, SRR6324452–SRR6324458 |
| Rfam SECIS models | RF00031, RF01988–RF01991 (copies in `analyses/secis/rfam/`) |
| tRNA-Sec covariance model | SecMarker (Santesmasses et al. 2017) |

The Maipú/Bocatoma protein sequences come from the Institute of Ecology and Biodiversity (IEB), Universidad de Chile, and are not distributed here. `analyses/snp_analysis/table4_variants_v2.tsv` lists the variants.

## Pipeline

| Step | Script | Output |
|---|---|---|
| Environment (conda, macOS ARM64) | `analyses/setup/00_install_environment.sh` | conda env `selenoproteoma` |
| Gene prediction | `analyses/selenoprofiles/02_run_selenoprofiles.sh` (Selenoprofiles 4.4.9, `-dont_genewise`) | GFF/p2g per prediction |
| Assign predictions to annotated genes | `analyses/integrate/06_reconcile_catalog.py` | `table2_catalog_v2.tsv`, `table_s1_all_predictions.tsv` |
| SECIS search | `analyses/secis/07_cmsearch_secis.py` (Infernal 1.1.5) | `table_s3_secis_cmsearch.tsv` |
| tRNA-Sec | `cmsearch --tblout … -E 0.01 tRNAsec_db.cm genome.fasta` | `analyses/secmarker/` |
| Variants vs Sec positions | `analyses/snp_analysis/08_variant_sec_distance.py` | `table4_variants_v2.tsv` |
| RNA-seq loci | `analyses/rnaseq/09a_make_loci.py` | `cds_exons.tsv`, `regions.bed` |
| RNA-seq alignment and calling | `analyses/rnaseq/09_align_call.sh align SRR…` / `call` (Bowtie 1.1.2 colour space, SAMtools/BCFtools 1.25) | BAM, VCF (not included) |
| Coding SNVs | `analyses/rnaseq/10_annotate_variants.py` | `table_rnaseq_variants.tsv` |
| Expression and *Selenop* depth | `analyses/rnaseq/11_expression.py` | `table_rnaseq_expression.tsv`, `table_rnaseq_selenop_depth.tsv` |
| IEB variants in RNA-seq | `analyses/rnaseq/12_ieb_variants_in_rnaseq.py` | `table_rnaseq_ieb_variants.tsv` |
| Figures 1–4 | `figures/make_preprint_figures.py` (Matplotlib) | `manuscript/figures/` |

Selenoprofiles 4.4.9 needs several fixes to run on macOS ARM64: blast-legacy with `formatdb`, gawk, a sorted `fastaindex` wrapper, a genome path without spaces, and `-dont_genewise`. The comments in `00_install_environment.sh` and `02_run_selenoprofiles.sh` describe them. Bowtie 1.1.2 is the last release that supports colour space. It runs in an osx-64 conda environment (`bowtie-cs`) under Rosetta.

## Manuscript

`manuscript/main.tex` compiles with `tectonic main.tex`. Supplementary Tables S1–S6 are in `manuscript/supplementary/`.
