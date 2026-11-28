#!/usr/bin/env bash
# Align SOLiD 5500xl brain RNA-seq (PRJNA326273; Altimiras et al. 2017) in colour
# space to the full OctDeg2.0 assembly and call variants in selenoprotein loci.
#
# Usage: 09_align_call.sh align SRRxxxx [SRRyyyy ...]   # one BAM per run
#        09_align_call.sh call                          # joint calling, all BAMs
#
# Only the F3 read (75 colours) is used, as single end. bowtie 1.1.2 is the last
# release with colour-space support (conda env 'bowtie-cs', osx-64 under Rosetta).
# Reads must map uniquely (-m 1) to the whole genome, so reads from retrocopies
# and paralogs are not piled onto the parent gene.
set -euo pipefail

W="$HOME/seleno_analysis/rnaseq"
GENOME="$HOME/seleno_analysis/odegus_genome.fasta"
INDEX="$W/index/odegus_cs"
HERE="$(cd "$(dirname "$0")" && pwd)"
REGIONS="$HERE/regions.bed"
THREADS=8
source "$HOME/miniforge3/etc/profile.d/conda.sh"

align() {
  local run=$1
  local fq="$W/fastq/${run}_1.fastq.gz"
  mkdir -p "$W/bam"
  conda activate bowtie-cs
  # -n 2 -l 28: up to 2 colour mismatches in the 28-colour seed
  # --best --strata -m 1: keep reads with a single best alignment
  # drop reads with > 6 uncalled colours ('.'); the first ~1-2 M reads of each
  # run are almost all uncalled and never align
  gzip -dc "$fq" \
    | awk 'NR%4==1{h=$0} NR%4==2{s=$0} NR%4==3{p=$0}
           NR%4==0{n=gsub(/\./,".",s); if(n<=6) print h"\n"s"\n"p"\n"$0}' \
    | bowtie -C -q -p "$THREADS" -n 2 -l 28 -e 120 \
      --best --strata -m 1 --sam --sam-RG "ID:$run" --sam-RG "SM:$run" \
      "$INDEX" - 2> "$W/bam/$run.bowtie.log" \
    | { conda activate degu-rnaseq
        samtools sort -@ 4 -m 1G -o "$W/bam/$run.genome.bam" -; }
  conda activate degu-rnaseq
  samtools index "$W/bam/$run.genome.bam"
  samtools view -b -L "$REGIONS" -o "$W/bam/$run.seleno.bam" \
      "$W/bam/$run.genome.bam"
  samtools index "$W/bam/$run.seleno.bam"
  samtools idxstats "$W/bam/$run.genome.bam" \
      | awk '{m+=$3} END{print m}' > "$W/bam/$run.mapped"
  cat "$W/bam/$run.bowtie.log"
}

call() {
  conda activate degu-rnaseq
  mkdir -p "$W/vcf"
  ls "$W"/bam/*.seleno.bam > "$W/vcf/bams.txt"
  bcftools mpileup -f "$GENOME" -R "$REGIONS" -b "$W/vcf/bams.txt" \
      -q 1 -Q 20 -d 10000 -a FORMAT/AD,FORMAT/DP -Ou \
    | bcftools call -m -v -Ou \
    | bcftools view -i 'QUAL>=30' -Oz -o "$W/vcf/seleno.raw.vcf.gz"
  bcftools index -f "$W/vcf/seleno.raw.vcf.gz"
  # per-locus read counts for expression
  for b in "$W"/bam/*.seleno.bam; do
    run=$(basename "$b" .seleno.bam)
    while read -r c s e name; do
      n=$(samtools view -c -q 1 "$b" "$c:$((s+1))-$e")
      printf "%s\t%s\t%s\n" "$run" "$name" "$n"
    done < "$REGIONS"
  done > "$W/vcf/locus_counts.tsv"
}

cmd=${1:?align|call}; shift
case "$cmd" in
  align) for r in "$@"; do align "$r"; done ;;
  call)  call ;;
  *) echo "unknown command $cmd" >&2; exit 1 ;;
esac
