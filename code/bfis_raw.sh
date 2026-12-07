#!/usr/bin/env bash
# Waits for run_all.sh, then re-aligns BfIS (first 40M pairs) to produce the NM-filtered raw-tier pileup.
set -euo pipefail
export PATH=/opt/mamba/envs/bio/bin:$PATH
until grep -q ALLDONE /home/user/lod/logs/run_all.log; do sleep 60; done
L=/home/user/lod; REF=$L/ref/Homo_sapiens_assembly38.fasta; BEDM=$L/truth/IDT2_hg38.merged.bed
cd $L/work/BfIS_25ng
fastq-dump -X 40000000 --split-spot --stdout https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR13208862/SRR13208862 \
 | python3 $L/scripts/umi_extract.py \
 | bwa mem -t 4 -p -C -Y -K 100000000 $REF - 2>bwa2.log \
 | samtools fixmate -m -u - - | samtools view -u -f 2 -F 0x904 -e '[NM]<=2' - \
 | samtools sort -@2 -m 1500M -l 1 -T tmp_raw2 -o raw.f.bam -
samtools index raw.f.bam
bcftools mpileup -f $REF -R $BEDM -a AD,ADF,ADR -Q 20 -q 20 -d 100000000 -B -I -Ou raw.f.bam 2>/dev/null \
 | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD]\t[%ADF]\t[%ADR]\n' | gzip -1 > raw.f.pile.tsv.gz
rm -f raw.f.bam raw.f.bam.bai
echo BFIS_RAW_DONE
