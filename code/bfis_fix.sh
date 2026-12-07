#!/usr/bin/env bash
# BfIS was processed before the NM filter was added: make filtered consensus-tier pileups from kept BAMs.
set -euo pipefail
export PATH=${BIO_ENV:-/opt/mamba/envs/bio}/bin:$PATH
L=${LOD_HOME:-/home/user/lod}
cd $L/work/BfIS_25ng
REF=$L/ref/Homo_sapiens_assembly38.fasta; BEDM=$L/truth/IDT2_hg38.merged.bed
pile(){ bcftools mpileup -f $REF -R $BEDM -a AD,ADF,ADR -Q 20 -q 20 -d 100000000 -B -I -Ou $1 2>/dev/null \
  | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD]\t[%ADF]\t[%ADR]\n' | gzip -1 > $2.pile.tsv.gz; }
mk(){ samtools view -b -e "$3" -o $2.bam $1 && samtools index $2.bam; }
pile duplex.bam mol
for t in ssc ssc3 dup1 dup2; do mk $t.bam $t.f '[NM]<=2'; pile $t.f.bam $t.f; rm -f $t.f.bam*; done
mk duplex.bam mol.f '[NM]<=2'; pile mol.f.bam mol.f; rm -f mol.f.bam*
echo BFIS_FIX_DONE
