#!/usr/bin/env bash
# Usage: process_run.sh <SRR> <sample_label> <n_pairs or 0 for all>
# UMI-aware pipeline for IDT xGen (3M2S146T x2) reads: raw alignment -> UMI grouping (paired/duplex)
# -> single-strand + duplex consensus -> consensus realignment. Idempotent via .done markers.
set -euo pipefail
export PATH=${BIO_ENV:-/opt/mamba/envs/bio}/bin:$PATH
SRR=$1; S=$2; N=$3
L=${LOD_HOME:-/home/user/lod}; HERE=$(cd "$(dirname "$0")" && pwd); REF=$L/ref/Homo_sapiens_assembly38.fasta; BED=$L/truth/IDT2_hg38.pad300.bed
W=$L/work/$S; mkdir -p $W; cd $W
FG="fgbio -Xmx6g --compression 1 --async-io true"
SRA=$L/raw/$SRR/$SRR.sra; [ -e $SRA ] || SRA=https://sra-pub-run-odp.s3.amazonaws.com/sra/$SRR/$SRR
XOPT=""; [ "$N" != "0" ] && XOPT="-X $N"
log(){ echo "[$(date +%H:%M:%S)] $S $*"; }

if [ ! -e raw.done ]; then
  log "align raw"
  fastq-dump $XOPT --split-spot --stdout $SRA \
   | python3 $HERE/umi_extract.py \
   | bwa mem -t 4 -p -C -Y -K 100000000 -R "@RG\tID:$S\tSM:$S\tPL:ILLUMINA" $REF - 2>bwa.log \
   | samtools fixmate -m -u - - \
   | samtools view -u -f 2 -F 0x904 - \
   | samtools sort -@2 -m 1500M -l 1 -T tmp_raw -o raw.bam -
  samtools index raw.bam; touch raw.done
fi
if [ ! -e grouped.done ]; then
  log "group"
  samtools sort --template-coordinate -@3 -m 1500M -l 1 -T tmp_tc raw.bam \
   | $FG GroupReadsByUmi -i /dev/stdin -o grouped.bam -s paired -e 1 -m 20 -f family_sizes.txt 2>group.log
  touch grouped.done
fi
realign(){ # $1 unmapped consensus bam -> $2 mapped sorted bam
  samtools fastq -@1 $1 2>/dev/null | bwa mem -t 4 -p -Y -K 100000000 $REF - 2>/dev/null \
   | $FG ZipperBams --unmapped $1 --ref $REF --tags-to-reverse Consensus --tags-to-revcomp Consensus -s Coordinate -o $2 ; samtools index $2; }
if [ ! -e ssc.done ]; then
  log "single-strand consensus"
  $FG CallMolecularConsensusReads -i grouped.bam -o ssc.u.bam -M 1 --threads 4 2>ssc.log
  realign ssc.u.bam ssc.bam; rm -f ssc.u.bam; touch ssc.done
fi
if [ ! -e duplex.done ]; then
  log "duplex consensus"
  $FG CallDuplexConsensusReads -i grouped.bam -o duplex.u.bam -M 1 1 0 --threads 4 2>duplex.log
  realign duplex.u.bam duplex.bam; rm -f duplex.u.bam; touch duplex.done
fi
if [ ! -e post.done ]; then
  log "pileups + molecule table"
  REFF=$REF; BEDM=$L/truth/IDT2_hg38.merged.bed
  pile(){ bcftools mpileup -f $REFF -R $BEDM -a AD,ADF,ADR -Q 20 -q 20 -d 100000000 -B -I -Ou $1 2>/dev/null \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD]\t[%ADF]\t[%ADR]\n' | gzip -1 > $2.pile.tsv.gz; }
  # tier BAM + filter expression; NM<=2 removes spike-in internal-standard (IS) molecules, which carry
  # engineered dinucleotide changes every ~50 bp (IS reads typically NM 4-6)
  mk(){ samtools view -b -e "$3" -o $2.bam $1 && samtools index $2.bam; }
  mk ssc.bam ssc3 '[cD]>=3'
  mk duplex.bam dup1 '[aD]>=1 && [bD]>=1'
  mk duplex.bam dup2 '[aD]>=2 && [bD]>=2'
  pile dup1.bam dup1 & pile duplex.bam mol &
  mk raw.bam raw.f '[NM]<=2' & mk ssc.bam ssc.f '[NM]<=2' & wait
  mk ssc3.bam ssc3.f '[NM]<=2'; mk duplex.bam mol.f '[NM]<=2'; mk dup1.bam dup1.f '[NM]<=2'; mk dup2.bam dup2.f '[NM]<=2'
  pile raw.f.bam raw.f & pile ssc.f.bam ssc.f & pile ssc3.f.bam ssc3.f & pile mol.f.bam mol.f & wait
  pile dup1.f.bam dup1.f & pile dup2.f.bam dup2.f & wait
  rm -f raw.f.bam* ssc.f.bam* ssc3.f.bam* mol.f.bam* dup1.f.bam* dup2.f.bam*
  # per-molecule strand family sizes (read1 only, primary) for saturation modelling
  samtools view -f 64 -F 0x904 grouped.bam | awk -F'\t' '{for(i=12;i<=NF;i++) if($i~/^MI:Z:/){print substr($i,6)}}' \
    | sed 's#/# #' | sort -S 2G -k1,1 -k2,2 | uniq -c | awk '{print $2"\t"$3"\t"$1}' | gzip -1 > mol_strand_counts.tsv.gz
  samtools flagstat raw.bam > raw.flagstat
  samtools view -c -L $L/truth/IDT2_hg38.merged.bed -f 64 raw.bam > raw.ontarget_r1.txt
  touch post.done
fi
log "done"
