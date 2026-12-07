#!/usr/bin/env bash
# Drive all five ST04 LIB1 runs through process_run.sh, then free disk.
set -uo pipefail
export PATH=${BIO_ENV:-/opt/mamba/envs/bio}/bin:$PATH
N=${N:-40000000}
L=${LOD_HOME:-/home/user/lod}; HERE=$(cd "$(dirname "$0")" && pwd)
while read SRR S; do
  W=$L/work/$S
  if [ -e $W/post.done ]; then echo "skip $S"; continue; fi
  $HERE/process_run.sh $SRR $S $N || { echo "FAILED $S"; exit 1; }
  if [ "$S" = "EfIS_25ng" ] && [ ! -e $W/subsample.done ]; then
    cd $W
    for f in 0.05 0.1 0.25 0.5; do
      samtools view -u -s 7$f raw.bam | samtools sort --template-coordinate -@3 -m 1500M -l 1 -T tmp_s -O bam - \
       | fgbio -Xmx6g GroupReadsByUmi -i /dev/stdin -o /dev/stdout -s paired -e 1 -m 20 2>/dev/null \
       | samtools view -f 64 -F 0x904 - | awk -F'\t' '{for(i=12;i<=NF;i++) if($i~/^MI:Z:/){print substr($i,6)}}' \
       | sed 's#/# #' | sort -S 2G -k1,1 -k2,2 | uniq -c | awk '{print $2"\t"$3"\t"$1}' | gzip -1 > sub_$f.mol.tsv.gz
    done
    touch subsample.done; cd $L
  fi
  rm -f $W/raw.bam $W/raw.bam.bai $W/grouped.bam
done <<RUNS
SRR13208862 BfIS_25ng
SRR13208828 DfIS_25ng
SRR13208792 EfIS_10ng
SRR13208858 EfIS_25ng
SRR13208854 EfIS_50ng
RUNS
echo ALLDONE
