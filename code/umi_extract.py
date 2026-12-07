#!/usr/bin/env python3
"""Interleaved FASTQ (fastq-dump --split-spot) -> interleaved FASTQ for `bwa mem -p -C`.
Read structure 3M2S146T on both reads: UMI = first 3 bases, skip 2, keep the rest.
Writes RX:Z:<umi1>-<umi2> and QX:Z:<q1> <q2> in the comment so bwa copies it into the SAM record."""
import sys
inp, out = sys.stdin.buffer, sys.stdout.buffer
while True:
    r = [inp.readline() for _ in range(8)]
    if not r[0]: break
    n = r[0].split()[0][1:]
    s1, q1, s2, q2 = r[1].rstrip(), r[3].rstrip(), r[5].rstrip(), r[7].rstrip()
    tag = b"RX:Z:" + s1[:3] + b"-" + s2[:3]
    out.write(b"@%s\t%s\n%s\n+\n%s\n@%s\t%s\n%s\n+\n%s\n" % (n, tag, s1[5:], q1[5:], n, tag, s2[5:], q2[5:]))
