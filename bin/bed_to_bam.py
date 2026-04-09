#!/usr/bin/env python3
import sys
import pysam
from array import array

if len(sys.argv) != 4:
    print("Usage: bed_to_bam.py <input.bed> <original.bam> <output.bam>")
    sys.exit(1)

bed_file, orig_bam, out_bam = sys.argv[1:4]

inbam = pysam.AlignmentFile(orig_bam, "rb")
header = inbam.header.to_dict()  # make a plain dict header (safer for writing)
out = pysam.AlignmentFile(out_bam, "wb", header=header)

with open(bed_file, "r") as fh:
    for i, line in enumerate(fh):
        if not line.strip():
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 6:
            continue

        chrom = cols[0]
        start = int(cols[1])
        end_ = int(cols[2])
        name = cols[3] if cols[3] else f"psite_{i}"
        strand = cols[5]

        tid = inbam.get_tid(chrom)
        if tid < 0:
            continue  # contig not in header

        a = pysam.AlignedSegment()
        a.query_name = name
        a.flag = 16 if strand == "-" else 0
        a.reference_id = tid
        a.reference_start = start
        a.mapping_quality = 255
        a.cigar = ((0, 1),)  # 1M
        a.next_reference_id = -1
        a.next_reference_start = -1
        a.template_length = 0
        a.query_sequence = "N"
        a.query_qualities = array("B", [30])
        out.write(a)

out.close()
inbam.close()
