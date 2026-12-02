#!/usr/bin/env python3
import argparse
import statistics
import pysam
from collections import namedtuple

PARSER = argparse.ArgumentParser(description="Count total, mapped and properly paired reads of a BAM file, "
                                             "and report the median read length and insert size")
PARSER.add_argument("bam_file", help="BAM file to read")
PARSER.add_argument("stats_file", help="file to write the statistics to")
ARGS = PARSER.parse_args()
bam_file = ARGS.bam_file
stats_file = ARGS.stats_file

Stats = namedtuple("Stats", ["total_reads", "mapped_reads", "properly_paired_reads", "insert_size", "read_length"])

bam = pysam.AlignmentFile(bam_file, mode="rb")
total_reads = 0
mapped_reads = 0
properly_paired_reads = 0
read_lengths = []
insert_sizes = []
for read in bam:
    # A single read is represented by a single primary alignment (which may be unaligned),
    # and multiple Supplementary alignments (i.e. 2nd, 3rd etc parts of chimeric alignments)
    # and/or secondary alignments (i.e. alternative alignment). So to cound reads, we only
    # count primary alignments.
    if read.is_supplementary or read.is_secondary:
        continue
    total_reads += 1
    read_lengths.append(read.query_length)
    if not read.is_unmapped:
        mapped_reads += 1
    if read.is_proper_pair:
        properly_paired_reads += 1
        insert_sizes.append(abs(read.isize))

stats = Stats(total_reads, mapped_reads, properly_paired_reads,
              int(statistics.median(insert_sizes)) if len(insert_sizes) > 0 else float('nan'),
              int(statistics.median(read_lengths)) if len(read_lengths) > 0 else float('nan'))

# Write results to file
with open(stats_file, "w+") as f:
    for field, value in stats._asdict().items():
        print(f"{field}\t{value}", file=f)
