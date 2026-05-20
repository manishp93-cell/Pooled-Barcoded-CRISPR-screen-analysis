#!/bin/bash

gunzip *.fastq.gz

# Fastq into txt
for file in *.fastq; do
sed -n '/^@/{n;p;}' "$file" > ${file/%.fastq/.txt};
done

# extract gRNA using gRNa list a s reference
grep -o -n -i -f gRNA_pattern.txt *_R1_001.txt > gRNA.txt

# extract sequence of barcode
grep -o -n -P "ATGGCGGTAATACGGTTATCCACGC.{0,20}" *_R2_001.txt > barcode.txt
cat barcode.txt | cut -d':' -f2 | cut -c 26-45 > barcode_cut.txt


gzip *.fastq