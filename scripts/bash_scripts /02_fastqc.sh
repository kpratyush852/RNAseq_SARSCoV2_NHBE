#!/bin/bash

set -e

mkdir -p ../results/qc/fastqc
mkdir -p ../logs

for FILE in ../data/raw/*.fastq.gz
do
    BASENAME=$(basename "$FILE")

    echo "[$(date)] Running FastQC on $BASENAME" | tee -a ../logs/fastqc.log

    fastqc \
        "$FILE" \
        --outdir ../results/qc/fastqc \
        >> ../logs/fastqc.log 2>&1

done

echo "[$(date)] FastQC completed" | tee -a ../logs/fastqc.log
