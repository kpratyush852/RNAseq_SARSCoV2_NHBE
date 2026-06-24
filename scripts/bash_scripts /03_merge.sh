#!/bin/bash

set -e

RAW="../data/raw"
OUT="../data/merged"
LOG="../logs"

mkdir -p "$OUT"

# Function to merge SRRs
merge_sample () {

    SAMPLE=$1
    shift
    SRRS=$@

    echo "Merging $SAMPLE"

    OUTFILE="$OUT/${SAMPLE}.fastq.gz"

    # clean previous
    rm -f "$OUTFILE"

    for SRR in $SRRS
    do
        cat "$RAW/${SRR}.fastq.gz" >> "$OUTFILE"
    done

    echo "Done: $SAMPLE"
}

# Control group
merge_sample NHBE_Mock_1 SRR11412215 SRR11412216 SRR11412217 SRR11412218
merge_sample NHBE_Mock_2 SRR11412219 SRR11412220 SRR11412221 SRR11412222
merge_sample NHBE_Mock_3 SRR11412223 SRR11412224 SRR11412225 SRR11412226

# Infected group
merge_sample CoV_1 SRR11412227 SRR11412228 SRR11412229 SRR11412230
merge_sample CoV_2 SRR11412231 SRR11412232 SRR11412233 SRR11412234
merge_sample CoV_3 SRR11412235 SRR11412236 SRR11412237 SRR11412238
