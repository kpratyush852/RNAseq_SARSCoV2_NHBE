#!/bin/bash

# Exit if a command fails
set -e

mkdir -p ../data/raw
mkdir -p ../logs

# Move to raw directory
cd ../data/raw || exit

SRRS=(
SRR11412215 SRR11412216 SRR11412217 SRR11412218 SRR11412219 SRR11412220 SRR114122221 SRR11412222 SRR11412223 SRR11412224 SRR11412225 SRR11412226 SRR11412227 SRR11412228 SRR11412229 SRR11412230 SRR11412231 SRR11412232 SRR11412233 SRR11412234 SRR11412235 SRR11412236 SRR11412237 SRR11412238
)

for SRR in "${SRRS[@]}"
do
    echo "[$(date)] Downloading $SRR ..." | tee -a ../../logs/download.log

    # Download SRA file
    prefetch "$SRR" --output-directory "$(pwd)" \
        > "../../logs/${SRR}_prefetch.log" 2>&1

    echo "[$(date)] Converting $SRR to FASTQ ..." | tee -a ../../logs/download.log

    # Convert SRA to FASTQ
    fasterq-dump "$SRR" --outdir "$(pwd)" \
        > "../../logs/${SRR}_fastq.log" 2>&1

    echo "[$(date)] Compressing $SRR FASTQ ..." | tee -a ../../logs/download.log

    # Compress FASTQ (single-end dataset)
    gzip -f "${SRR}.fastq"

    echo "[$(date)] $SRR done" | tee -a ../../logs/download.log
done

echo "ALL DOWNLOADS COMPLETE on $(date)" | tee -a ../../logs/download.log
