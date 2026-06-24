#!/bin/bash

set -e

# =========================
# HISAT2 Alignment Pipeline
# =========================

RAW_DIR="../data/merged"
REF_INDEX="../reference/index/grch38_index"
OUT_DIR="../results/alignment"
LOG_DIR="../logs"

mkdir -p "$OUT_DIR"
mkdir -p "$LOG_DIR"

for FILE in "$RAW_DIR"/*.fastq.gz
do
    SAMPLE=$(basename "$FILE" .fastq.gz)

    echo "[$(date)] Aligning $SAMPLE" | tee -a "$LOG_DIR/alignment.log"

    # 1. Alignment (FASTQ → SAM)
    hisat2 \
        -x "$REF_INDEX" \
        -U "$FILE" \
        -S "$OUT_DIR/${SAMPLE}.sam" \
        2>> "$LOG_DIR/${SAMPLE}_hisat2.log"

    # 2. SAM → BAM
    samtools view -bS "$OUT_DIR/${SAMPLE}.sam" > "$OUT_DIR/${SAMPLE}.bam"

    # 3. Sorting BAM
    samtools sort "$OUT_DIR/${SAMPLE}.bam" -o "$OUT_DIR/${SAMPLE}.sorted.bam"

    # 4. Index BAM
    samtools index "$OUT_DIR/${SAMPLE}.sorted.bam"

    # 5. Cleanup (save space)
    rm "$OUT_DIR/${SAMPLE}.sam"
    rm "$OUT_DIR/${SAMPLE}.bam"

    echo "[$(date)] Done $SAMPLE" | tee -a "$LOG_DIR/alignment.log"

done

echo "ALL ALIGNMENTS COMPLETED" | tee -a "$LOG_DIR/alignment.log"
