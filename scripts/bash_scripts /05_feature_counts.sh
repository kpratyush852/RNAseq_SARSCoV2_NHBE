#!/bin/bash

set -e

BAM_DIR="../results/alignment"
OUT_DIR="../results/counts"
LOG_DIR="../logs"
GTF="../reference/annotation/gencode.v50.basic.annotation.gtf"

mkdir -p "$OUT_DIR"

echo "Starting featureCounts..."

featureCounts \
    -T 4 \
    -a "$GTF" \
    -o "$OUT_DIR/gene_counts.txt" \
    -t exon \
    -g gene_id \
    -s 0 \
    "$BAM_DIR"/*.sorted.bam \
    > "$LOG_DIR/featurecounts.log" 2>&1

echo "featureCounts completed"
