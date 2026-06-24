#!/bin/bash

set -e

mkdir -p results/qc/multiqc

multiqc ../results/qc/fastqc \
-o ../results/qc/multiqc \
--force

echo "MultiQC completed"
