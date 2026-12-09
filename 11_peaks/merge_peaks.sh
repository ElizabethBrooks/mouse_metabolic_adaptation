#!/bin/bash

# Script to merged called peaks from ATAC data
# Usage: bash merge_peaks.sh

# retrieve inputs path
inputsPath="/Users/bamflappy/MackLab/metabolic_adaptation/peaks_called/25164FL-06-03-01"

# set outputs path
outputsPath="/Users/bamflappy/MackLab/metabolic_adaptation/peaks_called"

# status message
echo "Beginning analysis..."

# merge peaks across samples for each condition, tissue, and genotype
# MANF
# HYP Ad_lib
cat $inputsPath"/25164FL-06-03-01"*".narrowPeak" \
	| cut -f1-3 \
	| sort -k1,1 -k2,2n \
	| bedtools merge -i stdin > merged_peaks.bed

# status message
echo "Analysis complete!"
