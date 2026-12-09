#!/bin/bash

# Script to perform peak calling of ATAC data
# Usage: bash peak_calling_genrich.sh

# retrieve inputs path
inputsPath="/Users/bamflappy/MackLab/metabolic_adaptation/filterd_sorted_coordinate_ATAC"

# set outputs path
outputsPath="/Users/bamflappy/MackLab/metabolic_adaptation/peaks_called"

# set software directory
softwarePath="/Users/bamflappy/Genrich"

# move to software directory
cd $softwarePath

# status message
echo "Beginning analysis..."

# loop over each sample
for file in $inputsPath"/"*"/"; do
	# get sample name
	sampleName=$(basename $file)
	# name sort the sample
	samtools sort -n -o $file"nameSorted.bam" $file"sorted.bam"
	# peak calling using genrich
	./Genrich  -j -t $file"nameSorted.bam"  -o $outputsPath"/"$sampleName".narrowPeak"  -v
done

# status message
echo "Analysis complete!"
