#!/usr/bin/env bash
# Start with the barcode-split BAMs, the matched mm10 peaks and the frozen 879 PFMs.
set -euo pipefail
input=$MET_ATAC_INPUT
out=results/footprints
threads=24
peaks="$input/peaks.bed"
genome="$input/genome_mm10.fa"
scores=()

for state in NPC PTA RV; do
    bam="$input/$state.bam"
    dir="$out/$state"
    mkdir -p "$dir"
    TOBIAS ATACorrect --bam "$bam" --genome "$genome" --peaks "$peaks" \
        --blacklist "$input/mm10-blacklist.v2.bed" --outdir "$dir" --prefix "$state" --cores "$threads"
    TOBIAS ScoreBigwig --signal "$dir/$state"_corrected.bw --regions "$peaks" \
        --output "$dir/$state"_footprint_scores.bw --score footprint --cores "$threads"
    scores+=("$dir/$state"_footprint_scores.bw)

    # The original run split chromosomes across workers. Shown here as a single HMM call.
    rgt-hint footprinting --atac-seq --paired-end --organism mm10 \
        --output-location "$dir" --output-prefix "$state" "$bam" "$peaks"
done
TOBIAS BINDetect --motifs "$input/frozen_all_879_JASPAR2024.jaspar" --signals "${scores[@]}" \
    --genome "$genome" --peaks "$peaks" --outdir "$out/BINDetect" --cond_names NPC PTA RV --cores "$threads"

# The HINT HMM calls and the differential profiles are distinct outputs.
# Script 06 resumes from the study's matched and normalized HINT profiles.
