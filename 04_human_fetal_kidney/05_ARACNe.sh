#!/usr/bin/env bash
# Run after preparing metacells. Use one fresh output directory per context.
set -euo pipefail
jar=$ARACNE_JAR
for context in results/ARACNe/networks/*; do
    dest="$context/fit"
    mkdir "$dest"
    java -Xmx16G -jar "$jar" -e "$context/expression.tsv" -o "$dest" \
        --tfs "$context/input.txt" --pvalue 1E-8 --seed 1 --calculateThreshold
    for seed in $(seq 1 100); do
        java -Xmx16G -jar "$jar" -e "$context/expression.tsv" -o "$dest" \
            --tfs "$context/input.txt" --pvalue 1E-8 --seed "$seed" --threads 24
    done
    java -Xmx16G -jar "$jar" -o "$dest" --consolidate
done
