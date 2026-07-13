#!/bin/bash

set -e

SAMPLES=(
    "/data/illumina_5base/path/to/sample1.CX_report.txt.gz"
    "/data/illumina_5base/path/to/sample2.CX_report.txt.gz"
    "/data/illumina_5base/path/to/sample3.CX_report.txt.gz"
    "/data/illumina_5base/path/to/sample4.CX_report.txt.gz"
    "/data/illumina_5base/path/to/sample5.CX_report.txt.gz"
    "/data/illumina_5base/path/to/sample6.CX_report.txt.gz"
    "/data/illumina_5base/path/to/sample7.CX_report.txt.gz"
    "/data/illumina_5base/path/to/sample8.CX_report.txt.gz"
    "/data/illumina_5base/path/to/sample9.CX_report.txt.gz"
)

OUTDIR="./CG_only"
mkdir -p "$OUTDIR"

TOTAL=${#SAMPLES[@]}

for i in "${!SAMPLES[@]}"; do
    FILE="${SAMPLES[$i]}"
    BASENAME=$(basename "$FILE" .CX_report.txt.gz)
    OUTFILE="${OUTDIR}/${BASENAME}.CG_only.CX_report.txt.gz"
    NUM=$((i + 1))

    echo "[${NUM}/${TOTAL}] Processing: $BASENAME"
    echo "  Input:  $FILE"
    echo "  Output: $OUTFILE"

    if [ ! -f "$FILE" ]; then
        echo "  WARNING: File not found, skipping"
        continue
    fi

    zcat "$FILE" | awk '$6 == "CG"' | gzip > "$OUTFILE"

    LINES=$(zcat "$OUTFILE" | wc -l)
    echo "  Done — ${LINES} CG sites"
    echo ""
done

echo "All samples complete. Output in: $OUTDIR"
