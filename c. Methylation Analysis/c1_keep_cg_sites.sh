#!/bin/bash

set -e

SAMPLES=(
    "/data/illumina_5base/run2/ACED-CAM-0056_ds.c2deb47df7e74169a0b58f3e47d18d93/ACED-CAM-0056.CX_report.txt.gz"
    "/data/illumina_5base/run2/ACED-CAM-014a_ds.89f76b496eac47a0998447fa24ccd0e6/ACED-CAM-014a.CX_report.txt.gz"
    "/data/illumina_5base/run2/ACED-CAM-021a_ds.6ba64eadc3434453b3b1eb3467d1d048/ACED-CAM-021a.CX_report.txt.gz"
    "/data/illumina_5base/run2/ACED-CAM-0236_ds.541a4c6177cf4c508df029a4d4075697/ACED-CAM-0236.CX_report.txt.gz"
    "/data/illumina_5base/run2/ACED-CAM-028a_ds.f90a1403abf74d57bbef2eba7381560b/ACED-CAM-028a.CX_report.txt.gz"
    "/data/illumina_5base/run2/ACED-CAM-029a_ds.f0bcc1c410cc4e77bcfb9bb2c8669761/ACED-CAM-029a.CX_report.txt.gz"
    "/data/illumina_5base/run2/ACED-CAM-030a_ds.275338a3d75c41cf8e485221a3e3a2e9/ACED-CAM-030a.CX_report.txt.gz"
    "/data/illumina_5base/run2/ACED-CAM-032a_ds.75c310d1a3e944168d9c936ab2575035/ACED-CAM-032a.CX_report.txt.gz"
    "/data/illumina_5base/run2/ACED-CAM-0206_ds.4e57b0ef2eb94cbcaf3a115bd7f49454/ACED-CAM-0206.CX_report.txt.gz"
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
