#!/usr/bin/env python3
"""
Run 3
Runs the full variant-filtering pipeline (steps 1-6) on every
*.vcf.annotated.json.gz path listed in file_paths.txt.

For each input file, creates a dedicated output folder containing
all intermediate and final outputs:

    outputs/<sample_name>/
        1_filtered_PASS_variants.json.gz
        2_filtered_DPGQ_variants.json.gz
        3_filtered_gnomad_variants.json.gz
        4_filtered_impact_variants.json.gz
        4_filtered_impact_variants.csv
        5_filtered_rcc_panel_variants.csv
        6_variants_final.csv

Usage:
    python3 run_pipeline3.py file_paths.txt rcc_genes.txt [output_root]

  file_paths.txt : text file, one input .vcf.annotated.json.gz path per line
  rcc_genes.txt  : gene panel file (one gene symbol per line)
  output_root    : optional, default "outputs"
"""

import csv
import gzip
import json
import os
import sys


# ---------------------------------------------------------------------
# Step 1: Apply PASS filter
# ---------------------------------------------------------------------
def filter_nirvana_json_pass(input_json_gz, output_json_gz):
    """
    Filtering for variants with 'PASS' in the 'filters' field.
    """
    print(f"Applying PASS filter to {input_json_gz}...")
    with gzip.open(input_json_gz, 'rt', encoding='utf-8') as infile:
        data = json.load(infile)

    total_positions = 0
    pass_positions = []

    for position in data.get('positions', []):
        total_positions += 1
        filters = position.get('filters', None)
        if filters is not None and 'PASS' in [f.upper() for f in filters]:
            pass_positions.append(position)

    filtered_data = data.copy()
    filtered_data['positions'] = pass_positions

    with gzip.open(output_json_gz, 'wt', encoding='utf-8') as outfile:
        json.dump(filtered_data, outfile)

    print("\n--- 1. Filtering Summary ---")
    print(f"Total positions: {total_positions}")
    print(f"PASS positions:  {len(pass_positions)}")
    print(f"Output written to: {output_json_gz}")


# ---------------------------------------------------------------------
# Step 2: Apply DP / GQ filter
# ---------------------------------------------------------------------
def filter_nirvana_json_dp_gq(input_json_gz, output_json_gz, min_gq=20, min_dp=10):
    """
    Filtering for variants with minimum genotype quality (GQ) and depth (DP).
    GQ >= 20, DP >= 10 to match supervisor thresholds.
    """
    print(f"Applying DP/GQ filter to {input_json_gz}...")
    with gzip.open(input_json_gz, 'rt', encoding='utf-8') as infile:
        data = json.load(infile)

    total_positions = 0
    passed_qc_positions = []

    for position in data.get('positions', []):
        total_positions += 1
        samples = position.get('samples', [])
        keep_position = any(
            s.get('genotypeQuality', 0) >= min_gq and s.get('totalDepth', 0) >= min_dp
            for s in samples
        )
        if keep_position:
            passed_qc_positions.append(position)

    filtered_data = data.copy()
    filtered_data['positions'] = passed_qc_positions

    with gzip.open(output_json_gz, 'wt', encoding='utf-8') as outfile:
        json.dump(filtered_data, outfile)

    print("\n--- 2. Filtering Summary ---")
    print(f"Initial positions:       {total_positions}")
    print(f"Positions passing DP/GQ: {len(passed_qc_positions)}")
    print(f"Output written to:       {output_json_gz}")


# ---------------------------------------------------------------------
# Step 3: Apply gnomAD allele frequency filter
# ---------------------------------------------------------------------
def filter_nirvana_json_gnomad(input_json_gz, output_json_gz, max_af=0.01):
    """
    Filtering for rare variants based on gnomAD allele frequency (AF) < 0.01.
    """
    print(f"Applying gnomAD AF filter to {input_json_gz}...")
    with gzip.open(input_json_gz, 'rt', encoding='utf-8') as infile:
        data = json.load(infile)

    total_positions = 0
    rare_positions = []

    for position in data.get('positions', []):
        total_positions += 1
        keep_position = False

        for variant in position.get('variants', []):
            gnomad_data = variant.get('gnomad', None)
            if gnomad_data is None:
                keep_position = True
                break
            all_af = gnomad_data.get('allAf', None)
            if all_af is None or all_af < max_af:
                keep_position = True
                break

        if keep_position:
            rare_positions.append(position)

    filtered_data = data.copy()
    filtered_data['positions'] = rare_positions

    with gzip.open(output_json_gz, 'wt', encoding='utf-8') as outfile:
        json.dump(filtered_data, outfile)

    print("\n--- 3. Filtering Summary ---")
    print(f"Initial positions:                 {total_positions}")
    print(f"Positions passing gnomAD AF <0.01: {len(rare_positions)}")
    print(f"Output written to:                 {output_json_gz}")


# ---------------------------------------------------------------------
# Shared helper: transcript selection
# ---------------------------------------------------------------------
def pick_transcript(transcripts: list) -> dict:
    """
    Transcript selection priority:
    1. MANE Select transcript (isManeSelect = True), preferring NM_ prefix.
    2. Canonical transcript (isCanonical = True), preferring NM_ prefix.
    3. Fallback to the first transcript.
    """
    if not transcripts:
        return {}

    # Priority 1: MANE Select
    mane = [t for t in transcripts if t.get("isManeSelect") is True]
    if mane:
        refseq_mane = [t for t in mane if str(t.get("transcript", "")).startswith("NM_")]
        return refseq_mane[0] if refseq_mane else mane[0]

    # Priority 2: Canonical
    canon = [t for t in transcripts if t.get("isCanonical") is True]
    if canon:
        refseq_canon = [t for t in canon if str(t.get("transcript", "")).startswith("NM_")]
        return refseq_canon[0] if refseq_canon else canon[0]

    # Priority 3: Fallback to first transcript
    return transcripts[0]


# ---------------------------------------------------------------------
# Step 4: Filter for High/Moderate impact variants + export CSV
# ---------------------------------------------------------------------
def run_impact_csv_pipeline(input_json_gz, filtered_json_gz, output_csv):
    """
    Filters for HIGH/MODERATE impact variants using the transcript-level
    impact key. Also retains ClinVar pathogenic/likely pathogenic variants.
    Selects one transcript per variant using MANE Select > canonical > first.
    Exports filtered JSON and a flat CSV.
    """
    if not os.path.exists(input_json_gz):
        print(f"\n[ERROR] Input file '{input_json_gz}' not found.")
        return False

    print(f"Reading and filtering transcripts from {input_json_gz}...")
    with gzip.open(input_json_gz, 'rt', encoding='utf-8') as infile:
        data = json.load(infile)

    master_sample_names     = data.get('samples', [])
    filtered_positions      = []
    target_impacts          = {"HIGH", "MODERATE"}
    pathogenic_significances = {"pathogenic", "likely pathogenic"}

    total_variants_processed = 0
    total_variants_retained  = 0
    retained_by_impact       = 0
    retained_by_clinvar      = 0

    for pos_block in data.get('positions', []):
        retained_variants = []
        for variant in pos_block.get('variants', []):
            total_variants_processed += 1
            transcripts = variant.get('transcripts', [])

            # --- Impact check ---
            keep_by_impact = False
            chosen_tx = {}
            if transcripts:
                chosen_tx = pick_transcript(transcripts)
                if str(chosen_tx.get('impact', '')).upper() in target_impacts:
                    keep_by_impact = True

            # --- ClinVar pathogenicity check ---
            keep_by_clinvar = False
            raw_clinvar = variant.get('clinvar', [])
            if isinstance(raw_clinvar, list):
                for entry in raw_clinvar:
                    significance = entry.get('significance', [])
                    if isinstance(significance, list):
                        if any(s.lower() in pathogenic_significances for s in significance):
                            keep_by_clinvar = True
                            break
                    elif isinstance(significance, str):
                        if significance.lower() in pathogenic_significances:
                            keep_by_clinvar = True
                            break

            if keep_by_impact or keep_by_clinvar:
                if chosen_tx:
                    variant['transcripts'] = [chosen_tx]
                retained_variants.append(variant)
                total_variants_retained += 1
                if keep_by_impact:
                    retained_by_impact += 1
                if keep_by_clinvar:
                    retained_by_clinvar += 1

        if retained_variants:
            pos_block['variants'] = retained_variants
            filtered_positions.append(pos_block)

    data['positions'] = filtered_positions

    print(f"Processed {total_variants_processed} variants; {total_variants_retained} retained.")
    print(f"  Retained by impact (HIGH/MODERATE): {retained_by_impact}")
    print(f"  Retained by ClinVar pathogenicity:  {retained_by_clinvar}")
    print(f"Saving filtered JSON to {filtered_json_gz}...")
    with gzip.open(filtered_json_gz, 'wt', encoding='utf-8') as outfile:
        json.dump(data, outfile)

    print(f"Exporting CSV to {output_csv}...")
    headers = [
        "sample_name",
        "vid", "chromosome", "begin", "end", "refAllele", "altAllele", "variantType", "hgvsg",
        "phylopScore", "clinvar_id", "clinvar_significance", "dbsnp", "gnomad_exome_allAf",
        "cosmic_id", "promoterAI", "dannScore", "phyloPPrimateScore", "oneKg_allAf",
        "revel_score", "topmed_allAf", "gerpScore", "gnomad_allAf",
        "transcript", "source", "bioType", "codons", "aminoAcids", "cdnaPos", "cdsPos",
        "exons", "proteinPos", "geneId", "hgnc", "consequence", "impact", "hgvsc",
        "hgvsp", "isCanonical", "isManeSelect", "proteinId", "introns"
    ]

    rows_written = 0
    with open(output_csv, 'w', encoding='utf-8', newline='') as outfile:
        writer = csv.writer(outfile, delimiter=',', quoting=csv.QUOTE_MINIMAL)
        writer.writerow(headers)

        for pos_block in filtered_positions:
            pos_samples_data = pos_block.get('samples', []) or [{}]

            for variant in pos_block.get('variants', []):
                vid         = variant.get('vid', '')
                chromosome  = variant.get('chromosome', '')
                begin       = str(variant.get('begin', ''))
                end         = str(variant.get('end', ''))
                refAllele   = variant.get('refAllele', '')
                altAlleles  = variant.get('altAlleles', [])
                final_alt   = ",".join(altAlleles) if altAlleles else variant.get('altAllele', '')
                variantType = variant.get('variantType', '')
                hgvsg       = variant.get('hgvsg', '')
                phylopScore = str(variant.get('phylopScore', ''))

                # ClinVar
                raw_clinvar  = variant.get('clinvar', [])
                clinvar_ids  = []
                clinvar_sigs = []
                if isinstance(raw_clinvar, list):
                    for entry in raw_clinvar:
                        if isinstance(entry, dict):
                            if entry.get('id'):
                                clinvar_ids.append(str(entry['id']))
                            sig = entry.get('significance', [])
                            if isinstance(sig, list):
                                clinvar_sigs.extend(sig)
                            elif isinstance(sig, str) and sig:
                                clinvar_sigs.append(sig)
                elif isinstance(raw_clinvar, dict):
                    if raw_clinvar.get('id'):
                        clinvar_ids.append(str(raw_clinvar['id']))
                    sig = raw_clinvar.get('significance', [])
                    if isinstance(sig, list):
                        clinvar_sigs.extend(sig)
                    elif isinstance(sig, str) and sig:
                        clinvar_sigs.append(sig)
                clinvar_id           = ",".join(clinvar_ids)
                clinvar_significance = ",".join(clinvar_sigs)

                dbsnp = (
                    ",".join(variant.get('dbsnp', []))
                    if isinstance(variant.get('dbsnp'), list)
                    else str(variant.get('dbsnp', ''))
                )

                gnomad_exome_block = variant.get('gnomad-exome') or variant.get('gnomad_exome') or {}
                gnomad_exome_allAf = str(gnomad_exome_block.get('allAf', '')) if isinstance(gnomad_exome_block, dict) else ''

                raw_cosmic = variant.get('cosmic', [])
                cosmic_id  = (
                    ",".join(str(c.get('id', '')) for c in raw_cosmic if isinstance(c, dict) and c.get('id'))
                    if isinstance(raw_cosmic, list)
                    else str(raw_cosmic.get('id', '') if isinstance(raw_cosmic, dict) else raw_cosmic)
                )

                promoterAI         = str(variant.get('promoterAI', ''))
                dannScore          = str(variant.get('dannScore', ''))
                phyloPPrimateScore = str(variant.get('phyloPPrimateScore', ''))

                oneKg_block = variant.get('oneKg') or {}
                oneKg_allAf = str(oneKg_block.get('allAf', '')) if isinstance(oneKg_block, dict) else ''

                raw_revel   = variant.get('revel') or {}
                revel_score = str(raw_revel.get('score', '')) if isinstance(raw_revel, dict) else ''

                topmed_block = variant.get('topmed') or {}
                topmed_allAf = str(topmed_block.get('allAf', '')) if isinstance(topmed_block, dict) else ''

                gerpScore    = str(variant.get('gerpScore', ''))

                gnomad_block = variant.get('gnomad')
                gnomad_allAf = str(gnomad_block.get('allAf') or 0.0) if isinstance(gnomad_block, dict) else '0.0'

                for tx in variant.get('transcripts', []):
                    transcript_id = tx.get('transcript', '')
                    source        = tx.get('source', '')
                    bioType       = tx.get('bioType', '')
                    codons        = tx.get('codons', '')
                    aminoAcids    = tx.get('aminoAcids', '')
                    cdnaPos       = str(tx.get('cdnaPos', ''))
                    cdsPos        = str(tx.get('cdsPos', ''))
                    exons         = str(tx.get('exons', ''))
                    proteinPos    = str(tx.get('proteinPos', ''))
                    geneId        = tx.get('geneId', '')
                    hgnc          = tx.get('hgnc', '')
                    consequence   = (
                        ",".join(tx.get('consequence', []))
                        if isinstance(tx.get('consequence'), list)
                        else str(tx.get('consequence', ''))
                    )
                    impact       = tx.get('impact', '')
                    hgvsc        = tx.get('hgvsc', '')
                    hgvsp        = tx.get('hgvsp', '')
                    isCanonical  = "TRUE" if tx.get('isCanonical') is True else ("FALSE" if 'isCanonical' in tx else '')
                    isManeSelect = "TRUE" if tx.get('isManeSelect') is True else ("FALSE" if 'isManeSelect' in tx else '')
                    proteinId    = tx.get('proteinId', '')
                    introns      = str(tx.get('introns', ''))

                    for idx, _ in enumerate(pos_samples_data):
                        sample_obj          = master_sample_names[idx] if idx < len(master_sample_names) else {}
                        current_sample_name = (
                            sample_obj.get('id') if isinstance(sample_obj, dict)
                            else str(sample_obj) if sample_obj
                            else "UnknownSample"
                        )

                        row_data = [
                            current_sample_name,
                            vid, chromosome, begin, end, refAllele, final_alt, variantType, hgvsg,
                            phylopScore, clinvar_id, clinvar_significance, dbsnp, gnomad_exome_allAf,
                            cosmic_id, promoterAI, dannScore, phyloPPrimateScore, oneKg_allAf,
                            revel_score, topmed_allAf, gerpScore, gnomad_allAf,
                            transcript_id, source, bioType, codons, aminoAcids, cdnaPos, cdsPos,
                            exons, proteinPos, geneId, hgnc, consequence, impact, hgvsc,
                            hgvsp, isCanonical, isManeSelect, proteinId, introns
                        ]
                        writer.writerow([str(f).strip() for f in row_data])
                        rows_written += 1

    print(f"Wrote {rows_written} rows to: {output_csv}")
    return True


# ---------------------------------------------------------------------
# Step 5: Filter CSV for variants in RCC gene panel
# ---------------------------------------------------------------------
def filter_csv_by_gene_list(input_csv, gene_list_txt, output_csv):
    """
    Filters the Step 4 CSV to only rows whose hgnc gene is in the panel.
    """
    if not os.path.exists(input_csv):
        print(f"\n[ERROR] Input CSV '{input_csv}' not found.")
        return False
    if not os.path.exists(gene_list_txt):
        print(f"\n[ERROR] Gene list '{gene_list_txt}' not found.")
        return False

    print(f"Reading target genes from {gene_list_txt}...")
    with open(gene_list_txt, 'r', encoding='utf-8') as f:
        target_genes = {line.strip().upper() for line in f if line.strip()}
    print(f"Loaded {len(target_genes)} unique genes.")

    rows_processed = 0
    rows_matched   = 0

    print(f"Filtering {input_csv}...")
    with open(input_csv, 'r', encoding='utf-8', newline='') as infile:
        reader = csv.reader(infile)
        try:
            header = next(reader)
        except StopIteration:
            print("\n[ERROR] Input CSV is empty.")
            return False

        if 'hgnc' not in header:
            print(f"\n[ERROR] 'hgnc' column not found. Available: {header}")
            return False
        hgnc_idx = header.index('hgnc')

        with open(output_csv, 'w', encoding='utf-8', newline='') as outfile:
            writer = csv.writer(outfile, delimiter=',', quoting=csv.QUOTE_MINIMAL)
            writer.writerow(header)
            for row in reader:
                rows_processed += 1
                if not row or hgnc_idx >= len(row):
                    continue
                if row[hgnc_idx].strip().upper() in target_genes:
                    writer.writerow(row)
                    rows_matched += 1

    print(f"Processed {rows_processed} rows; exported {rows_matched} matching rows to: {output_csv}")
    return True


# ---------------------------------------------------------------------
# Step 6: Export final RCC panel CSV with all annotation columns
# ---------------------------------------------------------------------
def export_variants_to_csv(input_json, output_csv):
    """
    Exports all retained variants from the RCC panel filtered JSON
    to a flat CSV with all relevant annotation columns.
    """
    print(f"Exporting final variants to CSV from {input_json}...")

    with gzip.open(input_json, 'rt', encoding='utf-8') as infile:
        data = json.load(infile)

    master_sample_names = data.get('samples', [])
    filtered_positions  = data.get('positions', [])

    headers = [
        "sample_name",
        "vid", "chromosome", "begin", "end", "refAllele", "altAllele", "variantType", "hgvsg",
        "phylopScore", "clinvar_id", "clinvar_significance", "dbsnp", "gnomad_exome_allAf",
        "cosmic_id", "promoterAI", "dannScore", "phyloPPrimateScore", "oneKg_allAf",
        "revel_score", "topmed_allAf", "gerpScore", "gnomad_allAf",
        "transcript", "source", "bioType", "codons", "aminoAcids", "cdnaPos", "cdsPos",
        "exons", "proteinPos", "geneId", "hgnc", "consequence", "impact", "hgvsc",
        "hgvsp", "isCanonical", "isManeSelect", "proteinId", "introns"
    ]

    rows_written = 0
    with open(output_csv, 'w', encoding='utf-8', newline='') as outfile:
        writer = csv.writer(outfile, delimiter=',', quoting=csv.QUOTE_MINIMAL)
        writer.writerow(headers)

        for pos_block in filtered_positions:
            pos_samples_data = pos_block.get('samples', []) or [{}]

            for variant in pos_block.get('variants', []):
                vid         = variant.get('vid', '')
                chromosome  = variant.get('chromosome', '')
                begin       = str(variant.get('begin', ''))
                end         = str(variant.get('end', ''))
                refAllele   = variant.get('refAllele', '')
                altAlleles  = variant.get('altAlleles', [])
                final_alt   = ",".join(altAlleles) if altAlleles else variant.get('altAllele', '')
                variantType = variant.get('variantType', '')
                hgvsg       = variant.get('hgvsg', '')
                phylopScore = str(variant.get('phylopScore', ''))

                # ClinVar
                raw_clinvar  = variant.get('clinvar', [])
                clinvar_ids  = []
                clinvar_sigs = []
                if isinstance(raw_clinvar, list):
                    for entry in raw_clinvar:
                        if isinstance(entry, dict):
                            if entry.get('id'):
                                clinvar_ids.append(str(entry['id']))
                            sig = entry.get('significance', [])
                            if isinstance(sig, list):
                                clinvar_sigs.extend(sig)
                            elif isinstance(sig, str) and sig:
                                clinvar_sigs.append(sig)
                elif isinstance(raw_clinvar, dict):
                    if raw_clinvar.get('id'):
                        clinvar_ids.append(str(raw_clinvar['id']))
                    sig = raw_clinvar.get('significance', [])
                    if isinstance(sig, list):
                        clinvar_sigs.extend(sig)
                    elif isinstance(sig, str) and sig:
                        clinvar_sigs.append(sig)
                clinvar_id           = ",".join(clinvar_ids)
                clinvar_significance = ",".join(clinvar_sigs)

                dbsnp = (
                    ",".join(variant.get('dbsnp', []))
                    if isinstance(variant.get('dbsnp'), list)
                    else str(variant.get('dbsnp', ''))
                )

                gnomad_exome_block = variant.get('gnomad-exome') or variant.get('gnomad_exome') or {}
                gnomad_exome_allAf = str(gnomad_exome_block.get('allAf', '')) if isinstance(gnomad_exome_block, dict) else ''

                raw_cosmic = variant.get('cosmic', [])
                cosmic_id  = (
                    ",".join(str(c.get('id', '')) for c in raw_cosmic if isinstance(c, dict) and c.get('id'))
                    if isinstance(raw_cosmic, list)
                    else str(raw_cosmic.get('id', '') if isinstance(raw_cosmic, dict) else raw_cosmic)
                )

                promoterAI         = str(variant.get('promoterAI', ''))
                dannScore          = str(variant.get('dannScore', ''))
                phyloPPrimateScore = str(variant.get('phyloPPrimateScore', ''))

                oneKg_block = variant.get('oneKg') or {}
                oneKg_allAf = str(oneKg_block.get('allAf', '')) if isinstance(oneKg_block, dict) else ''

                raw_revel   = variant.get('revel') or {}
                revel_score = str(raw_revel.get('score', '')) if isinstance(raw_revel, dict) else ''

                topmed_block = variant.get('topmed') or {}
                topmed_allAf = str(topmed_block.get('allAf', '')) if isinstance(topmed_block, dict) else ''

                gerpScore    = str(variant.get('gerpScore', ''))

                gnomad_block = variant.get('gnomad')
                gnomad_allAf = str(gnomad_block.get('allAf') or 0.0) if isinstance(gnomad_block, dict) else '0.0'

                for tx in variant.get('transcripts', []):
                    transcript_id = tx.get('transcript', '')
                    source        = tx.get('source', '')
                    bioType       = tx.get('bioType', '')
                    codons        = tx.get('codons', '')
                    aminoAcids    = tx.get('aminoAcids', '')
                    cdnaPos       = str(tx.get('cdnaPos', ''))
                    cdsPos        = str(tx.get('cdsPos', ''))
                    exons         = str(tx.get('exons', ''))
                    proteinPos    = str(tx.get('proteinPos', ''))
                    geneId        = tx.get('geneId', '')
                    hgnc          = tx.get('hgnc', '')
                    consequence   = (
                        ",".join(tx.get('consequence', []))
                        if isinstance(tx.get('consequence'), list)
                        else str(tx.get('consequence', ''))
                    )
                    impact       = tx.get('impact', '')
                    hgvsc        = tx.get('hgvsc', '')
                    hgvsp        = tx.get('hgvsp', '')
                    isCanonical  = "TRUE" if tx.get('isCanonical') is True else ("FALSE" if 'isCanonical' in tx else '')
                    isManeSelect = "TRUE" if tx.get('isManeSelect') is True else ("FALSE" if 'isManeSelect' in tx else '')
                    proteinId    = tx.get('proteinId', '')
                    introns      = str(tx.get('introns', ''))

                    for idx, _ in enumerate(pos_samples_data):
                        sample_obj          = master_sample_names[idx] if idx < len(master_sample_names) else {}
                        current_sample_name = (
                            sample_obj.get('id') if isinstance(sample_obj, dict)
                            else str(sample_obj) if sample_obj
                            else "UnknownSample"
                        )

                        row_data = [
                            current_sample_name,
                            vid, chromosome, begin, end, refAllele, final_alt, variantType, hgvsg,
                            phylopScore, clinvar_id, clinvar_significance, dbsnp, gnomad_exome_allAf,
                            cosmic_id, promoterAI, dannScore, phyloPPrimateScore, oneKg_allAf,
                            revel_score, topmed_allAf, gerpScore, gnomad_allAf,
                            transcript_id, source, bioType, codons, aminoAcids, cdnaPos, cdsPos,
                            exons, proteinPos, geneId, hgnc, consequence, impact, hgvsc,
                            hgvsp, isCanonical, isManeSelect, proteinId, introns
                        ]
                        writer.writerow([str(f).strip() for f in row_data])
                        rows_written += 1

    print(f"Wrote {rows_written} rows to: {output_csv}")


# ---------------------------------------------------------------------
# Pipeline runner
# ---------------------------------------------------------------------
def get_sample_name(input_path):
    """Derive a sample folder name from the parent directory name."""
    sample_name = os.path.basename(os.path.dirname(os.path.abspath(input_path)))
    sample_name = sample_name.replace(".hard-filtered", "")
    return sample_name


def run_pipeline_for_file(input_file, gene_file, output_root,
                           min_gq=20, min_dp=10, max_af=0.01):
    sample_name   = get_sample_name(input_file)
    sample_outdir = os.path.join(output_root, sample_name)
    os.makedirs(sample_outdir, exist_ok=True)

    print("\n" + "=" * 70)
    print(f"Processing sample: {sample_name}")
    print(f"Input file:        {input_file}")
    print(f"Output folder:     {sample_outdir}")
    print("=" * 70)

    f1      = os.path.join(sample_outdir, "1_filtered_PASS_variants.json.gz")
    f2      = os.path.join(sample_outdir, "2_filtered_DPGQ_variants.json.gz")
    f3      = os.path.join(sample_outdir, "3_filtered_gnomad_variants.json.gz")
    f4_json = os.path.join(sample_outdir, "4_filtered_impact_variants.json.gz")
    f4_csv  = os.path.join(sample_outdir, "4_filtered_impact_variants.csv")
    f5_csv  = os.path.join(sample_outdir, "5_filtered_rcc_panel_variants.csv")
    f6_csv  = os.path.join(sample_outdir, "6_variants_final.csv")

    print("\n--- Step 1: PASS filter ---")
    filter_nirvana_json_pass(input_file, f1)

    print("\n--- Step 2: DP/GQ filter (GQ>=20, DP>=10) ---")
    filter_nirvana_json_dp_gq(f1, f2, min_gq=min_gq, min_dp=min_dp)

    print("\n--- Step 3: gnomAD AF filter ---")
    filter_nirvana_json_gnomad(f2, f3, max_af=max_af)

    print("\n--- Step 4: HIGH/MODERATE impact filter + ClinVar P/LP + CSV export ---")
    success = run_impact_csv_pipeline(f3, f4_json, f4_csv)
    if not success:
        print(f"Step 4 failed for {sample_name}, skipping remaining steps.")
        return

    print("\n--- Step 5: RCC gene panel filter ---")
    filter_csv_by_gene_list(f4_csv, gene_file, f5_csv)

    print("\n--- Step 6: Export final RCC panel variants to CSV ---")
    export_variants_to_csv(f4_json, f6_csv)

    print(f"\nDone with {sample_name}.\n")


def main():
    if len(sys.argv) < 3:
        print("Usage: python3 run_pipeline2.py file_paths.txt rcc_genes.txt [output_root]")
        sys.exit(1)

    file_paths_txt = sys.argv[1]
    gene_file      = sys.argv[2]
    output_root    = sys.argv[3] if len(sys.argv) > 3 else "outputs"

    os.makedirs(output_root, exist_ok=True)

    with open(file_paths_txt, 'r', encoding='utf-8') as f:
        input_files = [line.strip() for line in f if line.strip()]

    print(f"Found {len(input_files)} file(s) to process.")

    for input_file in input_files:
        if not os.path.exists(input_file):
            print(f"\nWARNING: File not found, skipping: {input_file}")
            continue
        try:
            run_pipeline_for_file(input_file, gene_file, output_root)
        except Exception as e:
            print(f"\nERROR processing {input_file}: {e}")
            print("Continuing with next file...\n")

    print("\nAll files processed.")


if __name__ == "__main__":
    main()
