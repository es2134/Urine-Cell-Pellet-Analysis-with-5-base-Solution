#!/usr/bin/env python3
"""
SV/CNV filtering pipeline — Part 2 (Steps 6-7)

Merges AnnotSV ACMG_class into the step 5 CSV output, then applies
the gene panel filter to produce final target gene variants.

Before running Part 2:
    - AnnotSV TSV output must be saved to the sample output folder
    - annotsv_paths.txt must list the TSV path and sample name per line
      (tab separated), e.g:
      /home/user/outputs/SAMPLE/annotsv_output.tsv    SAMPLE

For each sample, produces:

    outputs/<sample_name>/
        6_filtered_annotsv.csv       <- all variants after steps 0-5 + ACMG_class
        7_target_genes.csv           <- gene panel filtered variants
        7_target_genes.json.gz

    outputs/combined_results.xlsx
        Sheet 1: Target Gene Variants     (step 7 across all samples)
        Sheet 2: All Filtered with AnnotSV (step 6 across all samples)

Usage:
    python run_pipeline_sv_cnv_part2.py annotsv_paths.txt rcc_genes.txt [output_root]

  annotsv_paths.txt : text file, tab-separated: /path/to/annotsv.tsv<TAB>SAMPLE_NAME
  rcc_genes.txt     : gene panel file (one gene symbol per line)
  output_root       : optional, default "outputs"
"""

import csv
import gzip
import json
import os
import sys


# ---------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------
def pick_transcript(transcripts: list) -> dict:
    """
    Priority: MANE Select > canonical > first.
    Prefer RefSeq (NM_) for MANE, Ensembl canonical otherwise.
    """
    if not transcripts:
        return {}
    mane  = [t for t in transcripts if t.get('isManeSelect')]
    canon = [t for t in transcripts if t.get('isCanonical')]
    return mane[0] if mane else (canon[0] if canon else transcripts[0])


def best_af(entries: list) -> str:
    """Return allAf from entry with highest reciprocalOverlap."""
    if not entries:
        return ''
    best = max(entries, key=lambda x: x.get('reciprocalOverlap', 0))
    return best.get('allAf', '')


def get_genes_and_transcript(pos: dict, target_genes: set = None):
    """
    Return all overlapping genes and best transcript across all variants.
    Prioritises transcripts from target genes before applying
    MANE Select > canonical > first logic.
    """
    genes              = set()
    all_transcripts    = []
    target_transcripts = []

    for variant in pos.get('variants', []):
        for tx in variant.get('transcripts', []):
            gene = tx.get('hgnc', '')
            if gene:
                genes.add(gene)
            all_transcripts.append(tx)
            if target_genes and gene in target_genes:
                target_transcripts.append(tx)

    if target_transcripts:
        return genes, pick_transcript(target_transcripts)
    return genes, pick_transcript(all_transcripts)


def build_row(pos: dict, record: dict, tx: dict) -> dict:
    """Build a flat CSV row from a position, VCF record, and transcript."""
    sample = pos.get('samples', [{}])[0]

    # collect all overlapping genes across all variants
    all_genes = set()
    for variant in pos.get('variants', []):
        for t in variant.get('transcripts', []):
            gene = t.get('hgnc', '')
            if gene:
                all_genes.add(gene)

    clingen_ids    = []
    clingen_interp = []
    clingen_pheno  = []
    for cg in pos.get('clingen', []):
        clingen_ids.append(cg.get('id', ''))
        clingen_interp.append(cg.get('clinicalInterpretation', ''))
        clingen_pheno.append('|'.join(cg.get('phenotypes', [])))

    clinvar_ids   = []
    clinvar_sig   = []
    clinvar_pheno = []
    for cv in pos.get('clinvar', []):
        clinvar_ids.append(cv.get('id', ''))
        sig = cv.get('significance', [])
        clinvar_sig.append('|'.join(sig) if isinstance(sig, list) else sig)
        clinvar_pheno.append('|'.join(cv.get('phenotypes', [])))

    return {
        'chromosome':            pos.get('chromosome', ''),
        'position':              str(pos.get('position', '')),
        'svEnd':                 pos.get('svEnd', ''),
        'svLength':              pos.get('svLength', ''),
        'id':                    pos.get('id', ''),
        'refAllele':             pos.get('refAllele', ''),
        'altAllele':             ';'.join(pos.get('altAlleles', [])),
        'variantType':           pos.get('variants', [{}])[0].get('variantType', '') if pos.get('variants') else '',
        'cytogeneticBand':       pos.get('cytogeneticBand', ''),
        'inLowComplexityRegion': pos.get('variants', [{}])[0].get('inLowComplexityRegion', '') if pos.get('variants') else '',
        'quality':               pos.get('quality', ''),
        'filters':               ';'.join(pos.get('filters', [])),
        'svclaim':               record.get('svclaim', ''),
        'svlen_vcf':             record.get('svlen', ''),
        'cn':                    record.get('cn', ''),
        'gq':                    record.get('gq', ''),
        'genotype':              sample.get('genotype', ''),
        'genotypeQuality':       sample.get('genotypeQuality', ''),
        'variantFrequencies':    ';'.join(str(v) for v in sample.get('variantFrequencies', [])),
        'splitReadCounts':       ';'.join(str(v) for v in sample.get('splitReadCounts', [])),
        'pairedEndReadCounts':   ';'.join(str(v) for v in sample.get('pairedEndReadCounts', [])),
        'gene':                  tx.get('hgnc', ''),
        'all_genes':             ';'.join(sorted(all_genes)),
        'transcript':            tx.get('transcript', ''),
        'isManeSelect':          tx.get('isManeSelect', ''),
        'isCanonical':           tx.get('isCanonical', ''),
        'bioType':               tx.get('bioType', ''),
        'consequence':           ';'.join(tx.get('consequence', [])),
        'impact':                tx.get('impact', ''),
        'clingen_ids':           ';'.join(clingen_ids),
        'clingen_interpretation': ';'.join(clingen_interp),
        'clingen_phenotypes':    '||'.join(clingen_pheno),
        'clinvar_ids':           ';'.join(clinvar_ids),
        'clinvar_significance':  ';'.join(clinvar_sig),
        'clinvar_phenotypes':    '||'.join(clinvar_pheno),
        'gnomad_sv_allAf':       best_af(pos.get('gnomad', [])),
        'gnomad_cnv_allAf':      best_af(pos.get('gnomad-cnv', [])),
    }

# ---------------------------------------------------------------------
# Step 6: Merge AnnotSV ACMG_class into step 5 CSV
# ---------------------------------------------------------------------
def merge_annotsv(step5_csv, annotsv_tsv, output_csv):
    """
    Merge AnnotSV ACMG_class into step 5 CSV.
    Joins on chromosome:position:svEnd after stripping chr prefix
    to match AnnotSV coordinate format.
    """
    print(f'\n--- Step 6: Merge AnnotSV ACMG_class ---')
    print(f'  Loading AnnotSV output from {annotsv_tsv}...')

    annotsv_lookup = {}

    with open(annotsv_tsv, 'r', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            chrom = row.get('SV_chrom', '').strip()
            start = row.get('SV_start', '').strip()
            end   = row.get('SV_end', '').strip()
            key   = f'{chrom}:{start}:{end}'
            if key not in annotsv_lookup:
                annotsv_lookup[key] = []
            annotsv_lookup[key].append(row)

    print(f'  Loaded {len(annotsv_lookup)} unique positions from AnnotSV output')

    if not os.path.exists(step5_csv):
        print(f'  WARNING: step 5 CSV not found at {step5_csv} — skipping')
        return False

    matched   = 0
    unmatched = 0
    rows_out  = []

    with open(step5_csv, 'r', newline='') as f:
        reader        = csv.DictReader(f)
        step5_headers = reader.fieldnames

        for row in reader:
            # strip chr prefix to match AnnotSV coordinate format
            chrom    = row.get('chromosome', '').strip().replace('chr', '')
            position = row.get('position', '').strip()
            sv_end   = str(row.get('svEnd', '')).strip()
            key      = f'{chrom}:{position}:{sv_end}'

            annotsv_rows = annotsv_lookup.get(key)

            if annotsv_rows:
                matched += 1
                # prefer full annotation row over split
                annotsv_row = next(
                    (r for r in annotsv_rows if r.get('Annotation_mode', '') == 'full'),
                    annotsv_rows[0]
                )
                row['ACMG_class'] = annotsv_row.get('ACMG_class', '')
            else:
                unmatched += 1
                row['ACMG_class'] = ''

            rows_out.append(row)

    output_headers = step5_headers + ['ACMG_class']

    with open(output_csv, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=output_headers)
        writer.writeheader()
        writer.writerows(rows_out)

    print(f'  Matched:   {matched}')
    print(f'  Unmatched: {unmatched}')
    print(f'  Output:    {output_csv}')

    return True


# ---------------------------------------------------------------------
# Step 7: Gene filter
# ---------------------------------------------------------------------
def filter_genes(step5_json, vcf_lookup_path, output_json, output_csv, target_genes):
    """
    Filter positions from step 5 JSON to those overlapping target genes.
    Uses ACMG_class from step 6 CSV — re-reads step 5 JSON directly
    since gene filter operates on JSON not CSV.
    Exports filtered results to JSON and CSV.
    """
    # load vcf lookup
    with gzip.open(vcf_lookup_path, 'rt') as f:
        vcf_lookup = json.load(f)

    total = 0
    kept  = 0
    rows  = []

    with gzip.open(step5_json, 'rt') as f_in, \
         gzip.open(output_json, 'wt') as f_out:
        header = next(f_in)
        f_out.write(header)

        for line in f_in:
            line = line.strip().rstrip(',')
            if not line or line in ('[]', ''):
                continue
            try:
                pos = json.loads(line)
            except json.JSONDecodeError:
                continue

            total += 1
            chrom    = pos.get('chromosome', '')
            position = str(pos.get('position', ''))
            key      = f'{chrom}:{position}'
            record   = vcf_lookup.get(key, {})

            genes, tx = get_genes_and_transcript(pos, target_genes)
            if not bool(genes & target_genes):
                continue

            kept += 1
            f_out.write(json.dumps(pos) + '\n')
            rows.append(build_row(pos, record, tx))

    if rows:
        with open(output_csv, 'w', newline='') as f_out:
            writer = csv.DictWriter(f_out, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)

    print('\n--- Step 7: Gene filter ---')
    print(f'  Input positions:  {total}')
    print(f'  Kept:             {kept}')
    print(f'  Dropped:          {total - kept}')
    print(f'  Output JSON:      {output_json}')
    print(f'  Output CSV:       {output_csv}')


# ---------------------------------------------------------------------
# Summary: combine all sample outputs into one Excel file
# ---------------------------------------------------------------------
def combine_outputs(output_root):
    """
    Combine step 7 (target genes) and step 6 (all filtered with AnnotSV)
    CSV outputs from all samples into a single Excel file with two sheets.
    """
    try:
        from openpyxl import Workbook
    except ImportError:
        print('\nWARNING: openpyxl not installed — skipping Excel export.')
        print('Install with: pip install openpyxl')
        return

    wb              = Workbook()
    ws_genes        = wb.active
    ws_genes.title  = 'Target Gene Variants'
    ws_all          = wb.create_sheet(title='All Filtered with AnnotSV')

    gene_header_written = False
    all_header_written  = False
    gene_rows           = 0
    all_rows            = 0

    sample_dirs = sorted([
        d for d in os.listdir(output_root)
        if os.path.isdir(os.path.join(output_root, d))
    ])

    for sample_name in sample_dirs:
        sample_outdir = os.path.join(output_root, sample_name)

        # step 7 — target gene variants
        f7_csv = os.path.join(sample_outdir, '7_target_genes.csv')
        if os.path.exists(f7_csv):
            with open(f7_csv, 'r', newline='') as f:
                reader = csv.reader(f)
                try:
                    header = next(reader)
                except StopIteration:
                    continue
                if not gene_header_written:
                    ws_genes.append(['sample_name'] + header)
                    gene_header_written = True
                for row in reader:
                    ws_genes.append([sample_name] + row)
                    gene_rows += 1

        # step 6 — all filtered variants with AnnotSV
        f6_csv = os.path.join(sample_outdir, '6_filtered_annotsv.csv')
        if os.path.exists(f6_csv):
            with open(f6_csv, 'r', newline='') as f:
                reader = csv.reader(f)
                try:
                    header = next(reader)
                except StopIteration:
                    continue
                if not all_header_written:
                    ws_all.append(['sample_name'] + header)
                    all_header_written = True
                for row in reader:
                    ws_all.append([sample_name] + row)
                    all_rows += 1

    excel_path = os.path.join(output_root, 'combined_results.xlsx')
    wb.save(excel_path)

    print(f'\n--- Summary Excel ---')
    print(f'  Target gene variants:        {gene_rows} rows')
    print(f'  All filtered with AnnotSV:   {all_rows} rows')
    print(f'  Output:                      {excel_path}')


# ---------------------------------------------------------------------
# Pipeline runner
# ---------------------------------------------------------------------
def run_pipeline_for_sample(sample_name, annotsv_tsv, gene_file, output_root):
    """Run pipeline steps 6-7 for a single sample."""
    sample_outdir = os.path.join(output_root, sample_name)

    if not os.path.exists(sample_outdir):
        print(f'  WARNING: output folder not found: {sample_outdir} — skipping')
        return

    print('\n' + '=' * 70)
    print(f'Processing sample: {sample_name}')
    print(f'Output folder:     {sample_outdir}')
    print('=' * 70)

    with open(gene_file, 'r') as f:
        target_genes = {line.strip() for line in f if line.strip()}
    print(f'Loaded {len(target_genes)} target genes from {gene_file}')

    f5_json        = os.path.join(sample_outdir, '5_gnomad_af.json.gz')
    f5_csv         = os.path.join(sample_outdir, '5_gnomad_af.csv')
    f0             = os.path.join(sample_outdir, '0_vcf_lookup.json.gz')
    f6_csv         = os.path.join(sample_outdir, '6_filtered_annotsv.csv')
    f7_json        = os.path.join(sample_outdir, '7_target_genes.json.gz')
    f7_csv         = os.path.join(sample_outdir, '7_target_genes.csv')

    if not os.path.exists(f5_json):
        print(f'  WARNING: step 5 JSON not found: {f5_json} — skipping')
        return

    if not os.path.exists(annotsv_tsv):
        print(f'  WARNING: AnnotSV TSV not found: {annotsv_tsv} — skipping')
        return

    merge_annotsv(f5_csv, annotsv_tsv, f6_csv)
    filter_genes(f5_json, f0, f7_json, f7_csv, target_genes)

    print(f'\nDone with {sample_name}.\n')


def main():
    if len(sys.argv) < 3:
        print('Usage: python run_pipeline_sv_cnv_part2.py annotsv_paths.txt rcc_genes.txt [output_root]')
        sys.exit(1)

    annotsv_paths = sys.argv[1]
    gene_file     = sys.argv[2]
    output_root   = sys.argv[3] if len(sys.argv) > 3 else 'outputs'

    if not os.path.exists(annotsv_paths):
        print(f'ERROR: {annotsv_paths} not found')
        sys.exit(1)

    with open(annotsv_paths, 'r') as f:
        lines = [line.strip() for line in f if line.strip()]

    print(f'Found {len(lines)} sample(s) to process.')

    for line in lines:
        parts = line.split('\t')
        if len(parts) != 2:
            print(f'WARNING: skipping malformed line: {line}')
            continue

        annotsv_tsv = parts[0].strip()
        sample_name = parts[1].strip()

        try:
            run_pipeline_for_sample(sample_name, annotsv_tsv, gene_file, output_root)
        except Exception as e:
            print(f'\nERROR processing {sample_name}: {e}')
            print('Continuing with next sample...\n')

    print('\nAll samples processed.')
    combine_outputs(output_root)


if __name__ == '__main__':
    main()
