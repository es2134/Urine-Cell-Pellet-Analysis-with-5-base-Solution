#!/usr/bin/env python3
"""
SV/CNV filtering pipeline — Part 1 (Steps 0-5 and 5a)

Runs steps 0-5 on every *.cnv_sv.vcf.annotated.json.gz path listed
in large_var_paths.txt, then extracts positions to a VCF file for
AnnotSV web interface input.

For each input file, creates a dedicated output folder containing:

    outputs/<sample_name>/
        0_vcf_lookup.json.gz
        1_pass.json.gz
        2_svlen.json.gz
        3_cn.json.gz
        4_gq.json.gz
        5_gnomad_af.json.gz
        5_gnomad_af.csv
        5a_for_annotsv.vcf.gz        <- upload this to AnnotSV web

After running Part 1:
    1. Upload 5a_for_annotsv.vcf.gz to https://www.lbgi.fr/AnnotSV/
    2. Set genome build to GRCh38 and annotation mode to full
    3. Download the TSV output and save to the sample output folder
    4. Run Part 2

Usage:
    python run_pipeline_sv_cnv_part1.py large_var_paths.txt rcc_genes.txt [output_root]

  large_var_paths.txt : text file, one input path per line
  rcc_genes.txt       : gene panel file (one gene symbol per line)
  output_root         : optional, default "outputs"
"""

import csv
import gzip
import json
import os
import sys

BCFTOOLS = '/usr/local/bin/bcftools'
TABIX    = '/usr/local/bin/tabix'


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

def get_selected_transcript(pos: dict, target_genes: set = None) -> dict:
    """
    Collect all transcripts across variants and pick best.
    If target_genes provided, prioritise transcripts from target genes first.
    """
    all_transcripts    = []
    target_transcripts = []

    for variant in pos.get('variants', []):
        for tx in variant.get('transcripts', []):
            all_transcripts.append(tx)
            if target_genes and tx.get('hgnc', '') in target_genes:
                target_transcripts.append(tx)

    if target_transcripts:
        return pick_transcript(target_transcripts)
    return pick_transcript(all_transcripts)


# ---------------------------------------------------------------------
# Step 0: Build VCF lookup
# ---------------------------------------------------------------------
def build_vcf_lookup(input_path, output_path):
    """
    Extract SVCLAIM, SVLEN, CN, and GQ from VCF into a
    position-keyed lookup dictionary.
    """
    vcf_path = input_path.replace('.cnv_sv.vcf.annotated.json.gz', '.cnv_sv.vcf.gz')

    lookup = {}
    total  = 0

    with gzip.open(vcf_path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 10:
                continue

            chrom  = fields[0]
            pos    = fields[1]
            info   = fields[7]
            fmt    = fields[8].split(':')
            sample = fields[9].split(':')

            info_dict = {}
            for entry in info.split(';'):
                if '=' in entry:
                    k, v = entry.split('=', 1)
                    info_dict[k] = v
                else:
                    info_dict[entry] = True

            fmt_dict = dict(zip(fmt, sample))

            svclaim = info_dict.get('SVCLAIM', '')
            svlen   = abs(int(info_dict['SVLEN'])) if 'SVLEN' in info_dict else \
                      int(info_dict.get('REFLEN', 0))
            cn      = fmt_dict.get('CN', '.')
            gq      = fmt_dict.get('GQ', '.')

            key = f'{chrom}:{pos}'
            lookup[key] = {
                'svclaim': svclaim,
                'svlen':   svlen,
                'cn':      None if cn == '.' else int(cn),
                'gq':      None if gq == '.' else int(gq),
            }
            total += 1

    with gzip.open(output_path, 'wt') as f_out:
        json.dump(lookup, f_out)

    print('\n--- Step 0: VCF lookup ---')
    print(f'  Total VCF records: {total}')
    print(f'  Output:            {output_path}')

    return lookup


# ---------------------------------------------------------------------
# Step 1: FILTER = PASS
# ---------------------------------------------------------------------
def is_pass(pos: dict) -> bool:
    """Return True if position passes FILTER=PASS."""
    filters = pos.get('filters', [])
    return not filters or 'PASS' in filters


def filter_pass(input_path, output_path):
    """Filter positions to those with FILTER=PASS."""
    total = 0
    kept  = 0

    with gzip.open(input_path, 'rt') as f_in, \
         gzip.open(output_path, 'wt') as f_out:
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
            if not is_pass(pos):
                continue

            kept += 1
            f_out.write(json.dumps(pos) + '\n')

    print('\n--- Step 1: FILTER = PASS ---')
    print(f'  Input positions:  {total}')
    print(f'  Kept:             {kept}')
    print(f'  Dropped:          {total - kept}')
    print(f'  Output:           {output_path}')


# ---------------------------------------------------------------------
# Step 2: SVLEN >= 1,000 bp on SVCLAIM=D
# ---------------------------------------------------------------------
def passes_svlen(record: dict) -> bool:
    """
    Return True if position passes SVLEN filter.
    Only applied to SVCLAIM=D — all other classes pass through.
    SVCLAIM=D requires SVLEN >= 1,000 bp: depth-only calls below
    this span too few bins to distinguish true CNV from GC bias
    without junction corroboration.
    """
    svclaim = record.get('svclaim', '')
    svlen   = record.get('svlen', 0)
    if svclaim == 'D' and svlen < 1000:
        return False
    return True


def filter_svlen(input_path, output_path, vcf_lookup):
    """Filter SVCLAIM=D positions to SVLEN >= 10,000 bp."""
    total = 0
    kept  = 0

    with gzip.open(input_path, 'rt') as f_in, \
         gzip.open(output_path, 'wt') as f_out:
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

            if not passes_svlen(record):
                continue

            kept += 1
            f_out.write(json.dumps(pos) + '\n')

    print('\n--- Step 2: SVLEN >= 1,000 bp (SVCLAIM=D only) ---')
    print(f'  Input positions:  {total}')
    print(f'  Kept:             {kept}')
    print(f'  Dropped:          {total - kept}')
    print(f'  Output:           {output_path}')


# ---------------------------------------------------------------------
# Step 3: CN <= 1 or CN >= 3 on SVCLAIM=D and SVCLAIM=DJ
# ---------------------------------------------------------------------
def passes_cn(record: dict) -> bool:
    """
    Return True if position passes CN filter.
    Only applied to SVCLAIM=D and SVCLAIM=DJ — SVCLAIM=J has no CN field.
    Removes copy-neutral (CN=2) calls which are uninformative for
    variant detection.
    """
    svclaim = record.get('svclaim', '')
    cn      = record.get('cn')
    if svclaim in ('D', 'DJ') and cn is not None and cn == 2:
        return False
    return True


def filter_cn(input_path, output_path, vcf_lookup):
    """Filter SVCLAIM=D and SVCLAIM=DJ positions to CN != 2."""
    total = 0
    kept  = 0

    with gzip.open(input_path, 'rt') as f_in, \
         gzip.open(output_path, 'wt') as f_out:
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

            if not passes_cn(record):
                continue

            kept += 1
            f_out.write(json.dumps(pos) + '\n')

    print('\n--- Step 3: CN <= 1 or CN >= 3 (SVCLAIM=D and SVCLAIM=DJ only) ---')
    print(f'  Input positions:  {total}')
    print(f'  Kept:             {kept}')
    print(f'  Dropped:          {total - kept}')
    print(f'  Output:           {output_path}')


# ---------------------------------------------------------------------
# Step 4: GQ >= 10 on SVCLAIM=J
# ---------------------------------------------------------------------
def passes_gq(record: dict) -> bool:
    """
    Return True if position passes GQ filter.
    Only applied to SVCLAIM=J — SVCLAIM=D and SVCLAIM=DJ have no GQ field.
    GQ >= 10 removes poorly genotyped junction calls independent of
    whatever SV_MIN_GQ was set to at run time.
    """
    svclaim = record.get('svclaim', '')
    gq      = record.get('gq')
    if svclaim == 'J' and (gq is None or gq < 10):
        return False
    return True


def filter_gq(input_path, output_path, vcf_lookup):
    """Filter SVCLAIM=J positions to GQ >= 10."""
    total = 0
    kept  = 0

    with gzip.open(input_path, 'rt') as f_in, \
         gzip.open(output_path, 'wt') as f_out:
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

            if not passes_gq(record):
                continue

            kept += 1
            f_out.write(json.dumps(pos) + '\n')

    print('\n--- Step 4: GQ >= 10 (SVCLAIM=J only) ---')
    print(f'  Input positions:  {total}')
    print(f'  Kept:             {kept}')
    print(f'  Dropped:          {total - kept}')
    print(f'  Output:           {output_path}')


# ---------------------------------------------------------------------
# Step 5: gnomAD-SV allele frequency filter
# ---------------------------------------------------------------------
def passes_gnomad_af(pos: dict, max_af: float = 0.01) -> bool:
    """
    Return True if position passes gnomAD-SV allele frequency filter.
    Keeps variants with allAf < max_af across all overlapping gnomAD-SV entries.
    Uses the entry with highest reciprocalOverlap as the most relevant match.
    Variants absent from gnomAD-SV (no gnomad block) are kept — absence
    does not mean common, particularly for small events below 1kb where
    gnomAD-SV has limited sensitivity.
    """
    gnomad_entries = pos.get('gnomad', [])
    if not gnomad_entries:
        return True
    best   = max(gnomad_entries, key=lambda x: x.get('reciprocalOverlap', 0))
    all_af = best.get('allAf', 0) or 0
    return float(all_af) < max_af


def filter_gnomad_af(input_path, output_path, csv_path, vcf_lookup, target_genes, max_af=0.01):
    """
    Filter positions to those with gnomAD-SV allAf < max_af and export CSV.
    Uses the gnomAD-SV entry with highest reciprocalOverlap as the
    representative population frequency for each variant.
    """
    total = 0
    kept  = 0
    rows  = []

    with gzip.open(input_path, 'rt') as f_in, \
         gzip.open(output_path, 'wt') as f_out:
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
            if not passes_gnomad_af(pos, max_af):
                continue

            chrom    = pos.get('chromosome', '')
            position = str(pos.get('position', ''))
            key      = f'{chrom}:{position}'
            record   = vcf_lookup.get(key, {})
            tx       = get_selected_transcript(pos, target_genes)

            kept += 1
            f_out.write(json.dumps(pos) + '\n')
            rows.append(build_row(pos, record, tx))

    if rows:
        with open(csv_path, 'w', newline='') as f_out:
            writer = csv.DictWriter(f_out, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)

    print('\n--- Step 5: gnomAD-SV AF < 0.01 ---')
    print(f'  Input positions:  {total}')
    print(f'  Kept:             {kept}')
    print(f'  Dropped:          {total - kept}')
    print(f'  Output JSON:      {output_path}')
    print(f'  Output CSV:       {csv_path}')


# ---------------------------------------------------------------------
# Step 5a: Extract positions and create VCF for AnnotSV
# ---------------------------------------------------------------------
def extract_positions_for_annotsv(json_path, original_vcf_path, output_vcf_path):
    """
    Extract positions from step 5 JSON and write a minimal VCF for AnnotSV.
    Uses the original VCF header and reconstructs records from JSON positions.
    """
    json_path         = os.path.abspath(json_path)
    original_vcf_path = os.path.abspath(original_vcf_path)
    output_vcf_path   = os.path.abspath(output_vcf_path)

    print(f'\n--- Step 5a: Create VCF for AnnotSV ---')

    # read original VCF header
    header_lines = []
    with gzip.open(original_vcf_path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                header_lines.append(line)
            else:
                break

    # build a position lookup from original VCF keyed by chrom:pos
    vcf_records = {}
    with gzip.open(original_vcf_path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 8:
                continue
            key = f'{fields[0]}:{fields[1]}'
            vcf_records[key] = line

    # extract positions from step 5 JSON and write matching VCF records
    written = 0
    missing = 0

    with gzip.open(json_path, 'rt') as f_in, \
         gzip.open(output_vcf_path, 'wt') as f_out:

        next(f_in)  # skip header

        # write VCF header
        for h in header_lines:
            f_out.write(h)

        for line in f_in:
            line = line.strip().rstrip(',')
            if not line or line in ('[]', ''):
                continue
            try:
                pos = json.loads(line)
            except json.JSONDecodeError:
                continue

            chrom    = pos.get('chromosome', '')
            position = str(pos.get('position', ''))
            key      = f'{chrom}:{position}'

            if key in vcf_records:
                f_out.write(vcf_records[key])
                written += 1
            else:
                missing += 1

    print(f'  Written:  {written} records')
    print(f'  Missing:  {missing} records (not found in original VCF)')
    print(f'  Output:   {output_vcf_path}')
    print(f'\n  >>> Upload {output_vcf_path} to https://www.lbgi.fr/AnnotSV/')
    print(f'  >>> Set genome build: GRCh38, annotation mode: full')
    print(f'  >>> Download TSV and save to: {os.path.dirname(output_vcf_path)}/')

# ---------------------------------------------------------------------
# Pipeline runner
# ---------------------------------------------------------------------
def get_sample_name(input_path):
    """Derive a sample folder name from the input filename."""
    base = os.path.basename(input_path)
    for suffix in ('.cnv_sv.vcf.annotated.json.gz', '.annotated.json.gz', '.json.gz'):
        if base.endswith(suffix):
            return base[: -len(suffix)]
    return base


def run_pipeline_for_file(input_file, gene_file, output_root):
    """Run pipeline steps 0-5 and 5a for a single input file."""
    # convert all top-level paths to absolute immediately
    input_file  = os.path.abspath(input_file)
    gene_file   = os.path.abspath(gene_file)
    output_root = os.path.abspath(output_root)

    sample_name   = get_sample_name(input_file)
    sample_outdir = os.path.join(output_root, sample_name)
    os.makedirs(sample_outdir, exist_ok=True)

    print('\n' + '=' * 70)
    print(f'Processing sample: {sample_name}')
    print(f'Input file:        {input_file}')
    print(f'Output folder:     {sample_outdir}')
    print('=' * 70)

    with open(gene_file, 'r') as f:
        target_genes = {line.strip() for line in f if line.strip()}
    print(f'Loaded {len(target_genes)} target genes from {gene_file}')

    original_vcf = input_file.replace('.cnv_sv.vcf.annotated.json.gz', '.cnv_sv.vcf.gz')

    f0      = os.path.join(sample_outdir, '0_vcf_lookup.json.gz')
    f1      = os.path.join(sample_outdir, '1_pass.json.gz')
    f2      = os.path.join(sample_outdir, '2_svlen.json.gz')
    f3      = os.path.join(sample_outdir, '3_cn.json.gz')
    f4      = os.path.join(sample_outdir, '4_gq.json.gz')
    f5_json = os.path.join(sample_outdir, '5_gnomad_af.json.gz')
    f5_csv  = os.path.join(sample_outdir, '5_gnomad_af.csv')
    f5a_vcf = os.path.join(sample_outdir, '5a_for_annotsv.vcf.gz')

    vcf_lookup = build_vcf_lookup(input_file, f0)
    filter_pass(input_file, f1)
    filter_svlen(f1, f2, vcf_lookup)
    filter_cn(f2, f3, vcf_lookup)
    filter_gq(f3, f4, vcf_lookup)
    filter_gnomad_af(f4, f5_json, f5_csv, vcf_lookup, target_genes)
    extract_positions_for_annotsv(f5_json, original_vcf, f5a_vcf)

    print(f'\nDone with {sample_name}.')
    print(f'Next: upload {f5a_vcf} to AnnotSV web interface, then run Part 2.\n')


def main():
    if len(sys.argv) < 3:
        print('Usage: python run_pipeline_sv_cnv_part1.py large_var_paths.txt rcc_genes.txt [output_root]')
        sys.exit(1)

    paths_file  = sys.argv[1]
    gene_file   = sys.argv[2]
    output_root = sys.argv[3] if len(sys.argv) > 3 else 'outputs'

    os.makedirs(output_root, exist_ok=True)

    with open(paths_file, 'r') as f:
        input_files = [line.strip() for line in f if line.strip()]

    print(f'Found {len(input_files)} file(s) to process.')

    for input_file in input_files:
        if not os.path.exists(input_file):
            print(f'\nWARNING: File not found, skipping: {input_file}')
            continue
        try:
            run_pipeline_for_file(input_file, gene_file, output_root)
        except Exception as e:
            print(f'\nERROR processing {input_file}: {e}')
            print('Continuing with next file...\n')

    print('\nAll files processed.')
    print('Next step: run AnnotSV on each 5a_for_annotsv.vcf.gz file,')
    print('then run run_pipeline_sv_cnv_part2.py.')


if __name__ == '__main__':
    main()
