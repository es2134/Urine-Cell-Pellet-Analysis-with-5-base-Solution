import gzip
import os

def reformat_cx_report(input_file, output_file, min_coverage=1):
        
    keep_chr = set([f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"])
    
    sites = []
    total_lines = 0
    
    with gzip.open(input_file, "rt") as f:
        for line in f:
            total_lines += 1
            fields = line.strip().split("\t")
            
            chr_   = fields[0]
            pos    = fields[1]
            strand = fields[2]
            mC     = int(fields[3])
            C      = int(fields[4])
            
            # Standard chromosomes only
            if chr_ not in keep_chr:
                continue
            
            # Column 4 = sum of mC + C, column 5 = mC as is
            N = mC + C
            
            if N < min_coverage:
                continue
            
            sites.append(f"{chr_}\t{pos}\t{N}\t{mC}\n")
    
    print(f"  Total lines read: {total_lines:,}")
    print(f"  Sites kept:       {len(sites):,}")
    
    with open(output_file, "w") as out:
        out.writelines(sites)
    
    print(f"  Done: {output_file}\n")


# Find all CG_only files from the bash script output
cg_only_dir = "./CG_only"
out_dir     = "./methylation"

os.makedirs(out_dir, exist_ok=True)

# Get all CG_only files
input_files = sorted([
    os.path.join(cg_only_dir, f)
    for f in os.listdir(cg_only_dir)
    if f.endswith(".CG_only.CX_report.txt.gz")
])

if not input_files:
    print(f"No CG_only files found in {cg_only_dir}")
    exit(1)

print(f"Found {len(input_files)} files to process\n")

for i, input_file in enumerate(input_files):
    sample = os.path.basename(input_file).replace(".CG_only.CX_report.txt.gz", "")
    output_file = os.path.join(out_dir, f"{sample}.methylation.txt")
    
    print(f"[{i+1}/{len(input_files)}] {sample}")
    
    reformat_cx_report(
        input_file   = input_file,
        output_file  = output_file,
        min_coverage = 1
    )

print(f"Output in: {out_dir}")
