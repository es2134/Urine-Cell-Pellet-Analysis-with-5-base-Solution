import os

data_dir = "/home/es2134/5-base-analysis/methylation/run1/methylation"
out_dir  = "/home/es2134/5-base-analysis/methylation/run1/methylation_autosomes"

os.makedirs(out_dir, exist_ok=True)

keep_chr = set([f"chr{i}" for i in range(1, 23)])

files = [f for f in os.listdir(data_dir) if f.endswith(".methylation.txt")]

print(f"Found {len(files)} files\n")

for i, fname in enumerate(sorted(files)):
    infile  = os.path.join(data_dir, fname)
    outfile = os.path.join(out_dir, fname)
    
    kept  = 0
    total = 0
    
    with open(infile) as f, open(outfile, "w") as out:
        for line in f:
            total += 1
            if line.split("\t")[0] in keep_chr:
                out.write(line)
                kept += 1
    
    print(f"[{i+1}/{len(files)}] {fname}")
    print(f"  {total:,} → {kept:,} sites kept\n")

print(f"Autosome-only files in: {out_dir}")
