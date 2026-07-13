#import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist

# =============================================================================
# PARAMETERS
# =============================================================================

dmr_file = "/home/es2134/5-base-analysis/methylation/run2/results/DMRs_all.csv"
data_dir = "/home/es2134/5-base-analysis/methylation/run2/methylation_autosomes"
out_dir  = "/home/es2134/5-base-analysis/methylation/run2/results/plots"
top_n    = 20
z_sat    = 3.0

os.makedirs(out_dir, exist_ok=True)

# Sample5_case (ACED-CAM-0206) excluded as outlier
samples = {
    "Sample1_case":  "ACED-CAM-0026a.methylation.txt",
    "Sample4_case":  "ACED-CAM-014a.methylation.txt",
    "Sample7_case":  "ACED-CAM-0236.methylation.txt",
    "Sample8_case":  "ACED-CAM-028a.methylation.txt",
    "Sample9_case":  "ACED-CAM-029a.methylation.txt",
    "Sample2_cont":  "ACED-CAM-0033a.methylation.txt",
    "Sample6_cont":  "ACED-CAM-021a.methylation.txt",
    "Sample10_cont": "ACED-CAM-030a.methylation.txt",
    "Sample11_cont": "ACED-CAM-032a.methylation.txt"
#    "Sample5_case": "ACED-CAM-0206.methylation.txt",
}

control_samples = ["Sample2_cont", "Sample6_cont", "Sample10_cont", "Sample11_cont"]
case_samples    = ["Sample1_case", "Sample4_case", "Sample7_case",
                   "Sample8_case", "Sample9_case"] 
# "Sample5_case"]
col_order       = case_samples + control_samples

# =============================================================================
# STEP 1: Load DMRs and select top N
# =============================================================================

dmrs = pd.read_csv(dmr_file)
dmrs["abs_diff"] = dmrs["diff.Methy"].abs()
dmrs = dmrs.nlargest(top_n, "abs_diff").reset_index(drop=True)
dmrs = dmrs.sort_values("diff.Methy", ascending=True).reset_index(drop=True)
dmrs["dmr_id"] = range(len(dmrs))
dmrs["label"]  = (
    dmrs["chr"] + ":" +
    dmrs["start"].astype(str) + "-" +
    dmrs["end"].astype(str) + " " +
    dmrs["diff.Methy"].apply(lambda x: "hyper" if x > 0 else "hypo")
)

print(f"  Top {top_n} DMRs selected")
print(f"  Hypo: {(dmrs['diff.Methy'] < 0).sum()}  Hyper: {(dmrs['diff.Methy'] > 0).sum()}")

# =============================================================================
# STEP 2: Build DMR interval index
# =============================================================================

dmr_intervals = {}
for chr_ in dmrs["chr"].unique():
    sub = dmrs[dmrs["chr"] == chr_]
    idx = pd.IntervalIndex.from_arrays(sub["start"], sub["end"], closed="both")
    dmr_intervals[chr_] = (idx, sub["dmr_id"].values)

def assign_dmr(dt, dmr_intervals):
    results = []
    for chr_, (idx, dmr_ids) in dmr_intervals.items():
        sub = dt[dt["chr"] == chr_]
        if len(sub) == 0:
            continue
        locs = idx.get_indexer(sub["pos"])
        mask = locs >= 0
        if mask.sum() == 0:
            continue
        matched = sub[mask].copy()
        matched["dmr_id"] = dmr_ids[locs[mask]]
        results.append(matched)
    if not results:
        return pd.DataFrame()
    return pd.concat(results, ignore_index=True)

# =============================================================================
# STEP 3: Load each sample and compute mean methylation per DMR
# =============================================================================
meth_dict = {}

for name, fname in samples.items():
    print(f"  {name}")
    dt = pd.read_csv(
        os.path.join(data_dir, fname),
        sep    = "\t",
        header = None,
        names  = ["chr", "pos", "N", "X"],
        dtype  = {"chr": str, "pos": int, "N": int, "X": int}
    )
    dt["methylation"] = dt["X"] / dt["N"]
    matched = assign_dmr(dt, dmr_intervals)
    if len(matched) == 0:
        meth_dict[name] = [np.nan] * top_n
        continue
    means = matched.groupby("dmr_id")["methylation"].mean()
    meth_dict[name] = [means.get(i, np.nan) for i in range(top_n)]

# =============================================================================
# STEP 4: Build matrix and z-score against controls
# =============================================================================

meth_df      = pd.DataFrame(meth_dict, index=dmrs["label"])[col_order]
control_mean = meth_df[control_samples].mean(axis=1)
control_std  = meth_df[control_samples].std(axis=1).replace(0, np.nan)
z_matrix     = meth_df.subtract(control_mean, axis=0).divide(control_std, axis=0)
z_matrix     = z_matrix.clip(-z_sat, z_sat)

# =============================================================================
# STEP 5: Hierarchical clustering of rows
# =============================================================================

z_clean     = z_matrix.dropna()
row_linkage = linkage(pdist(z_clean.values, metric="euclidean"), method="ward")
row_order   = leaves_list(row_linkage)
z_clustered = z_clean.iloc[row_order]

# =============================================================================
# STEP 6: Plot
# =============================================================================

n_rows     = len(z_clustered)
n_cols     = len(col_order)
fig_height = max(8, n_rows * 0.35)

fig = plt.figure(figsize=(12, fig_height + 2.5))

gs = gridspec.GridSpec(
    3, 1,
    height_ratios = [1.2, 0.4, n_rows],
    hspace        = 0.08
)

ax_title = fig.add_subplot(gs[0])
ax_top   = fig.add_subplot(gs[1])
ax_main  = fig.add_subplot(gs[2])

# --- Title and subtitle ---
ax_title.axis("off")
ax_title.text(
    0.5, 0.70,
    "DMR Methylation Heatmap (Z-scored vs Controls)",
    ha="center", va="center",
    fontsize=13, fontweight="bold",
    transform=ax_title.transAxes
)
ax_title.text(
    0.5, 0.25,
    # "Sample5_case excluded as an outlier",
    "Filtered sites excluding Sample5_case",
    ha="center", va="center",
    fontsize=9, color="grey",
    transform=ax_title.transAxes
)

# --- Annotation bar — match heatmap width exactly ---
group_colors = (
    ["#B22222"] * len(case_samples) +
    ["#4682B4"] * len(control_samples)
)
for i, color in enumerate(group_colors):
    ax_top.add_patch(plt.Rectangle((i - 0.5, 0), 1, 1, color=color))

ax_top.set_xlim(-0.5, n_cols - 0.5)
ax_top.set_ylim(0, 1)
ax_top.set_xticks([])
ax_top.set_xticklabels([])
ax_top.set_yticks([])

case_patch    = mpatches.Patch(color="#B22222", label="Case")
control_patch = mpatches.Patch(color="#4682B4", label="Control")
ax_top.legend(
    handles        = [case_patch, control_patch],
    loc            = "center right",
    bbox_to_anchor = (1.12, 0.5),
    fontsize       = 9
)

# --- Heatmap ---
im = ax_main.imshow(
    z_clustered.values,
    aspect        = "auto",
    cmap          = "RdBu_r",
    vmin          = -z_sat,
    vmax          = z_sat,
    interpolation = "nearest"
)

ax_main.set_xticks(np.arange(n_cols))
ax_main.set_xticklabels(col_order, rotation=45, ha="right", fontsize=9)
ax_main.set_yticks(np.arange(n_rows))
ax_main.set_yticklabels(z_clustered.index, fontsize=8)
ax_main.set_xlabel("Sample", fontsize=10)

cbar = plt.colorbar(im, ax=ax_main, fraction=0.02, pad=0.04)
cbar.set_label("Z-score\n(vs control mean)", fontsize=9)
cbar.set_ticks([-z_sat, 0, z_sat])
cbar.set_ticklabels([f"≤{-z_sat}", "0", f"≥{z_sat}"])

# =============================================================================
# STEP 7: Save
# =============================================================================

png_path = os.path.join(out_dir, "DMR_heatmap_filtered_no_Sample5.png")
svg_path = os.path.join(out_dir, "DMR_heatmap_filtered_no_Sample5.svg")

plt.savefig(png_path, dpi=150, bbox_inches="tight")
plt.savefig(svg_path, bbox_inches="tight")
plt.close()

print(f"\nDone!")
print(f"  PNG: {png_path}")
print(f"  SVG: {svg_path}")
