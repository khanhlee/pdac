#!/usr/bin/env python3
"""Recompute the numbers reported in the manuscript from the derived tables in this repository.

Run from any directory (no raw data needed; about one minute):

    python verify_reported_numbers.py

For each reported value the script prints the value stated in the manuscript, the value
recomputed here, and OK when the two agree at the precision reported in the manuscript.
The exit status is 1 if any value differs.

Values marked "(read)" cannot be recomputed without the raw images and are read from the
output table of the script that computed them.
"""
import ast
import io
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent
SPOT = ROOT / "02_Visium_CORE28/track_B/CORE28_exploratory_comparators_by_spot.csv.gz"
SLE = ROOT / "03_Xenium_spatial/lineage_and_proximity/spatial_lineage_evidence"
VP = ROOT / "05_Phikon/Visium_embedding_pilot"
XP = ROOT / "05_Phikon/Xenium_embedding_pilot"
N_FAIL = 0


def check(label, reported, value, nd=3):
    """Compare a recomputed value with the reported one at `nd` decimals (strings: exact)."""
    global N_FAIL
    if isinstance(reported, (str, bool)):
        ok, shown, reported = (reported == value), str(value), str(reported)
    else:
        ok = abs(float(value) - float(reported)) <= 0.5 * 10 ** (-nd) + 1e-9
        shown = f"{float(value):,.{nd}f}"
        reported = f"{float(reported):,.{nd}f}"
    N_FAIL += not ok
    print(f"  {'OK  ' if ok else 'DIFF'}  {label:<62} reported {reported:>12}   recomputed {shown:>12}")


def heading(text):
    print(f"\n{text}\n" + "-" * len(text))


# --------------------------------------------------------------------------------------------
heading("Supplementary Table S1 - CORE28 gene panels")
tree = ast.parse((ROOT / "08_REPRODUCIBLE_CODE/source/scripts/pdac_ies_score_core28_visium_modules.py").read_text())
panels = next(ast.literal_eval(n.value) for n in tree.body
              if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "EXPECTED")
S1 = {"CAF": "FAP, IL1R1, INHBA, ITGA11, PDGFRA, PDPN",
      "ECM": "ASPN, COL11A1, COL12A1, COL1A1, COL1A2, COL3A1, COL6A1, COL6A2, CTHRC1, DPT",
      "IMMUNE": "BANK1, CD163, CD22, CD3E, CD3G, CSF1R, CYTIP, GNLY, IL7R, ITGAX, MS4A1, PTPRC"}
for module, genes in S1.items():
    check(f"{module} genes (scoring script)", genes, ", ".join(panels[module]))

# --------------------------------------------------------------------------------------------
heading("Section 3.1, Table 1, Figure 2 - UMI-adjusted partial Spearman (Visium)")
spots = pd.read_csv(SPOT, low_memory=False)
spots = spots[spots.spot_has_nonzero_library.astype(bool)]
PAIRS = {"CAF–ECM": ("S_CAF_logCP10k_mean", "S_ECM_logCP10k_mean"),
         "CAF–immune": ("S_CAF_logCP10k_mean", "S_IMMUNE_logCP10k_mean"),
         "ECM–immune": ("S_ECM_logCP10k_mean", "S_IMMUNE_logCP10k_mean")}


def partial_spearman(g, x, y, z="spot_total_UMI_from_X"):
    r = g[[x, y, z]].rank().corr()
    rxy, rxz, ryz = r.loc[x, y], r.loc[x, z], r.loc[y, z]
    return (rxy - rxz * ryz) / np.sqrt((1 - rxz ** 2) * (1 - ryz ** 2))


rows = []
for (cohort, name), g in spots.groupby(["cohort", "sample_name"], sort=False):
    row = {"cohort": cohort, "section": name, "spots": len(g)}
    for m in ("CAF", "ECM", "IMMUNE"):
        row[f"{m}_detected_pct"] = 100 * (g[f"n_detected_{m}_marker_genes"] > 0).mean()
    for pair, (x, y) in PAIRS.items():
        row[pair] = partial_spearman(g, x, y)
    rows.append(row)
sec = pd.DataFrame(rows)

TABLE1 = [("GSE272362", 10, 35458, 0.368, 0.083, 0.079),
          ("GSE274103", 5, 23436, 0.415, 0.043, 0.039),
          ("GSE235315", 7, 25435, 0.399, 0.018, 0.027),
          ("Overall", 22, 84329, 0.406, 0.045, 0.064)]
for cohort, n_sec, n_spot, *medians in TABLE1:
    sub = sec if cohort == "Overall" else sec[sec.cohort == cohort]
    check(f"Table 1 {cohort}: sections", n_sec, len(sub), 0)
    check(f"Table 1 {cohort}: spots", n_spot, sub.spots.sum(), 0)
    for pair, med in zip(PAIRS, medians):
        check(f"Table 1 {cohort}: median {pair}", med, sub[pair].median())
check("CAF–ECM range, minimum", 0.202, sec["CAF–ECM"].min())
check("CAF–ECM range, maximum", 0.585, sec["CAF–ECM"].max())
for pair, n_pos in zip(PAIRS, (22, 15, 15)):
    check(f"{pair}: sections with positive correlation (of 22)", n_pos, (sec[pair] > 0).sum(), 0)
for name, vals in {"SS1945070_processed": (0.471, 0.175, 0.145),
                   "SS2002154_processed": (0.213, -0.147, -0.351)}.items():
    r = sec.set_index("section").loc[name]
    for pair, v in zip(PAIRS, vals):
        check(f"Figure 2C {name.split('_')[0]}: {pair}", v, r[pair])
for cohort, chosen in {"GSE272362": "sample_2", "GSE274103": "p4", "GSE235315": "SS1923404_processed"}.items():
    sub = sec[sec.cohort == cohort]
    dist = (sub["CAF–ECM"] - sub["CAF–ECM"].median()).abs()
    closest = sub.section[dist <= dist.min() + 1e-9].tolist()
    check(f"Figure 2A section closest to {cohort} median CAF–ECM", chosen,
          chosen if chosen in closest else "/".join(closest))
    if len(closest) > 1:
        print(f"  info  {' and '.join(closest)} are equally close to the median of an even number of sections")

heading("Supplementary Table S2 - marker detection (%) and UMI-adjusted correlations by section")
S2 = """section,spots,CAF,ECM,IMMUNE,CAF–ECM,CAF–immune,ECM–immune
sample_0,3530,84.6,100.0,52.7,0.242,0.008,0.062
sample_1,3526,92.9,100.0,73.4,0.202,-0.011,-0.021
sample_2,2714,60.5,99.0,60.9,0.369,0.082,0.092
sample_3,2777,83.5,100.0,54.8,0.466,0.121,0.117
sample_4,3642,99.4,100.0,96.2,0.506,0.118,0.067
sample_5,4118,77.8,100.0,52.2,0.221,0.018,0.047
sample_6,4354,85.8,99.1,84.8,0.528,-0.054,-0.109
sample_7,3621,69.1,100.0,63.8,0.368,0.084,0.139
sample_8,3397,92.3,100.0,56.2,0.585,0.150,0.182
sample_9,3779,66.5,97.7,53.5,0.325,0.121,0.211
p1,4987,83.7,99.6,80.3,0.413,-0.037,-0.010
p2,4380,94.9,100.0,96.0,0.439,0.100,0.109
p3,4134,92.6,100.0,72.6,0.421,0.048,0.039
p4,4983,79.2,99.8,52.5,0.415,0.043,0.074
p5,4952,95.8,100.0,69.1,0.334,-0.023,-0.080
SS2021309_processed,3468,72.9,99.7,72.5,0.548,0.123,0.139
SS2005094_processed,3582,94.1,100.0,98.4,0.351,0.018,0.027
SS2002154_processed,3168,95.7,100.0,67.5,0.213,-0.147,-0.351
SS1960050_processed,4649,70.3,99.3,83.7,0.502,-0.119,-0.196
SS1945070_processed,4373,87.5,99.6,79.5,0.471,0.175,0.145
SS1923404_processed,2248,86.6,100.0,91.2,0.399,-0.251,-0.377
SS1905133_processed,3947,99.0,100.0,94.0,0.360,0.049,0.142
"""
s2 = pd.read_csv(io.StringIO(S2)).set_index("section")
calc = sec.set_index("section")
n_ok = 0
for name, rep in s2.iterrows():
    for col, nd in [("spots", 0), ("CAF", 1), ("ECM", 1), ("IMMUNE", 1),
                    ("CAF–ECM", 3), ("CAF–immune", 3), ("ECM–immune", 3)]:
        val = calc.loc[name, col if nd != 1 else f"{col}_detected_pct"]
        before = N_FAIL
        if abs(val - rep[col]) > 0.5 * 10 ** (-nd) + 1e-9:
            check(f"Table S2 {name} {col}", rep[col], val, nd)
        n_ok += N_FAIL == before
print(f"  {n_ok} of {s2.size} Table S2 values agree at the displayed precision")

# --------------------------------------------------------------------------------------------
heading("Section 3.2, Figure 3C, Supplementary Table S4 - radial term vs RCTD tumor-epithelial weight")
with tempfile.TemporaryDirectory() as tmp:
    subprocess.run([sys.executable,
                    str(ROOT / "08_REPRODUCIBLE_CODE/source/scripts/pdac_ies_radial_vs_rctd_tumor_epithelium.py"),
                    "--root", str(ROOT), "--outdir", tmp], check=True, stdout=subprocess.DEVNULL)
    long = pd.read_csv(Path(tmp) / "radial_vs_RCTD_tumor_epithelium_by_section.csv")
rad = long.pivot(index="sample_name", columns="centroid",
                 values="spearman_rho_distance_vs_tumor_epithelial_weight")
rad["n"] = long[long.centroid == "unweighted"].set_index("sample_name").n_spots
S4 = {"sample_0": (3530, -0.055, -0.203), "sample_1": (3526, -0.027, -0.001),
      "sample_2": (2714, -0.030, -0.087), "sample_3": (2777, -0.178, -0.302),
      "sample_4": (3642, -0.458, -0.430), "sample_5": (4118, -0.314, -0.410),
      "sample_6": (4354, -0.211, -0.451), "sample_7": (3621, -0.113, -0.201),
      "sample_8": (3397, 0.146, -0.195), "sample_9": (3779, 0.144, 0.060)}
rcol = {"n": "n", "unw": "unweighted", "umi": "UMI_weighted"}
for name, (n, unw, umi) in S4.items():
    check(f"Table S4 {name}: spots", n, rad.loc[name, rcol["n"]], 0)
    check(f"Table S4 {name}: unweighted centroid", unw, rad.loc[name, rcol["unw"]])
    check(f"Table S4 {name}: UMI-weighted centroid", umi, rad.loc[name, rcol["umi"]])
check("Spots, total", 35458, rad[rcol["n"]].sum(), 0)
check("Median rho, unweighted centroid", -0.084, rad[rcol["unw"]].median())
check("Median rho, UMI-weighted centroid", -0.202, rad[rcol["umi"]].median())
check("Negative sections, unweighted (of 10)", 8, (rad[rcol["unw"]] < 0).sum(), 0)
check("Negative sections, UMI-weighted (of 10)", 9, (rad[rcol["umi"]] < 0).sum(), 0)

# --------------------------------------------------------------------------------------------
heading("Section 3.3, Table 2, Figure 4 - Xenium marker evidence and proximity")
TABLE2 = {"primary": (190965, 22040, 9466, 3562, 9266, 44.7, 20.6, 97.1),
          "external": (235099, 71957, 4250, 1094, 4038, 69.4, 24.8, 182.3)}
for ds, (n, n_epi, n_t, n_cd8, n_q, med, q1, q3) in TABLE2.items():
    c = pd.read_csv(SLE / f"{ds}_provisional_lineage_spatial.csv.gz", low_memory=False)
    epi = c.epithelial_provisional.astype(bool).to_numpy()
    t = c.T_lineage_provisional.astype(bool).to_numpy()
    query = t & ~epi
    xy = c[["x_centroid_source", "y_centroid_source"]].to_numpy(float)
    dist, _ = cKDTree(xy[epi]).query(xy[query])
    check(f"Table 2 {ds}: segmented cells", n, len(c), 0)
    check(f"Table 2 {ds}: epithelial-marker evidence", n_epi, epi.sum(), 0)
    check(f"Table 2 {ds}: T-lineage evidence", n_t, t.sum(), 0)
    check(f"Table 2 {ds}: CD8-marker evidence", n_cd8, c.CD8_T_provisional.astype(bool).sum(), 0)
    check(f"Table 2 {ds}: T-lineage cells eligible for distance", n_q, query.sum(), 0)
    check(f"Table 2 {ds}: nearest epithelial distance, median (um)", med, np.median(dist), 1)
    check(f"Table 2 {ds}: Q1 (um)", q1, np.quantile(dist, 0.25), 1)
    check(f"Table 2 {ds}: Q3 (um)", q3, np.quantile(dist, 0.75), 1)

grid = pd.read_csv(SLE / "proximity_exploratory/Xenium_100um_grid_lineage_counts.csv.gz")
check("Grid eligibility = >=20 cells with >=20 transcripts", True,
      bool((grid.eligible_grid_qc.astype(bool) == (grid.n_depth20 >= 20)).all()))
for ds, rho_all, rho_d20 in [("primary", -0.504, -0.506), ("external", -0.510, -0.509)]:
    g = grid[(grid.dataset == ds) & grid.eligible_grid_qc.astype(bool)]
    check(f"Grid rho {ds}: all-cell denominators", rho_all,
          g.epi_fraction_all.corr(g.t_fraction_all, method="spearman"))
    check(f"Grid rho {ds}: T fraction over cells >=20 transcripts", rho_d20,
          g.epi_fraction_all.corr(g.t_fraction_depth20, method="spearman"))

reg = pd.read_csv(ROOT / "03_Xenium_spatial/registration/Xenium_HE_registration_summary.csv").set_index("dataset")
for ds, inside, total in [("primary", 190964, 190965), ("external", 235094, 235099)]:
    check(f"Centroids within H&E bounds, {ds} (read)", inside, reg.loc[ds, "n_inside_he"], 0)
    check(f"Centroids total, {ds} (read)", total, reg.loc[ds, "n_cells"], 0)

heading("Supplementary Table S3 - availability of rule-defining markers")
avail = pd.read_csv(ROOT / "03_Xenium_spatial/lineage_and_proximity/Xenium_extended_marker_availability.csv")
avail = avail.set_index(["dataset", "gene"]).measured.astype(bool)
S3 = {"EPCAM": (True, True), "KRT7": (True, False), "SOX9": (False, True), "CEACAM6": (False, True),
      "CD3D": (True, True), "CD3E": (True, True), "TRAC": (True, False), "CD2": (True, True),
      "CD247": (True, True), "CD8A": (True, True), "CD8B": (False, True)}
for gene, (p, e) in S3.items():
    check(f"{gene}: measured in primary / external",
          f"{p}/{e}", f"{bool(avail[('primary', gene)])}/{bool(avail[('external', gene)])}")

# --------------------------------------------------------------------------------------------
heading("Sections 2.4, 3.4, Figures 5-6 - H&E image manifest and Phikon")
man = pd.read_csv(ROOT / "01_QC_and_registration/Visium_and_image_audit/Phikon_22sample_corrected_source_manifest.csv")
check("Image-source manifest entries", 22, len(man), 0)
check("Passed automated geometric checks", 18,
      (man.registration_status == "PASS_AUTOMATED_GEOMETRY_CHECK_REVIEW_LANDMARKS").sum(), 0)
check("Ambiguous image matches", 4, man.registration_status.str.startswith("AMBIGUOUS").sum(), 0)
check("Landmark review completed (any)", False, bool((man.landmark_review != "PENDING").any()))
um = 224 / man.tissue_hires_scalef * (55.0 / man.spot_diameter_fullres)  # Visium spot = 55 um
print(f"  info  224-px patch side across the 22 sections: {um.min():.0f}-{um.max():.0f} um "
      f"(reported: approximately 740-880 um)")

tiles = pd.read_csv(ROOT / "05_Phikon/tile_preparation/Phikon_all_tiles_with_provisional_QC.csv")
kept = tiles.qc_stain_pass.astype(bool) & tiles.qc_spot_present.astype(bool)
check("Patches passing stain check and overlapping >=1 spot", 979, kept.sum(), 0)
print(f"  info  {len(tiles):,} candidate patches; stained_fraction of retained patches >= "
      f"{tiles.stained_fraction[tiles.qc_stain_pass.astype(bool)].min():.3f}, of rejected patches <= "
      f"{tiles.stained_fraction[~tiles.qc_stain_pass.astype(bool)].max():.3f}")
meta = pd.read_csv(VP / "Phikon_979tiles_metadata.csv")
check("Embedded patches = retained patches", True, set(meta.tile_id) == set(tiles.tile_id[kept]))
emb = np.load(VP / "Phikon_979tiles_768features.npy")
per = meta.groupby("sample_index").size()
check("Patches embedded", 979, len(meta), 0)
check("Embedding matrix rows", 979, emb.shape[0], 0)
check("Embedding dimensions", 768, emb.shape[1], 0)
check("Sections with patches", 22, len(per), 0)
check("Patches per section, minimum", 32, per.min(), 0)
check("Patches per section, maximum", 62, per.max(), 0)

xm = pd.read_csv(XP / "embedding_full_pilot/Xenium_multiscale_embedding_metadata.csv")
xe = np.load(XP / "embedding_full_pilot/Xenium_multiscale_embeddings.npy")
xe = xe / np.linalg.norm(xe, axis=1, keepdims=True)
check("Multiscale locations, primary", 25, xm[xm.dataset == "primary"].center_id.nunique(), 0)
check("Multiscale locations, external", 22, xm[xm.dataset == "external"].center_id.nunique(), 0)
check("Field widths (um)", "50/112/224", "/".join(map(str, sorted(xm.field_um.unique()))))
for ds, med in [("primary", 0.592), ("external", 0.645)]:
    cos = []
    for _, g in xm[xm.dataset == ds].groupby("center_id"):
        i50, i224 = g.index[g.field_um == 50][0], g.index[g.field_um == 224][0]
        cos.append(float(xe[i50] @ xe[i224]))
    check(f"Median 50-vs-224-um cosine similarity, {ds}", med, np.median(cos))
bg = xm.groupby("center_id").background_fraction.max()
for ds, centers, limit in [("primary", ["primary_014", "primary_015", "primary_018"], 0.4),
                           ("external", ["external_013", "external_015", "external_026"], 2.8)]:
    check(f"Figure 6 {ds}: max background of shown fields (%) <= {limit}", True,
          bool(round(100 * bg[centers].max(), 1) <= limit))

print("\n" + ("All checked values agree with the manuscript." if N_FAIL == 0
              else f"{N_FAIL} value(s) differ from the manuscript."))
sys.exit(1 if N_FAIL else 0)
