# PDAC CORE28 spatial analysis: code and derived data

Code and derived (processed) tables supporting the manuscript on CAF–ECM coupling and stromal–immune
associations in pancreatic ductal adenocarcinoma (PDAC), based on public Visium, Xenium and H&E data.
This repository contains the analysis code and the tables needed to check the numbers reported in the
manuscript. It does not contain raw data, rendered figure images or figure-layout code.

## Check the reported numbers

```bash
conda env create -f environment.yml
conda activate pdac-core28
python verify_reported_numbers.py
```

`verify_reported_numbers.py` needs no raw data and runs in about one minute. It recomputes the values
reported in the text, Tables 1–2, Supplementary Tables S1–S4 and the figure legends from the tables in
this repository. For each value it prints the reported number, the recomputed number and `OK` or
`DIFF`. The numbers of Xenium cell centroids within the H&E image bounds are read from the output
table of `check_registration.py`, because recomputing them requires the raw H&E images; they are
marked `(read)`.

The two scripts that produce the Visium association table and the radial-term evaluation can also be
rerun directly:

```bash
python 08_REPRODUCIBLE_CODE/source/scripts/make_Figure2_CORE28_UMI_adjusted_associations.py --outdir out/fig2
python 08_REPRODUCIBLE_CODE/source/scripts/pdac_ies_radial_vs_rctd_tumor_epithelium.py --root . --outdir out/radial
```

## Naming

- Many files and scripts carry the prefix `IES` or `pdac_ies_` for historical reasons. Files labelled
  "IES CORE28" contain the CORE28 module analyses reported in the manuscript. The modules were
  analyzed separately; **no composite immune-exclusion score (IES) was used for primary inference.**
  The earlier composite is evaluated only in Section 3.2, Figure 3 and Supplementary Table S4.
- In file and column names, "tile" means an H&E patch and "slide" means a tissue section.
- "Primary" and "external" identify the two Xenium datasets only; they do not indicate tumor site or
  a validation design.

## Data sources (not redistributed here)

| Dataset | Use | Source |
|---|---|---|
| GSE272362 (10 primary-tumor Visium sections) | CORE28 module scores | GEO; processed spot-level data from the authors' Zenodo record |
| GSE272362 RCTD cell-state weights (15 states, full mode) | Section 3.2, Figure 3, Supplementary Table S4 | Author-released, Zenodo [10.5281/zenodo.10712047](https://doi.org/10.5281/zenodo.10712047) |
| GSE274103 (5 Visium sections) | CORE28 module scores | GEO |
| GSE235315 (7 Visium sections) | CORE28 module scores | GEO |
| 10x Genomics Xenium human pancreatic cancer, FFPE (Multi-Tissue and Cancer Panel plus add-on, 474 genes): "primary" | Section 3.3, Figure 4, Table 2; Figure 6 | 10x Genomics public datasets |
| 10x Genomics Xenium human pancreatic ductal adenocarcinoma, FFPE (Immuno-Oncology Panel, 380 genes): "external" | Section 3.3, Figure 4, Table 2; Figure 6 | 10x Genomics public datasets |
| Phikon (`owkin/phikon`) | H&E patch embeddings (Section 3.4) | Hugging Face |

Scripts that read raw data use placeholders for local folders: `<PDAC_DATA_ROOT>` (downloaded GEO and
10x datasets), `<PROJECT_ROOT>` (working folder of the original pipeline) and `<LOCAL_DIR>` (other
local folders). Set them to your local copies before running. The placeholders also appear in
path/provenance columns of some tables, where they are informational only.

## Manuscript item → source data → code

Paths are relative to the repository root.

### Visium (Sections 2.2, 3.1)

| Manuscript item | Source data | Code |
|---|---|---|
| Supplementary Table S1: CORE28 gene panels (6 CAF, 10 ECM, 12 immune genes) | gene lists in the scoring script | `08_REPRODUCIBLE_CODE/source/scripts/pdac_ies_score_core28_visium_modules.py` |
| CORE28 module scores for 84,329 spots in 22 sections (mean log1p CP10k) | `02_Visium_CORE28/track_B/CORE28_exploratory_comparators_by_spot.csv.gz` (spot coordinates `x`, `y`; total UMI; `S_CAF/ECM/IMMUNE_logCP10k_mean`; detected genes per module) | `pdac_ies_score_core28_visium_modules.py` (needs raw counts); table assembled by `pdac_tracks.py` (`track_b`) |
| Section 3.1, Table 1, Figure 2B, 2C: within-section UMI-adjusted partial Spearman correlations | `02_Visium_CORE28/Figure2_CAF_ECM_Immune/PDAC_22sample_CORE28_UMI_adjusted_associations_long.csv` | `make_Figure2_CORE28_UMI_adjusted_associations.py` |
| Figure 2A, 2C module maps | spot table above (`x`, `y`, module scores) | — |
| Supplementary Table S2: marker detection by section | spot table above (percentage of spots with `n_detected_*_marker_genes` > 0) and the association table | `verify_reported_numbers.py` |
| Supplementary Figure S1: marker detection heatmaps | rendered report `09_RENDERED_REPORTS/rmd/PDAC_cell_annotation/02_PDAC_Cell_Annotation_revised.html` | `08_REPRODUCIBLE_CODE/source/rmd/PDAC_cell_annotation/02_PDAC_Cell_Annotation_revised.Rmd` (needs the integrated expression object) |

The spot table produced by `track_b` also contained exploratory scaled and combined-module columns
that are not used in the manuscript. They were removed from the deposited table.

### Composite score evaluation (Sections 2.3, 3.2)

| Manuscript item | Source data | Code |
|---|---|---|
| Section 3.2, Figure 3C, Supplementary Table S4: distance from the unweighted or UMI-weighted section centroid vs RCTD tumor-epithelial weight (10 GSE272362 sections, 35,458 spots) | `02_Visium_CORE28/IES_radial_vs_RCTD/` | `08_REPRODUCIBLE_CODE/source/scripts/pdac_ies_radial_vs_rctd_tumor_epithelium.py` |
| Figure 3B, 3C: spot-level RCTD weights | `06_External_signatures/GSE272362/rctd_fullfinal_spot_weights.csv.gz` (cell-state names: `rctd_fullfinal_celltype_name_map.csv`) | — |
| Figure 3D: mean RCTD weights of the 15 cell states per section | `06_External_signatures/GSE272362/rctd_fullfinal_sample_mean_weights.csv` | — |
| Section 2.3: definition of the earlier composite; provenance of Phikon dimensions 628 and 665 | `90_HISTORICAL_NOT_FOR_PRIMARY_INFERENCE/original_notebooks/PDAC_jupyter_include sensitivity.ipynb` | historical notebook (see below) |

### Xenium (Sections 2.2, 3.3)

| Manuscript item | Source data | Code |
|---|---|---|
| Supplementary Table S3: availability of rule-defining markers | `03_Xenium_spatial/lineage_and_proximity/Xenium_extended_marker_availability.csv` | `03_Xenium_spatial/lineage_and_proximity/audit_marker_expression.py` (needs raw Xenium output) |
| Table 2, Figure 4A, 4B: cell-level marker-evidence calls and counts | `…/spatial_lineage_evidence/{primary,external}_provisional_lineage_spatial.csv.gz`; `…/Xenium_lineage_evidence_depth_sensitivity.csv` | `map_lineage_evidence.py` |
| Table 2: nearest epithelial-marker-positive cell distances (44.7 and 69.4 µm) | cell-level tables above; `…/proximity_exploratory/Xenium_T_evidence_to_epithelial_proximity_summary.csv` | `trackC_xenium_spatial_proximity_audit.py` |
| Section 3.3, Figure 4C, 4D and legend: 100-µm grid correlations | `…/proximity_exploratory/Xenium_100um_grid_lineage_counts.csv.gz` | `trackC_xenium_spatial_proximity_audit.py` |
| Section 3.3, Figure 4E: cell centroids within the H&E image bounds | `03_Xenium_spatial/registration/Xenium_HE_registration_summary.csv` | `03_Xenium_spatial/registration/check_registration.py` (needs raw Xenium output and H&E) |
| Figure 4F: local fields | field coordinates in `03_Xenium_spatial/registration/local_landmark_QC/local_registration_review.csv` | — |

`…` = `03_Xenium_spatial/lineage_and_proximity/spatial_lineage_evidence`.

### H&E and Phikon (Sections 2.4, 3.4)

| Manuscript item | Source data | Code |
|---|---|---|
| Visium H&E image-source manifest (22 entries: 18 passed automated geometric checks, 4 ambiguous) | `01_QC_and_registration/Visium_and_image_audit/Phikon_22sample_corrected_source_manifest.csv` | `08_REPRODUCIBLE_CODE/source/submission/scripts/pdac_build_visium_histology_manifest.py` (needs raw images) |
| Patch QC and retention (1,144 candidate patches; 979 retained, 32–62 per section) | `05_Phikon/tile_preparation/Phikon_all_tiles_with_provisional_QC.csv`, `Phikon_provisional_inference_tiles.csv`, `Phikon_provisional_QC_retention_summary.csv` | per-patch `stained_fraction`, `mean_brightness` and pass/fail flags are provided; the script that computed them is not included |
| Phikon embeddings of the 979 patches (768 dimensions) | `05_Phikon/Visium_embedding_pilot/Phikon_979tiles_768features.npy` + `Phikon_979tiles_metadata.csv`; section means `Phikon_22slide_mean_embeddings.npy`; model revision in `provenance.json` | `05_Phikon/Visium_embedding_pilot/extract_phikon.py` (needs raw images; `environment_phikon.yml`) |
| Figure 5: dimensions 628/665, patch- and section-level PCA, section-mean heatmap, PCs vs stained fraction and brightness, embedding norms | embeddings above; `…/historical_style_figures_label_free/tile_pca_15.csv`, `slide_pca_15.csv`, `tile_embedding_QC_descriptives.csv`, `Phikon_extreme_tile_index.csv` | `05_Phikon/Visium_embedding_pilot/plot_phikon_legacy_style.py` (panels A, B need the raw images) |
| Figure 6, Section 3.4: Xenium multiscale pilot (25 primary and 22 external locations; 50, 112 and 224 µm fields; median 50-vs-224-µm cosine similarity 0.592 and 0.645) | `05_Phikon/Xenium_embedding_pilot/Xenium_multiscale_141tile_provisional_manifest.csv`; `embedding_full_pilot/` (embeddings, metadata, `cross_scale_QC/`); field background fractions in `visual_QC/Xenium_multiscale_visual_review.csv` | `build_manifest.py`, `visual_QC.py`, `extract_xenium_multiscale_phikon.py`, `analyze_xenium_scale_embeddings.py` |

## Historical composite score (Section 2.3)

The earlier composite was IES = 0.6·S_spatial + 0.4·S_bio, with S_spatial = 0.5·D_tumor +
0.5·D_boundary (D_tumor = min–max-scaled distance from the unweighted section centroid; D_boundary =
1 − 2|D_tumor − 0.5|) and S_bio = 0.4·S_CAF + 0.4·S_ECM + 0.2·S_immune, computed with Scanpy
`score_genes` from the initial (non-CORE28) signature gene sets. The weights were fixed a priori, and
the immune term entered with a positive sign. Distance from the centroid was weakly and mostly
negatively correlated with author-released RCTD tumor-epithelial weight (median Spearman ρ −0.084
with an unweighted centroid, 8/10 sections negative; −0.202 with a UMI-weighted centroid, 9/10
negative), so the radial term did not track tumor-epithelial position and the composite was not used
for inference.

The notebook in `90_HISTORICAL_NOT_FOR_PRIMARY_INFERENCE/` is the original analysis notebook of the
earlier version. It is provided only to document the composite definition and the preliminary
feature-importance analysis in which Phikon dimensions 628 and 665 were ranked. The models and results
in that notebook are not part of the present study.

## Limitations

CORE28 module scores are descriptive expression summaries, not cell-type fractions. Xenium lineages
are marker-evidence calls, not validated cell identities, and the two Xenium specimens were analyzed
separately. Spots, cells and grid squares within a section are spatially autocorrelated, so no
spot-level p-values are reported. Image-to-section correspondence of the Visium H&E images was not
confirmed by landmark review, and the Phikon analyses are label-free and exploratory.

## License

Code: MIT (see `LICENSE`). Derived data are provided for reproducibility. Use of the underlying
datasets is subject to the terms of their original repositories.

`CHECKSUMS_SHA256.txt` lists the SHA-256 checksum of every file in this repository.

## Citation

Please cite the associated article (citation to be added on publication).
