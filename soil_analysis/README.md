# Chapter 2 · Soil associations of bacterial communities

## Run from the repository root

Download `Tables_A1-A8_Bacteria.xlsx` from [Zenodo 1.1.3](https://doi.org/10.5281/zenodo.25375336). `SUPP` must point to the folder containing the downloaded files. Set `OUT` to a separate results directory. The script checks the calculated tables against the release and records the R session.

Tested with R 4.5.1, vegan 2.7-2, permute 0.9-8, rdacca.hp 1.1-1 and readxl 1.4.5.

```sh
SUPP="/path/to/supplementary_materials"
OUT="results_bacteria"
Rscript --vanilla soil_analysis/run.R "$SUPP" "$OUT"
```

## Calculations and checks

| Output | Calculation | Expected result |
| --- | --- | --- |
| Figure 7 · `Fig7_fit.tsv`, `Fig7_terms.tsv` | dbRDA of Bray–Curtis distances on Hellinger-transformed counts, followed by hierarchical partitioning | 121 iDNA and 114 eDNA samples from 11 pits. Adjusted R² of 0.2541 and 0.3038, respectively |
| A1 · `A1_soil.tsv` | Means and sample SDs for 17 properties in 48 site–depth combinations | 816 summaries from 132 soils |
| A2 · `Correlations.tsv` | Spearman correlations among 18 variables | 153 pairs, one Holm family |
| A9–A11 · `A9_A11_eigengenes.tsv`, `Correlations.tsv` | The same 17 module eigengenes against 19 soil traits, four site indicators and twelve depth indicators | 595 Pearson correlations across 48 groups, unadjusted |
| A12 · `Correlations.tsv` | Top 20 named genera in each DNA pool against 12 environmental variables | 240 Spearman tests per pool, Holm correction within pool |

The two models use depth and ten soil properties with 999 within-pit permutations. Bonferroni adjustment covers eleven marginal tests per pool. `models.R` writes model inputs, site scores and vectors. The module analysis follows the 696 ASV entries in Table A3. Unassigned grey entries are excluded from the 17 eigengenes. After grouping iDNA reads by site and depth, the 0.05% threshold precedes row normalization, square-root transformation and the first singular vector of the scaled columns. The sign is oriented towards the module mean.

## Inputs and provenance

The compact tables in `inputs/` supply distances, genus counts, group membership and counts for the published modules. They cover 131 iDNA and 126 eDNA libraries before filtering for missing model predictors. The primary run begins with these tables.

`prepare_community.R` optionally reconstructs the compact community files from the processed bacterial count and taxonomy matrices (9,435 reads per library). The source matrices must have matching ASV row names. The taxonomy table needs a `Genus` column. These large source matrices are separate from the supplement.

```sh
Rscript --vanilla soil_analysis/prepare_community.R asv_rare_200.txt tax_rare_200.txt env_2024.csv "$SUPP/Tables_A1-A8_Bacteria.xlsx" regenerated_inputs
```

### Soil measurements

The released `inputs/soil.tsv` contains one row per soil with paired iDNA and eDNA keys. A blank measurement denotes a missing observation. The site code NA denotes Nahuelbuta. Its historical sample IDs retain NB. The depth midpoint and layer limits are in cm. Conductivity is reported in µS, moisture and elemental concentrations in percent, and ammonium and nitrate in mg N per kg. For extraction codes and units see Tables B1 and C1A.

At Santa Gracia (SG), pH and conductivity follow the depth register. Total C, total N and their ratio follow the reconstructed combustion series. In the archived metadata the corrected fields map to layer `13 − depth_order` within a pit and DNA pool. This mapping precedes depth selection. DNA identifiers, layer labels and other assays keep their original correspondence. The analytical table excludes soil phosphorus concentrations and ratios derived from them.

For an independent reconstruction, use the [pinned 2024 metadata](https://github.com/Xiuling-Wang/chile-soil-archaea/blob/c9d29a18e5276762728497a8f25d0c92988eab6e/data/env_2024.csv) and the optional command below. Only the original archived file is accepted. The distributed table already has the corrected layer order.

```sh
Rscript --vanilla soil_analysis/soil.R /path/to/env_2024.csv bacteria reproduced_soil.tsv
```

## Additional summaries

The output `Module_environment.tsv` joins the pH coefficients in A9 to all four site indicators in A10 and all twelve layer indicators in A11 for each of the 17 modules. The correlations use 48 site–depth means. A layer coefficient describes the transect as a whole. The p-values are unadjusted.

## A7 and A8 · Composition and diversity

Table A7 separates PERMANOVA contrasts among profiles and within profiles from the 219-library sample model. The script exports the two sets of estimates separately. The profile-level procedure is in [check_chapter2.R](../dissertation_v21/check_chapter2.R). From Table A8 the script checks AD3 percentages for 257 libraries, calculates paired differences (eDNA minus iDNA) for 116 soils, and summarizes AD3 in Nahuelbuta iDNA.

## Supporting measurements

The qPCR sheet uses the three technical replicates per pool in inputs/qPCR_replicates.tsv. Library IDs match the paired soil keys. There are 123 complete pairs among 144 positions, with more copies in eDNA in 122 pairs.

Run with Python 3.9 or later from the repository root. The script writes TSV files in the output directory.

```sh
python3 soil_analysis/support.py "$OUT"
```

## Supporting measurements

The qPCR sheet uses the three technical replicates per pool in inputs/qPCR_replicates.tsv. Library IDs match the paired soil keys. There are 123 complete pairs among 144 positions, with more copies in eDNA in 122 pairs.

Run with Python 3.9 or later from the repository root. The script writes TSV files in the output directory.

```sh
python3 soil_analysis/support.py "$OUT"
```
