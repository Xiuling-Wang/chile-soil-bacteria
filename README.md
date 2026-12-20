# Chilean soil bacterial communities

R analysis scripts associated with Wang X. et al. (2024), **The effects of climate and soil depth on living and dead bacterial communities along a longitudinal gradient in Chile**, *Science of the Total Environment* 945, 173846. [Published article](https://doi.org/10.1016/j.scitotenv.2024.173846).

## Soil analyses · Chapter 2

- [Soil analysis code](soil_analysis/README.md) reproduces the bacterial soil models in Figure 7, the soil summaries and pairwise correlations in A1–A2, and the module and genus correlations in A9–A12. Start with the corrected [soil table](soil_analysis/inputs/soil.tsv).
- [Zenodo 1.1.4](https://doi.org/10.5281/zenodo.25438294) provides **Tables A1–A8** and the supporting soil results. Table A7 reports [site and depth contrasts by DNA pool](soil_analysis/bacterial_pool_contrasts.R) and the paired pool comparison. Table A8 gives diversity and AD3 abundance for 257 libraries. The supplementary figures appear in the dissertation. See also [all data releases](https://doi.org/10.5281/zenodo.23192642).
- The environmental analyses use depth and ten soil properties. They use the revised Santa Gracia depth assignments and exclude soil phosphorus assays and derived ratios.
- [Raw amplicon reads in ENA PRJEB73502](https://www.ebi.ac.uk/ena/browser/view/PRJEB73502).
- Related repositories for [archaea](https://github.com/Xiuling-Wang/chile-soil-archaea) and [metagenomics](https://github.com/Xiuling-Wang/chile-soil-metagenomics).

The dissertation uses iDNA and eDNA as operational DNA pools. The legacy site code NB in the published indicator-ASV table (Table A2) denotes Nahuelbuta (NA in the dissertation).

## Published study and earlier dissertation code

The root-level R scripts preserve the published study. [Earlier analyses](dissertation_v21/README.md) cover profile-level tests, paired tests and earlier figure layouts. The [October snapshot](https://github.com/Xiuling-Wang/chile-soil-bacteria/tree/thesis-sync-2026-10-23) preserves the earlier code.

## Supporting measurements

Paired bacterial 16S rRNA gene copy numbers and ratios (Figure A8). See [reproduction instructions](soil_analysis/README.md#supporting-measurements).

## Supporting measurements

Paired bacterial 16S rRNA gene copy numbers and ratios (Figure A8). See [reproduction instructions](soil_analysis/README.md#supporting-measurements).
