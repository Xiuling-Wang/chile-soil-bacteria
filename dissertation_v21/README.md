# Chapter 2 code for dissertation V21

The profile-level analysis reads the frozen bacterial study tables. The new scripts accept input paths and write results to a new output directory.

| Entry point | Purpose |
| --- | --- |
| `check_chapter2.R` | Bray–Curtis profile-level site test, paired iDNA–eDNA and shallow–deep tests, and profile-paired alpha-diversity comparisons |
| `render_fig8_a3.R` | Figure 8 alpha diversity and Figure A3 within- and between-pool Bray–Curtis distributions |
| `render_fig_a1.R` | Figure A1 soil-property profiles |
| `render_fig_a2.R` | Figure A2 soil-property correlation panel before final cropping |
| `render_fig_a6_a7.R` | Figures A6 and A7 for the top 50 ASVs, plus the 0–40 cm check |

Run from the repository root. Use the path to the archived study input directory in place of `/path/to/bacterial-inputs`.

```sh
Rscript dissertation_v21/check_chapter2.R /path/to/bacterial-inputs outputs/profile-tests
Rscript dissertation_v21/render_fig8_a3.R /path/to/bacterial-inputs outputs/figures-8-a3
Rscript dissertation_v21/render_fig_a6_a7.R /path/to/bacterial-inputs outputs/figures-a6-a7
Rscript dissertation_v21/render_fig_a1.R /path/to/A1_final_plotted_values.csv outputs/figure-a1
Rscript dissertation_v21/render_fig_a2.R /path/to/env_2024.csv /path/to/A1_P_source_crosswalk.csv outputs/figure-a2
```

The study input directory supplies `data/raw/env_2024.csv` and `data/processed/bac_200_9435rarefild/asv_rare_200.txt` and `alpha_diversity.txt`. Figures A6–A7 also use `tax_rare_200.txt` in that directory. Figure A1 uses the prepared plotting table. Figure A2 uses the phosphorus source crosswalk and the original environmental table. These frozen input files are required for the corresponding commands. [ENA PRJEB73502](https://www.ebi.ac.uk/ena/browser/view/PRJEB73502) supplies the raw reads. [Zenodo Appendix A](https://doi.org/10.5281/zenodo.24613367) supplies the final figures and tables.

The profile tests were rerun with R 4.5.1, vegan 2.7-2 and permute 0.9-8. The three output TSVs matched their archived counterparts byte for byte. Each rendering command ran with the frozen inputs. The released artwork includes the final crop and typography.
