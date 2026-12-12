# The Function of the Brightness of Type G Stars

**Authors:** Megan Joseph, Chang Li, Anna Wadlow  
**Submission Date:** 12/11/2026

## Data

Light curves come from the NASA Kepler mission (via the Lightkurve package and MAST). Rotation periods and temperatures used to select G-type stars come from McQuillan, Mazeh, and Aigrain (2014). The processed data for the 100 stars used in the report are in `data`.

- Space Telescope Science Institute. 2016. "Kepler LC, Q0–Q17." Mikulski Archive for Space Telescopes. https://doi.org/10.17909/T9488N
- McQuillan, A., T. Mazeh, and S. Aigrain. 2014. "Rotation Periods of 34,030 Kepler Main-Sequence Stars: The Full Autocorrelation Sample." *The Astrophysical Journal Supplement Series* 211 (2): 24. https://doi.org/10.1088/0067-0049/211/2/24

## Folder Description

- `reports`: Quarto and PDF documents for the report and presentations.
- `data`: input data and the processed matrices used for PCA.
- `images`: figures used in the report.
- `output`: saved FPCA results. 
- `code`: R files with all of our code.

## Code

Run from the project root (open the `.Rproj` file).

1. `full_code.R`: data pull and cleaning.
2. `pca_analysis.R`: ordinary PCA.
3. `basis_function_plots.R`: FPCA fits, basis functions, and MSE table (about 10 minutes).
4. `pca_comparison.R`: PCA vs FPCA reconstruction plot. Run after step 3.

## External Sources

External sources (including LLMs) were used in debugging, code cleanup, proofreading, and creating this README. Non-LLM sources were consulted in making plots.
