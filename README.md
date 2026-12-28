# Late-Sepsis Immune State Scoring

This repository contains the R code used in the study “Endotypes of long-term immune dysregulation after sepsis: impact on clinical outcome”. We provide code for the calculation of three state scores (S1–S3) from measurements of either 76 plasma proteins (76-P scores) or a five-protein panel **(5-P scores).**

---

## Repository Overview

1.  **State scoring from 76 protein data** — [States_Creation_Function.R](States_Creation_Function.R)
2.  **State scoring from 5 protein data** — [States_Recon_Function.R](States_Recon_Function.R)
3.  **The proteins’ coefficients** — [Protein_Map.xlsx](Protein_Map.xlsx)

---

## 1. Computing state scores from 76 proteins

The function `compute_states_from_map()` calculates the S1–S3 scores for each sample using the protein coordinates provided in the Protein_Map.xlsx.

### Input

- `olink_df` — a data frame of Olink plasma protein measurements, with one row per sample, a `PatientCode` column and one numeric column per protein.
- `map_df` — the protein map provided in `Protein_Map.xlsx`, with one row per protein, its coordinates in the three PCA dimensions, and its mean and standard deviation in the ImmunoSep day-28 cohort. All numerical values are identical to those reported in Supplementary Table S1C.
- `to_scale` — specifies how protein measurements are standardised before score calculation.

| `to_scale`                          | **Per-protein centring and scaling**                                                                                                                                    |
|-------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `TRUE` (default, used in the study) | Each protein is standardised using its mean and standard deviation across the samples provided for a given cohort and time point.                                       |
| `FALSE`                             | No centring or scaling is applied. Use this option for protein measurements that have already been standardised.                                                        |
| `"reference"`                       | Each protein is standardised using the fixed mean and standard deviation estimated from the ImmunoSep day-28 samples. This option can also be used for a single sample. |

### Method

For each sample *i*, we fit the following linear model across proteins (**Eq. 1**).

$$
\mathbf{Y}_{i} = b_{i}\mathbf{1} + s_{1i}\mathbf{X}_{1} + s_{2i}\mathbf{X}_{2} + s_{3i}\mathbf{X}_{3}
$$

Here, $`\mathbf{Y}_{i}`$ is the standardised proteomics profile of sample *i*, $`\mathbf{X}_{k}`$ is the vector of protein coordinates in the *k*th PCA dimension, and $`b_{i}`$ is a sample-specific intercept. The fitted coefficients $`s_{1i}`$, $`s_{2i}`$ and $`s_{3i}`$ define the sample’s S1, S2 and S3 scores, respectively.

### Output

A data frame with one row per sample and four columns, `PatientCode`, `State1`, `State2` and `State3`.

---

## 2. Reconstructing state scores from five proteins

The function `reconstruct_states_from_5proteins()` calculates the state scores using the fixed linear models described in **Eqs. 2–4**.

### Required Proteins

The input data frame (`olink_df`) should contain a `PatientCode` column and the original Olink NPX measurements for the following five proteins.

| **Protein** | **Column name in** `olink_df` |
|-------------|-------------------------------|
| CCL20       | `CCL20`                       |
| ADA         | `ADA`                         |
| PD-L1       | `PD.L1`                       |
| TNFB        | `TNFB`                        |
| IL12B       | `IL.12B`                      |

### Method

1.  For each protein, we use the mean and standard deviation estimated in the ImmunoSep training set to standardise the protein levels. These parameters are included in the script (**Table S1C**).
2.  For each sample, we calculate three cluster-level averages from the standardised protein levels.
    - **A₁** = PD-L1
    - **A₂** = (CCL20 + ADA) / 2
    - **A₃** = (TNFB + IL12B) / 2
3.  For each state score (S1, S2 or S3), we apply a separate linear regression model with A₁, A₂ and A₃ as predictors.

The 5-P function performs this standardisation internally and does not require `Protein_Map.xlsx`.

### Output

A data frame with one row per sample and four columns, `PatientCode`, `State1`, `State2` and `State3`. These are the 5-protein approximations of the corresponding 76-protein scores.

---

## 3. The proteins’ coefficients

For each of the 76 proteins, the file contains its coordinates in the three PCA dimensions and its mean and standard deviation in the ImmunoSep day-28 samples. Only the column headings and the formatting of some protein names differ.

| **Column in** `Protein_Map.xlsx` | **Column in Table S9B**  |
|----------------------------------|--------------------------|
| `Protein`                        | Protein                  |
| `PC1_Score`                      | S1’s protein coordinates |
| `PC2_Score`                      | S2’s protein coordinates |
| `PC3_Score`                      | S3’s protein coordinates |
| `Mean`                           | Mean (d28)               |
| `SD`                             | SD (d28)                 |

For the 76-proteins analyses in the manuscript, we standardised each protein separately within each cohort and sampling day (`to_scale = TRUE`). The `Mean` and `SD` columns provide an optional fixed ImmunoSep day-28 reference for users who wish to apply the same scaling to new samples. These columns are required only for `to_scale = "reference"`. Protein names in `olink_df` should match the `Protein` column in the input `Protein_Map.xlsx` exactly.

---

## Notes

- Use one sample per patient per time point. For longitudinal data, calculate the scores separately for each sampling day within each cohort.
- For cohort-specific standardisation, each protein must have a non-zero standard deviation. Measurements below the limit of detection were retained as reported in the study.
- The 76-proteins function uses matching proteins with finite measurements. To reproduce the missing-value procedure in the Methods, standardise each protein first, replace missing values with zero *after standardisation*, then use `to_scale = FALSE`.
- The 5-proteins function returns `NA` for all three scores if any of the five protein measurements is missing for a sample.

---
