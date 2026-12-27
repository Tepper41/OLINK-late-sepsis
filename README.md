# Late-Sepsis Immune State Scoring

This repository contains the R code and protein map used in the preparation of the manuscript  
**“Endotypes of long-term immune dysregulation after sepsis: impact on clinical outcome”**

We derived three state scores (**S1–S3**) from measurements of 76 plasma proteins in the ImmunoSep cohort at day 28. We refer to these scores as the **76-P scores**. In addition, we derived a five-protein panel that approximates the three state scores. We refer to the corresponding scores as the **5-P scores**.

---

## Repository Overview

1. **State scoring from a protein map (76-P)** — [States_Creation_Function.R](States_Creation_Function.R)
2. **State reconstruction from a five-protein panel (5-P)** — [States_Recon_Function.R](States_Recon_Function.R)
3. **The protein state map used in the study** — [Protein_Map.xlsx](Protein_Map.xlsx)

---

## 1. Computing Immune States from a Protein Map (76-P)

The function `compute_states_from_map()` calculates the S1–S3 scores for each sample using the protein coordinates provided in **Table S9B**.

### Input

- `olink_df` — a data frame of Olink plasma protein measurements, with one row per sample, a `PatientCode` column and one numeric column per protein.
- `map_df` — the protein map provided in `Protein_Map.xlsx`, with one row per protein, its coordinates in the three PCA dimensions, and its mean and standard deviation in the ImmunoSep day-28 cohort. All numerical values are identical to those reported in Supplementary Table S9B.
- `to_scale` — specifies how protein measurements are standardised before score calculation.

| `to_scale` | Per-protein centring and scaling |
| --- | --- |
| `TRUE` (default, used in the study) | Each protein is standardised using its mean and standard deviation across the samples provided for a given cohort and time point. |
| `FALSE` | No centring or scaling is applied. Use this option for protein measurements that have already been standardised. |
| `"reference"` | Each protein is standardised using the fixed mean and standard deviation estimated from the ImmunoSep day-28 samples. This option can also be used for a single sample. |

### Method

For each sample *i*, we fit the following linear model across proteins (**Eq. 1**).

$$
\mathbf{Y}_i = b_i\mathbf{1} + s_{1i}\mathbf{X}_1 + s_{2i}\mathbf{X}_2 + s_{3i}\mathbf{X}_3
$$

Here, $\mathbf{Y}_i$ is the standardised proteomics profile of sample *i*, $\mathbf{X}_k$ is the vector of protein coordinates in the *k*th PCA dimension, and $b_i$ is a sample-specific intercept. The fitted coefficients $s_{1i}$, $s_{2i}$ and $s_{3i}$ define the sample’s S1, S2 and S3 scores, respectively.

### Output

A data frame with one row per sample and four columns, `PatientCode`, `State1`, `State2` and `State3`.

---

## 2. Reconstructing Immune States from a Five-Protein Panel (5-P)

The function `reconstruct_states_from_5proteins()` calculates the 5-P scores using the fixed linear models described in **Eqs. 2–4**.

### Required Proteins

The input data frame (`olink_df`) should contain a `PatientCode` column and the original Olink NPX measurements for the following five proteins.

| Protein | Column name in `olink_df` |
| --- | --- |
| CCL20 | `CCL20` |
| ADA | `ADA` |
| PD-L1 | `PD.L1` |
| TNFB | `TNFB` |
| IL12B | `IL.12B` |

### Method

1. For each protein, we use the mean and standard deviation estimated in the ImmunoSep training set to standardise the protein levels. These parameters are included in the script (**Table S9A**).
2. For each sample, we calculate three cluster-level averages from the standardised protein levels.
   - **A₁** = PD-L1
   - **A₂** = (CCL20 + ADA) / 2
   - **A₃** = (TNFB + IL12B) / 2
3. For each state score (S1, S2 or S3), we apply a separate linear regression model with A₁, A₂ and A₃ as predictors.

The 5-P function performs this standardisation internally and does not require `Protein_Map.xlsx`.

### Output

A data frame with one row per sample and four columns, `PatientCode`, `State1`, `State2` and `State3`. These are the 5-P approximations of the corresponding 76-P scores.

---

## 3. Protein State Map

We derived the protein map using the ImmunoSep day-28 samples (31 patients, 76 proteins per sample). After per-protein centring and scaling, we computed the protein-by-protein Pearson correlation matrix across the 31 patients and applied principal component analysis (PCA) to this matrix. We selected the first three components as the basis for the scoring system.

**All numerical values in `Protein_Map.xlsx` are identical to those in Supplementary Table S9B.** For each of the 76 proteins, the file contains its coordinates in the three PCA dimensions and its mean and standard deviation in the ImmunoSep day-28 samples. Only the column headings and the formatting of some protein names differ.

| Column in `Protein_Map.xlsx` | Column in Table S9B |
| --- | --- |
| `Protein` | Protein |
| `PC1_Score` | S1’s protein coordinates |
| `PC2_Score` | S2’s protein coordinates |
| `PC3_Score` | S3’s protein coordinates |
| `Mean` | Mean (d28) |
| `SD` | SD (d28) |

**For the 76-P analyses in the manuscript, we standardised each protein separately within each cohort and sampling day (`to_scale = TRUE`).** The `Mean` and `SD` columns provide an optional fixed ImmunoSep day-28 reference for users who wish to apply the same scaling to new samples. These columns are required only for `to_scale = "reference"`.

Protein names in `olink_df` should match the `Protein` column in `Protein_Map.xlsx` exactly. Some names differ slightly from Table S9B. For example, `PDL1`, `IL12B` and `IFNgamma` appear as `PD.L1`, `IL.12B` and `IFN.gamma` in the map.

---

## Notes

- Use **one sample per patient per time point**. For longitudinal data, calculate the scores separately for each sampling day within each cohort.
- For cohort-specific standardisation, each protein must have a non-zero standard deviation. Measurements below the limit of detection were retained as reported in the study.
- The 76-P function uses matching proteins with finite measurements. To reproduce the missing-value procedure in the Methods, standardise each protein first, replace missing values with zero **after standardisation**, then use `to_scale = FALSE`.
- The 5-P function returns `NA` for all three scores if any of the five protein measurements is missing for a sample.

---

## Example

Assume that `olink_df` contains a `PatientCode` column and the original Olink NPX measurements for all 76 proteins from one cohort at one sampling day. Load `Protein_Map.xlsx` as a data frame named `map_df`.

The first three calls illustrate **alternative ways to calculate the 76-P scores**. Choose the one that fits your data. The last call calculates the 5-P scores for the same samples.

```r
source("States_Creation_Function.R")
source("States_Recon_Function.R")

# Check that all 76 protein names match the map
proteins <- map_df$Protein
stopifnot(all(proteins %in% names(olink_df)))

# 1. Standardise each protein within the cohort at this sampling day
scores_76P <- compute_states_from_map(olink_df, map_df, to_scale = TRUE)

# 2. Use already standardised measurements
# Here we prepare them explicitly, leaving PatientCode unchanged
olink_z <- olink_df
z <- scale(olink_df[, proteins])
z[is.na(z)] <- 0  # Replace missing values after standardisation, as in the Methods
olink_z[proteins] <- as.data.frame(z)
scores_76P_z <- compute_states_from_map(olink_z, map_df, to_scale = FALSE)

# 3. Use the fixed ImmunoSep day-28 means and SDs for a single new sample
# Here we use the first sample as an example
one_sample <- olink_df[1, , drop = FALSE]
scores_76P_ref <- compute_states_from_map(one_sample, map_df, to_scale = "reference")

# 4. Calculate 5-P scores from the original NPX values
# The function applies its own training-set means and SDs
olink_5P <- olink_df[, c("PatientCode", "CCL20", "ADA", "PD.L1", "TNFB", "IL.12B")]
scores_5P <- reconstruct_states_from_5proteins(olink_5P)
```

With complete measurements, examples 1 and 2 give the same scores. With missing measurements, example 2 reproduces the procedure described in the Methods. Example 3 can give different scores for the same sample because it uses a fixed reference population. To apply that reference to the entire cohort, replace `one_sample` with `olink_df`.
