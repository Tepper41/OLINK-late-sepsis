## Compute states from a protein map:
##
## - Protein names should match those provided in Supplementary Table S9B.
##
## This function projects sample-level protein measurements onto a predefined
## "state" map to obtain three state scores per sample.
##
## IMPORTANT ASSUMPTIONS:
## - Each row in `olink_df` corresponds to ONE sample (e.g., one patient at one day).
## - There should be at most one sample per patient per day.
## - If multiple rows per patient/day exist, they should be resolved upstream.
## - This function is intended to be run on data from a SINGLE day (or time point).
## - If multiple days are available, the user should subset the data by day
##   and call this function separately (e.g., inside a loop).
##
## Inputs:
##   olink_df : data.frame with one row per sample and:
##              - a 'PatientCode' column
##              - one column per protein used in the map (numeric)
##
##   map_df   : data.frame with one row per protein and columns:
##              - 'Protein'
##              - 'PC1_Score', 'PC2_Score', 'PC3_Score'
##
##   to_scale : logical; if TRUE, each protein column in olink_df is z-scored
##              (centered and scaled) across all samples before state calculation.
##              This assumes a sufficient number of samples and non-zero variance
##              for each protein.
##              If FALSE, no scaling applied.
##              If "reference", proteins are z-scored using the fixed
##              ImmunoSep day-28 means and SDs provided in map_df
##              (columns 'Mean' and 'SD', Supplementary Table S9B).
##
## Method (per sample):
##   1) Take that sample’s protein vector y (overlapping proteins only).
##   2) Use the map’s PC scores (PC1–PC3) for the same proteins as predictors.
##   3) Fit a linear model: y ~ PC1 + PC2 + PC3 (with intercept).
##   4) The estimated coefficients of PC1, PC2, PC3 are returned as:
##      State1, State2, State3.
##
## Missingness handling:
##   - Only proteins with finite values are used per sample.
##   - At least 3 proteins are required to fit the model.
##   - In practice, it is strongly recommended to have ≥ 15 proteins
##     for stable and interpretable state estimation.
##
## Output:
##   A data.frame with one row per input sample, containing:
##     - PatientCode
##     - State1, State2, State3
##
##   Samples with too few valid protein values return NA for all states.
##
compute_states_from_map <- function(olink_df,
                                    map_df,
                                    to_scale = TRUE) {
  # Basic checks:
  if (!"PatientCode" %in% colnames(olink_df)) {
    stop("olink_df must contain a 'PatientCode' column.")
  }
  required_map_cols <- c("Protein", "PC1_Score", "PC2_Score", "PC3_Score")
  if (!all(required_map_cols %in% colnames(map_df))) {
    stop("map_df must contain columns: ",
         paste(required_map_cols, collapse = ", "))
  }
  
  # Overlap proteins between olink_df and map_df
  overlap <- intersect(colnames(olink_df), map_df$Protein)
  overlap <- setdiff(overlap, "PatientCode")
  if (length(overlap) < 3L) {
    stop("Too few overlapping proteins between olink_df and map_df (need >= 3).")
  }
  
  # Build patient matrix (rows = patients, cols = proteins):
  tmp <- olink_df[, c("PatientCode", overlap), drop = FALSE]
  X <- tmp[, overlap, drop = FALSE]
  X[] <- lapply(X, function(x) {
    if (is.numeric(x)) x else suppressWarnings(as.numeric(as.character(x)))
  })
  patient_ids <- tmp$PatientCode
  rownames(X) <- patient_ids
  patient_mat <- as.matrix(X)
  
  # Optional scaling per protein (column-wise z-score across samples or reference)
  if (identical(to_scale, "reference")) {
    ref <- map_df[match(overlap, map_df$Protein), ]
    patient_mat <- scale(patient_mat, center = ref$Mean, scale = ref$SD)
  } else if (to_scale) {
    patient_mat <- scale(patient_mat, center = TRUE, scale = TRUE)
  }
  
  # Build map matrix (rows = proteins, cols = PC1–PC3)
  map_sub <- map_df[match(overlap, map_df$Protein),
                    c("PC1_Score", "PC2_Score", "PC3_Score")]
  ##########################################
  # Flip the direction of PC3_Score
  map_sub$PC3_Score <- -1*map_sub$PC3_Score
  ##########################################
  rownames(map_sub) <- overlap
  map_mat <- as.matrix(map_sub)
  colnames(map_mat) <- c("PC1", "PC2", "PC3")
  
  # Helper: fit one patient (regress that patient's protein vector on PC1–PC3)
  fit_one_patient <- function(y_vec, map_mat) {
    ok <- is.finite(y_vec)
    if (sum(ok) < 3L) return(c(NA_real_, NA_real_, NA_real_))
    
    y  <- as.numeric(y_vec[ok])
    Xp <- as.data.frame(map_mat[ok, , drop = FALSE])
    colnames(Xp) <- c("PC1", "PC2", "PC3")
    
    df <- Xp
    df$Y <- y
    
    fit <- try(stats::lm(Y ~ PC1 + PC2 + PC3, data = df), silent = TRUE)
    if (inherits(fit, "try-error")) return(c(NA_real_, NA_real_, NA_real_))
    
    co <- stats::coef(fit)
    c("State1" = unname(co["PC1"]),
      "State2" = unname(co["PC2"]),
      "State3" = unname(co["PC3"]))
  }
  
  # Apply per patient
  res_mat <- t(vapply(
    X = seq_len(nrow(patient_mat)),
    FUN = function(i) fit_one_patient(patient_mat[i, ], map_mat),
    FUN.VALUE = numeric(3)))
  
  colnames(res_mat) <- c("State1", "State2", "State3")
  
  # Output data.frame:
  out <- data.frame(
    PatientCode = patient_ids,
    State1      = res_mat[, "State1"],
    State2      = res_mat[, "State2"],
    State3      = res_mat[, "State3"],
    stringsAsFactors = FALSE,
    row.names = NULL)
  out
}
