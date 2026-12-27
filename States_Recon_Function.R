## States reconstruction formula
##
## Reconstruct states from a 5-protein panel:
##
## This function reconstructs three state scores (State1–State3) from a reduced
## 5-protein panel using pre-fitted linear reconstruction formulas.
##
## IMPORTANT ASSUMPTIONS:
## - Each row in `olink_df` corresponds to ONE sample (e.g., one patient at one day).
## - This function is intended to be run on data from a SINGLE day (or time point).
## - Required proteins must be present as columns in `olink_df`:
##   CCL20, ADA, PD-L1, TNFB, IL12B
##
## Inputs:
##   olink_df : data.frame with one row per sample and:
##              - a 'PatientCode' column
##              - the five required protein columns (numeric)
##
##   norm_ref : data.frame with columns:
##              - 'Protein', 'Mean', 'SD'
##              Used to z-score each protein prior to state reconstruction.
##              Default is the internal reference included below.
##
## Method (per sample):
##   1) Coerce required protein columns to numeric.
##   2) Normalize (z-score) each protein using norm_ref:
##        z = (x - Mean) / SD
##   3) Compute three states using the fixed reconstruction formulas:
##        mean(CCL20, ADA), PD-L1, mean(TNFB, IL12B)
##      (means are computed per sample)
##
## Missingness handling:
##   - If any of the required proteins for a given mean() term are NA in a sample,
##     that term becomes NA and the resulting states become NA.
##   - In practice you should impute or ensure complete data for these 5 proteins.
##
## Output:
##   A data.frame with one row per input sample, containing:
##     - PatientCode
##     - State1, State2, State3
##
reconstruct_states_from_5proteins <- function(olink_df,
                                              norm_ref = NULL) {
  # Default normalization reference
  if (is.null(norm_ref)) {
    norm_ref <- data.frame(
      Protein = c("CCL20", "ADA", "PD.L1", "TNFB", "IL.12B"),
      Mean    = c(11.04206065, 6.251101654, 6.874298192, 3.128915538, 4.313990538),
      SD      = c( 1.667820288, 1.04959238, 0.835003838, 0.780687138, 1.622832842),
      stringsAsFactors = FALSE)
  }
  
  # Basic checks:
  if (!"PatientCode" %in% colnames(olink_df)) {
    stop("olink_df must contain a 'PatientCode' column.")
  }
  required_cols <- c("CCL20", "ADA", "PD.L1", "TNFB", "IL.12B")
  missing_cols <- setdiff(required_cols, colnames(olink_df))
  if (length(missing_cols) > 0L) {
    stop("olink_df is missing required protein columns: ",
         paste(missing_cols, collapse = ", "))
  }
  required_norm_cols <- c("Protein", "Mean", "SD")
  if (!all(required_norm_cols %in% colnames(norm_ref))) {
    stop("norm_ref must contain columns: ",
         paste(required_norm_cols, collapse = ", "))
  }
  # Ensure norm_ref has required proteins exactly once
  norm_sub <- norm_ref[match(required_cols, norm_ref$Protein), required_norm_cols, drop = FALSE]
  if (any(is.na(norm_sub$Protein))) {
    missing_norm <- required_cols[is.na(norm_sub$Protein)]
    stop("norm_ref is missing normalization rows for: ",
         paste(missing_norm, collapse = ", "))
  }
  if (any(!is.finite(norm_sub$Mean)) || any(!is.finite(norm_sub$SD)) || any(norm_sub$SD <= 0)) {
    stop("norm_ref must have finite Mean and positive SD for all required proteins.")
  }
  rownames(norm_sub) <- norm_sub$Protein
  
  # Pull required proteins and coerce to numeric
  X <- olink_df[, required_cols, drop = FALSE]
  X[] <- lapply(X, function(x) {
    if (is.numeric(x)) x else suppressWarnings(as.numeric(as.character(x)))
  })
  
  # Z-score using provided reference mean/sd
  for (p in required_cols) {
    mu <- norm_sub[p, "Mean"]
    sd <- norm_sub[p, "SD"]
    X[[p]] <- (X[[p]] - mu) / sd
  }
  
  # Helper: safe mean
  mean2 <- function(a, b) {
    ifelse(is.finite(a) & is.finite(b), (a + b) / 2, NA_real_)
  }
  
  # Compute the three pair-means (per sample)
  m1 <- mean2(X$CCL20,  X$ADA)     # mean(CCL20, ADA)
  m2 <- X$PD.L1                    # PD-L1
  m3 <- mean2(X$TNFB,   X$IL.12B)  # mean(TNFB, IL12B)
  
  # Apply fixed reconstruction formulas
  state1 <- -0.015552787 + 0.04424846 * m1 + 0.104979057 * m2 + 0.007780635 * m3					
  state2 <- 0.010808134 + 0.231129263 * m1 + -0.131501394 * m2 + -0.092036034 * m3				
  state3 <- -0.000867662 + 0.028639748 * m1 + 0.126563363 * m2 + -0.203309161 * m3				
  
  # Output
  out <- data.frame(
    PatientCode = olink_df$PatientCode,
    State1      = state1,
    State2      = state2,
    State3      = state3,
    stringsAsFactors = FALSE,
    row.names = NULL)
  
  out
}
