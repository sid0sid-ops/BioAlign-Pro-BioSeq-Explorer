calculate_enc <- function(sequence, genetic_code = "Standard") {
  tbl_full <- codon_frequency_table(sequence, genetic_code = genetic_code)
  tbl_full <- tbl_full[tbl_full$AA != "*", ]
  # Compute TRUE amino acid degeneracy from the full genetic code (before filtering Count > 0)
  true_deg <- table(tbl_full$AA)
  fam <- split(tbl_full, tbl_full$AA)
  homo <- vapply(fam, function(x) {
    n <- sum(x$Count)
    if (n <= 1) return(NA_real_)
    p <- x$Count / n
    ((n * sum(p^2)) - 1) / (n - 1)
  }, numeric(1))
  deg_vec <- as.integer(true_deg[names(fam)])
  by_deg <- split(homo, deg_vec)
  mean_f <- function(x) {
    if (is.null(x)) return(NA_real_)
    vals <- as.numeric(x)
    vals <- vals[is.finite(vals)]
    if (!length(vals)) return(NA_real_)
    mean(vals)
  }
  f2 <- mean_f(by_deg[["2"]])
  f3 <- mean_f(by_deg[["3"]])
  f4 <- mean_f(by_deg[["4"]])
  f6 <- mean_f(by_deg[["6"]])
  # Wright (1990) missing-family imputation: F3 = (F2 + F4) / 2 when absent
  if (!is.finite(f3) && is.finite(f2) && is.finite(f4)) f3 <- (f2 + f4) / 2
  # Fallback for any remaining missing degeneracy class using mean of observed classes
  obs_f <- c(f2, f3, f4, f6)
  obs_f <- obs_f[is.finite(obs_f) & obs_f > 0]
  if (length(obs_f) > 0) {
    f_fallback <- mean(obs_f)
    if (!is.finite(f2) || f2 <= 0) f2 <- f_fallback
    if (!is.finite(f3) || f3 <= 0) f3 <- f_fallback
    if (!is.finite(f4) || f4 <= 0) f4 <- f_fallback
    if (!is.finite(f6) || f6 <= 0) f6 <- f_fallback
    enc <- 2 + 9 / f2 + 1 / f3 + 5 / f4 + 3 / f6
  } else {
    enc <- 61
  }
  enc <- max(20, min(61, enc))
  gc3 <- codon_gc_metrics(sequence, genetic_code = genetic_code)$GC3
  curve_gc <- seq(0.01, 0.99, length.out = 99)
  curve <- data.frame(GC3 = curve_gc, ENC = 2 + curve_gc + 29 / (curve_gc^2 + (1 - curve_gc)^2))
  list(
    ENC = enc,
    GC3 = gc3,
    curve = curve,
    interpretation = if (enc < 35) "Strong codon bias consistent with translational selection." else if (enc < 50) "Moderate codon bias with mixed mutation and selection signatures." else "Weak codon bias; mutational background likely dominates."
  )
}
