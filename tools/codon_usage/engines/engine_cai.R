calculate_cai <- function(sequence, host_ref, genetic_code = "Standard") {
  codons <- codon_seq_to_codons(sequence, include_stop = FALSE, genetic_code = genetic_code)
  if (!length(codons)) return(NA_real_)
  weights <- stats::setNames(host_ref$codon_usage$weight, host_ref$codon_usage$codon)
  w <- weights[codons]
  w <- pmax(w[is.finite(w) & !is.na(w)], 1e-4)
  if (!length(w)) return(NA_real_)
  exp(mean(log(w)))
}

calculate_fop <- function(sequence, host_ref, genetic_code = "Standard") {
  codons <- codon_seq_to_codons(sequence, include_stop = FALSE, genetic_code = genetic_code)
  if (!length(codons)) return(NA_real_)
  optimal <- host_ref$codon_usage$codon[host_ref$codon_usage$optimal]
  mean(codons %in% optimal)
}
