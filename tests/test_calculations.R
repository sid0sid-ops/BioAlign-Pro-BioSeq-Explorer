# =====================================================================
# BioSeq Explorer — Calculation & Bug Regression Test Suite
# =====================================================================
# Run with: Rscript tests/test_calculations.R
# Works in base R (no Shiny/Bioconductor installation required).

`%||%` <- function(x, y) if (is.null(x)) y else x

results <- list()
record_test <- function(name, passed, expected, actual, note = "") {
  results[[length(results) + 1]] <<- list(
    name = name, passed = isTRUE(passed), expected = expected, actual = actual, note = note
  )
  status <- if (isTRUE(passed)) "[PASS]" else "[FAIL]"
  cat(sprintf("%s %s\n", status, name))
  if (!isTRUE(passed)) {
    cat(sprintf("       Expected: %s\n       Actual  : %s\n", expected, actual))
    if (nzchar(note)) cat(sprintf("       Note    : %s\n", note))
  }
}

cat("=====================================================================\n")
cat("BIOSEQ EXPLORER — AUTOMATED CALCULATION VERIFICATION SUITE\n")
cat("=====================================================================\n\n")

# ---------------------------------------------------------------------
# 0. Syntax check across all R files (excluding renv/, node_modules/)
# ---------------------------------------------------------------------
cat("--- SECTION 0: R Syntax Parse Check ---\n")
r_files <- list.files(".", pattern = "[.][rR]$", recursive = TRUE, full.names = TRUE)
r_files <- r_files[!grepl("(/renv/|/node_modules/|/scratch/)", r_files)]
parse_errors <- character()
for (f in r_files) {
  err <- tryCatch({ parse(file = f); NULL }, error = function(e) e$message)
  if (!is.null(err)) parse_errors <- c(parse_errors, sprintf("%s: %s", f, err))
}
record_test(
  sprintf("All %d R source files parse cleanly", length(r_files)),
  length(parse_errors) == 0,
  "0 syntax errors",
  paste(length(parse_errors), "errors", if (length(parse_errors)) paste(parse_errors, collapse = "; ") else "")
)

# ---------------------------------------------------------------------
# 1. Core OOP & Sequence Utilities
# ---------------------------------------------------------------------
cat("\n--- SECTION 1: Core OOP & Sequence Utilities ---\n")
env_utils <- new.env(parent = globalenv())
env_utils$R6Class <- function(classname, ...) list(classname = classname)
env_utils$library <- function(...) invisible(NULL)
sys.source("utils/utils_sequence.R", envir = env_utils)

record_test(
  "BioSequence R6 class exists after sourcing utils_sequence.R",
  exists("BioSequence", envir = env_utils, inherits = FALSE),
  "BioSequence object defined",
  paste("exists =", exists("BioSequence", envir = env_utils, inherits = FALSE))
)

hm_ws <- env_utils$highlight_mutations("  atg ", "ATG")
record_test(
  "highlight_mutations() trims/uppercases before splitting",
  !grepl("mut-diff", hm_ws),
  "No mut-diff spans for '  atg ' vs 'ATG'",
  if (grepl("mut-diff", hm_ws)) hm_ws else "Clean match"
)

hd_ok <- env_utils$calculate_hamming_distance("ATGCG", "ATGCC") == 1 &&
         env_utils$calculate_hamming_distance("atgc", "ATGC") == 0
record_test(
  "calculate_hamming_distance() basic & case-insensitive",
  hd_ok,
  "1 and 0",
  paste(env_utils$calculate_hamming_distance("ATGCG", "ATGCC"), "and",
        env_utils$calculate_hamming_distance("atgc", "ATGC"))
)

# ---------------------------------------------------------------------
# 2. Example Data & Transcription
# ---------------------------------------------------------------------
cat("\n--- SECTION 2: Example Data & Transcription ---\n")
gfp_parsed <- env_utils$parse_fasta("examples/GFP.fa")
gfp_seq <- toupper(gfp_parsed$sequence)
gfp_len <- nchar(gfp_seq)
fwd_atg <- length(gregexpr("ATG", gfp_seq)[[1]])
rev_cat <- length(gregexpr("CAT", gfp_seq)[[1]])
record_test(
  "examples/GFP.fa length (717 bp) and ATG/CAT counts (23/14)",
  gfp_len == 717 && fwd_atg == 23 && rev_cat == 14,
  "len=717, fwd ATG=23, rev CAT=14",
  sprintf("len=%d, fwd ATG=%d, rev CAT=%d", gfp_len, fwd_atg, rev_cat)
)

env_codon <- new.env(parent = globalenv())
env_codon$`%||%` <- `%||%`
sys.source("tools/codon_usage/engines/engine_rscu.R", envir = env_codon)
sys.source("tools/codon_usage/engines/engine_codon_metrics.R", envir = env_codon)
sys.source("tools/codon_usage/engines/engine_cai.R", envir = env_codon)
sys.source("tools/codon_usage/engines/engine_enc.R", envir = env_codon)
sys.source("tools/codon_usage/engines/engine_tai.R", envir = env_codon)
sys.source("tools/codon_usage/engines/engine_differential_usage.R", envir = env_codon)
sys.source("tools/codon_usage/services/service_host_reference.R", envir = env_codon)

gfp_fallback <- env_codon$codon_gfp_fallback()
record_test(
  "GFP fallback matches examples/GFP.fa",
  identical(gfp_seq, gfp_fallback),
  sprintf("identical (len %d)", gfp_len),
  sprintf("identical=%s (fallback len=%d)", identical(gfp_seq, gfp_fallback), nchar(gfp_fallback))
)

env_rna <- new.env(parent = globalenv())
sys.source("tools/rna_transcript/helpers.R", envir = env_rna)
record_test(
  "transcribe_dna() converts T->U and uppercases",
  identical(env_rna$transcribe_dna("atgctT"), "AUGCUU"),
  "AUGCUU",
  env_rna$transcribe_dna("atgctT")
)

# ---------------------------------------------------------------------
# 3. Alignment & Mutation Calling (Pure R Needleman-Wunsch)
# ---------------------------------------------------------------------
cat("\n--- SECTION 3: Alignment & Mutation Calling ---\n")
env_mut <- new.env(parent = globalenv())
sys.source("tools/find_mutations/helpers.R", envir = env_mut)

aln1 <- env_mut$needleman_wunsch_align("ACGTACGT", "ACGTTCGT")
record_test(
  "Needleman-Wunsch single SNP (score=6, matches=7, mismatches=1, gaps=0, identity=87.5)",
  aln1$score == 6 && aln1$matches == 7 && aln1$mismatches == 1 && aln1$gaps == 0 && aln1$identity == 87.5,
  "score=6, matches=7, mismatches=1, gaps=0, identity=87.5",
  sprintf("score=%s, matches=%s, mismatches=%s, gaps=%s, identity=%s",
          aln1$score, aln1$matches, aln1$mismatches, aln1$gaps, aln1$identity)
)

aln2 <- env_mut$needleman_wunsch_align("ACGTACGT", "ACGACGT")
record_test(
  "Needleman-Wunsch single deletion (linear gap=-2, score=5)",
  aln2$score == 5 && aln2$matches == 7 && aln2$mismatches == 0 && aln2$gaps == 1,
  "score=5, matches=7, mismatches=0, gaps=1",
  sprintf("score=%s, matches=%s, mismatches=%s, gaps=%s",
          aln2$score, aln2$matches, aln2$mismatches, aln2$gaps)
)

# ---------------------------------------------------------------------
# 4. Codon Usage Calculations
# ---------------------------------------------------------------------
cat("\n--- SECTION 4: Codon Usage Calculations ---\n")
true_wright_enc <- function(seq) {
  code <- env_codon$codon_standard_code()
  code <- code[code$AA != "*", ]
  true_deg <- table(code$AA)
  codons <- env_codon$codon_seq_to_codons(seq, include_stop = FALSE)
  counts <- table(factor(codons, levels = code$Codon))
  df <- data.frame(Codon = names(counts), AA = code$AA, Count = as.integer(counts), stringsAsFactors = FALSE)
  fam <- split(df, df$AA)
  homo <- vapply(fam, function(x) {
    n <- sum(x$Count)
    if (n <= 1) return(NA_real_)
    p <- x$Count / n
    ((n * sum(p^2)) - 1) / (n - 1)
  }, numeric(1))
  deg_vec <- as.integer(true_deg[names(fam)])
  by_deg <- split(homo, deg_vec)
  mean_f <- function(x) if (is.null(x) || all(is.na(x))) NA_real_ else mean(as.numeric(x), na.rm = TRUE)
  f2 <- mean_f(by_deg[["2"]])
  f3 <- mean_f(by_deg[["3"]])
  f4 <- mean_f(by_deg[["4"]])
  f6 <- mean_f(by_deg[["6"]])
  if (is.na(f3) && !is.na(f2) && !is.na(f4)) f3 <- (f2 + f4) / 2
  max(20, min(61, 2 + 9 / f2 + 1 / f3 + 5 / f4 + 3 / f6))
}

enc_repo <- env_codon$calculate_enc(gfp_seq)$ENC
enc_true <- true_wright_enc(gfp_seq)
record_test(
  "calculate_enc(GFP) matches true Wright (1990) ENC within 0.5",
  abs(enc_repo - enc_true) < 0.5,
  sprintf("%.3f", enc_true),
  sprintf("%.3f (diff = %+.3f)", enc_repo, enc_repo - enc_true)
)

all_bias_codons <- paste0(rep(c("TTT","TTA","TCT","TAT","TGT","CCT","CAT","CAA","CGT","ATT","ACT","AAT","AAA","GTT","GCT","GAT","GAA","GGT"), each = 3), collapse = "")
enc_max_bias <- env_codon$calculate_enc(all_bias_codons)$ENC
record_test(
  "calculate_enc() on maximally biased sequence equals 20.0",
  abs(enc_max_bias - 20.0) < 0.01,
  "20.0",
  sprintf("%.3f", enc_max_bias)
)

seq_l_only <- paste(rep(c("TTA", "TTG"), each = 5), collapse = "")
f_l <- ((10 * (0.5^2 + 0.5^2)) - 1) / 9
expected_l_only <- 2 + 18 / f_l
enc_l_only_repo <- env_codon$calculate_enc(seq_l_only)$ENC
record_test(
  "calculate_enc() assigns Leu (TTA/TTG) to 6-fold class with Wright imputation in [20, 61]",
  abs(enc_l_only_repo - expected_l_only) < 1e-3 && enc_l_only_repo >= 20 && enc_l_only_repo <= 61,
  sprintf("%.3f", expected_l_only),
  sprintf("%.3f", enc_l_only_repo)
)

gc_metrics_non4d <- env_codon$codon_gc_metrics("TTAAGAAGT")
record_test(
  "codon_gc_metrics()$GC4d excludes non-4-fold sub-boxes (TTA, AGA, AGT)",
  is.na(gc_metrics_non4d$GC4d),
  "NA",
  as.character(gc_metrics_non4d$GC4d)
)

for (h in c("E. coli", "Yeast", "Human")) {
  prof <- env_codon$host_reference_profile(h)
  record_test(
    sprintf("Host '%s' tai_weight values are in [0, 1]", h),
    max(prof$codon_usage$tai_weight) <= 1.0 && min(prof$codon_usage$tai_weight) >= 0.0,
    "[0, 1]",
    sprintf("[%.4f, %.4f]", min(prof$codon_usage$tai_weight), max(prof$codon_usage$tai_weight))
  )
}

ecoli_ref <- env_codon$host_reference_profile("E. coli")
opt_seq <- paste(rep(c("CTG", "TTC", "GGC", "ACC"), 5), collapse = "")
tai_opt <- env_codon$calculate_tai(opt_seq, ecoli_ref)
record_test(
  "calculate_tai() on optimal sequence stays <= 1.0",
  tai_opt <= 1.0,
  "<= 1.0",
  sprintf("%.4f", tai_opt)
)

uni_p <- "CCTCCCCCACCG"
rscu_tbl <- env_codon$est_rscu(env_codon$codon_count_table(uni_p))
p_rscu <- rscu_tbl$RSCU[rscu_tbl$AA == "P"]
record_test(
  "est_rscu() returns 1.0 for uniform synonymous codon usage (Pro)",
  all(abs(p_rscu - 1.0) < 1e-6),
  "1, 1, 1, 1",
  paste(p_rscu, collapse = ", ")
)

leu_tbl <- env_codon$est_rscu(env_codon$codon_count_table("CTGCTGCTGCTG"))
ctg_rscu <- leu_tbl$RSCU[leu_tbl$Codon == "CTG"]
record_test(
  "est_rscu() returns 6.0 for 100% CTG usage in 6-fold Leu",
  abs(ctg_rscu - 6.0) < 1e-6,
  "6.0",
  as.character(ctg_rscu)
)

ca_res <- env_codon$calculate_correspondence_analysis("ATGTTTGAA", ecoli_ref)
record_test(
  "calculate_correspondence_analysis() does not hardcode sample label 'GFP'",
  !("GFP" %in% ca_res$samples$Sample),
  "Dynamic sample name",
  paste(ca_res$samples$Sample, collapse = ", ")
)

record_test(
  "calculate_cai() accepts genetic_code argument",
  "genetic_code" %in% names(formals(env_codon$calculate_cai)),
  "genetic_code parameter present",
  paste(names(formals(env_codon$calculate_cai)), collapse = ", ")
)

# ---------------------------------------------------------------------
# 5. Motif Search & Enrichment Engines
# ---------------------------------------------------------------------
cat("\n--- SECTION 5: Motif Search & Enrichment Engines ---\n")
env_motif <- new.env(parent = globalenv())
env_motif$`%||%` <- `%||%`
env_motif$library <- function(...) invisible(NULL)
sys.source("tools/motif_search/engines/motif_variant_engine.R", envir = env_motif)
sys.source("tools/motif_search/engines/motif_scan_engine.R", envir = env_motif)
sys.source("tools/motif_search/engines/motif_enrichment_engine.R", envir = env_motif)

rc_iupac <- env_motif$dna_reverse_complement("ACGTRYSWKMBDHVNU")
record_test(
  "dna_reverse_complement() handles IUPAC codes properly (incl. N->N)",
  identical(rc_iupac, "ANBDHVKMWSYRACGT"),
  "ANBDHVKMWSYRACGT",
  rc_iupac
)

dummy_hits <- data.frame(
  Start = 1:10, End = 3:12, Length = 3L, Sequence = rep("ATG", 10),
  Strand = "+", Score = 1.0, Method = "Exact", Motif = "ATG", stringsAsFactors = FALSE
)
fin_short <- env_motif$motif_finalize_hits(dummy_hits, sequence_length = 100, pattern = "ATG")
fin_long  <- env_motif$motif_finalize_hits(dummy_hits, sequence_length = 100000, pattern = "ATG")
record_test(
  "motif_finalize_hits() PValue depends on sequence length (100 vs 100,000 bp)",
  !identical(fin_short$PValue, fin_long$PValue),
  "Different PValues for 100 bp vs 100,000 bp",
  sprintf("short=%.4e, long=%.4e", fin_short$PValue[1], fin_long$PValue[1])
)

dens_50 <- env_motif$motif_density_data(dummy_hits, sequence_length = 1000, bins = 50)
record_test(
  "motif_density_data(bins = 50) returns 50 bins",
  nrow(dens_50) == 50,
  "50",
  as.character(nrow(dens_50))
)

gfp_hits <- env_motif$scan_both_strands_dna(gfp_seq, "ATG", type = "Exact", allow_overlap = FALSE, scan_reverse = TRUE)
record_test(
  "scan_both_strands_dna(GFP, 'ATG') finds 23 forward + 14 reverse = 37 hits",
  nrow(gfp_hits) == 37 && sum(gfp_hits$Strand == "+") == 23 && sum(gfp_hits$Strand == "-") == 14,
  "37 (23 +, 14 -)",
  sprintf("%d (%d +, %d -)", nrow(gfp_hits), sum(gfp_hits$Strand == "+"), sum(gfp_hits$Strand == "-"))
)

volc_both <- env_motif$compute_motif_volcano_data(gfp_hits, seq_len = nchar(gfp_seq), seq_str = gfp_seq)
chars_gfp <- strsplit(gfp_seq, "")[[1]]
gc_gfp <- sum(chars_gfp %in% c("G", "C")) / length(chars_gfp)
p_atg <- ((1 - gc_gfp) / 2)^2 * (gc_gfp / 2)
exp_2strand <- 2 * (717 - 3 + 1) * p_atg
record_test(
  "compute_motif_volcano_data() accounts for both strands in Expected count",
  abs(volc_both$Expected[1] - exp_2strand) < 1.0,
  sprintf("%.2f", exp_2strand),
  sprintf("%.2f", volc_both$Expected[1])
)

regex_ov <- env_motif$motif_scan_regex("ATGATGAA", "ATG|ATGA", type = "Regex", allow_overlap = TRUE)
record_test(
  "motif_scan_regex(allow_overlap=TRUE) uses exact Perl capture lengths",
  nrow(regex_ov) >= 2 && all(regex_ov$Length == 3 | regex_ov$Length == 4),
  "lengths in {3, 4}",
  paste(regex_ov$Length, collapse = ", ")
)

# ---------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------
n_total <- length(results)
n_pass  <- sum(vapply(results, function(r) r$passed, logical(1)))
n_fail  <- n_total - n_pass
cat("\n=====================================================================\n")
cat(sprintf("TEST SUMMARY: %d / %d PASSED | %d FAILED\n", n_pass, n_total, n_fail))
cat("=====================================================================\n")
if (n_fail > 0) quit(status = 1)
