#!/usr/bin/env Rscript
usage <- "Usage: R_meta_analysis.R <studies.tsv> <out_dir> [cores (1)] [tau2 method: REML (default), DL or PM] [test: z (default) or knha] [min_studies (2)]

Meta-analysis of one comparison over several finished reanalyzerGSE runs.
studies.tsv is tab-separated with a header and one row per study:
  study       a short unique label
  path        a DE table (DGE_analysis_compN.txt), or the results folder of a run (final_results_reanalysis0_*) or its DGE folder
  comparison  with a folder: the comparison number (N or compN) or its conditions ('A vs B', as in DGE/list_comp.txt);
              a comparison found as 'B vs A' is used with its log2FC reversed
  reverse     optional, 'yes' to reverse the log2FC of that study
  n           optional, the number of samples of the comparison (read from DGE/de_methods.txt otherwise), for the Stouffer weights
"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2 || args[1] %in% c("-h", "--help")) {
  cat(usage)
  quit(save = "no", status = if (length(args) >= 1 && args[1] %in% c("-h", "--help")) 0 else 1)
}
arg <- function(i, default) if (length(args) >= i && !is.na(args[i]) && nzchar(args[i])) args[i] else default
studies_file <- args[1]
out_dir <- args[2]
cores <- suppressWarnings(as.integer(arg(3, "1")))
if (is.na(cores) || cores < 1L) cores <- 1L
tau_method <- toupper(arg(4, "REML"))
test <- tolower(arg(5, "z"))
min_studies <- suppressWarnings(as.integer(arg(6, "2")))
if (!tau_method %in% c("REML", "DL", "PM")) stop("the tau2 method must be REML, DL or PM, not ", tau_method)
if (!test %in% c("z", "knha")) stop("the test must be z or knha, not ", test)
if (is.na(min_studies) || min_studies < 2L) stop("min_studies must be a whole number of 2 or more")
if (!requireNamespace("metafor", quietly = TRUE)) stop("the R package metafor is not installed")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(out_dir, "meta_analysis.log"), open = "wt")
sink(log_con, split = TRUE)
cat(paste0("Meta-analysis started ", format(Sys.time()), "\nStudies: ", normalizePath(studies_file), "\ntau2 method: ", tau_method,
           ", test: ", test, ", genes in at least ", min_studies, " studies, ", cores, " core(s)\n\n"))

st <- read.delim(studies_file, colClasses = "character", check.names = FALSE, quote = "", comment.char = "#", strip.white = TRUE)
names(st) <- tolower(trimws(names(st)))
if (!all(c("study", "path") %in% names(st))) stop("studies.tsv needs the columns 'study' and 'path' (and 'comparison' for folders)")
st <- st[nzchar(st$study), , drop = FALSE]
if (nrow(st) < 2) stop("a meta-analysis needs at least 2 studies")
if (anyDuplicated(st$study)) stop("the study labels must be unique: ", paste(unique(st$study[duplicated(st$study)]), collapse = ", "))
for (col in c("comparison", "reverse", "n")) if (!col %in% names(st)) st[[col]] <- ""
st[is.na(st)] <- ""

norm_lab <- function(x) tolower(gsub("\\s+", "", gsub("\\s+vs\\s+|__VS__", "__vs__", x, ignore.case = TRUE)))
first_logfc <- function(f) grep("^logFC", strsplit(readLines(f, n = 1, warn = FALSE), "\t", fixed = TRUE)[[1]], value = TRUE)[1]
resolve_table <- function(study, path, comparison) {
  if (file.exists(path) && !dir.exists(path)) return(list(file = path, flip = FALSE))
  if (!dir.exists(path)) stop("study ", study, ": the path does not exist: ", path)
  dge <- if (dir.exists(file.path(path, "DGE"))) file.path(path, "DGE") else path
  files <- list.files(dge, pattern = "^DGE_analysis_comp[0-9]+\\.txt$", full.names = TRUE)
  if (length(files) == 0) stop("study ", study, ": no DGE_analysis_comp*.txt table in ", dge)
  cmp <- trimws(comparison)
  if (!nzchar(cmp)) stop("study ", study, ": the path is a folder, so the column 'comparison' is needed")
  if (grepl("^(comp)?[0-9]+$", cmp, ignore.case = TRUE)) {
    f <- file.path(dge, paste0("DGE_analysis_comp", sub("^comp", "", cmp, ignore.case = TRUE), ".txt"))
    if (!file.exists(f)) stop("study ", study, ": ", f, " does not exist")
    return(list(file = f, flip = FALSE))
  }
  labs <- vapply(files, function(f) { h <- first_logfc(f); if (is.na(h)) "" else sub("^logFC", "", h) }, "")
  want <- norm_lab(cmp)
  hit <- files[norm_lab(labs) == want]
  if (length(hit) >= 1) return(list(file = hit[1], flip = FALSE))
  parts <- strsplit(want, "__vs__", fixed = TRUE)[[1]]
  if (length(parts) == 2) {
    hit <- files[norm_lab(labs) == paste(rev(parts), collapse = "__vs__")]
    if (length(hit) >= 1) {
      cat(paste0("Study ", study, ": '", cmp, "' was found as ", gsub("__VS__", " vs ", labs[hit[1]]), " in ", basename(hit[1]), ", so its log2FC is reversed\n"))
      return(list(file = hit[1], flip = TRUE))
    }
  }
  stop("study ", study, ": no comparison matches '", cmp, "' in ", dge, ". Available: ", paste(gsub("__VS__", " vs ", labs), collapse = "; "))
}

se_from_p <- function(lfc, p) {
  se <- abs(lfc) / qnorm(pmax(p, 1e-300) / 2, lower.tail = FALSE)
  se[is.na(p) | p >= 1 | is.na(lfc) | lfc == 0 | !is.finite(se)] <- NA_real_
  se
}
gene_key <- function(ids) toupper(sub("^(ENS[A-Z]*[GT][0-9]+)\\.[0-9]+$", "\\1", ids, ignore.case = TRUE))

studies <- list()
info_rows <- list()
for (i in seq_len(nrow(st))) {
  s <- st$study[i]
  rt <- resolve_table(s, st$path[i], st$comparison[i])
  flip <- xor(rt$flip, tolower(st$reverse[i]) %in% c("yes", "y", "true", "1"))
  d <- read.delim(rt$file, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
  fc <- first_logfc(rt$file)
  if (is.na(fc) || !"PValue" %in% names(d)) stop("study ", s, ": ", rt$file, " has no logFC or PValue column")
  comp_id <- sub("^DGE_analysis_(comp[0-9]+)\\.txt$", "\\1", basename(rt$file))
  meth <- tryCatch(read.delim(file.path(dirname(rt$file), "de_methods.txt"), colClasses = "character", quote = "", check.names = FALSE),
                   error = function(e) NULL)
  mrow <- if (!is.null(meth) && "Comparison" %in% names(meth)) meth[meth$Comparison == comp_id, , drop = FALSE] else NULL
  method_txt <- if (!is.null(mrow) && nrow(mrow) && "Method" %in% names(mrow)) mrow$Method[1] else ""
  n <- suppressWarnings(as.numeric(st$n[i]))
  if (is.na(n) && !is.null(mrow) && nrow(mrow) && "Samples" %in% names(mrow)) {
    nums <- as.numeric(regmatches(mrow$Samples[1], gregexpr("[0-9]+", mrow$Samples[1]))[[1]])
    if (length(nums)) n <- if (grepl(" vs ", mrow$Samples[1], fixed = TRUE)) sum(nums) else nums[1]
  }
  lfc <- suppressWarnings(as.numeric(d[[fc]])) * if (flip) -1 else 1
  p <- suppressWarnings(as.numeric(d$PValue))
  if (all(is.na(p))) stop("study ", s, ": ", basename(rt$file), " has no p-values (a condition with a single sample), so it cannot be pooled")
  if ("logFC_SE" %in% names(d)) {
    se <- suppressWarnings(as.numeric(d$logFC_SE))
    se_src <- "logFC_SE column"
  } else {
    if (grepl("treat|glmTreat|H0: \\|log2FC\\|", method_txt, ignore.case = TRUE))
      stop("study ", s, ": ", basename(rt$file), " was tested against a minimum fold change (", method_txt, ") and has no logFC_SE column, ",
           "so the standard errors cannot be derived from its p-values. Run its differential expression again with this version of reanalyzerGSE.")
    se <- se_from_p(lfc, p)
    se_src <- "derived from the p-value (no logFC_SE column)"
  }
  bad <- is.na(lfc) | is.na(se) | se <= 0 | is.na(p)
  if ("DESeq2_excluded" %in% names(d)) bad <- bad | d$DESeq2_excluded %in% c("cooks_outlier", "zero_counts")
  key <- gene_key(as.character(d$Gene_ID))
  lcpm <- if ("logCPM" %in% names(d)) suppressWarnings(as.numeric(d$logCPM)) else rep(0, nrow(d))
  keep <- which(!bad)
  keep <- keep[order(-lcpm[keep])]
  dup <- duplicated(key[keep])
  keep <- keep[!dup]
  studies[[s]] <- data.frame(key = key[keep], id = as.character(d$Gene_ID[keep]), lfc = lfc[keep], se = se[keep], p = p[keep], stringsAsFactors = FALSE)
  fdr <- if ("FDR" %in% names(d)) suppressWarnings(as.numeric(d$FDR)) else rep(NA_real_, nrow(d))
  info_rows[[s]] <- data.frame(study = s, table = normalizePath(rt$file), comparison = gsub("__VS__", " vs ", sub("^logFC", "", fc)),
                               reversed = if (flip) "yes" else "no", method = method_txt, samples = if (is.na(n)) "" else n,
                               genes_in_table = nrow(d), genes_used = length(keep), duplicated_ids = sum(dup), SE = se_src,
                               DEGs_FDR_0.05 = sum(fdr < 0.05, na.rm = TRUE), stringsAsFactors = FALSE)
  cat(paste0("Study ", s, ": ", basename(rt$file), " (", info_rows[[s]]$comparison, if (flip) ", reversed" else "", "), ", length(keep), " of ", nrow(d),
             " genes usable, n = ", if (is.na(n)) "unknown" else n, ", SE from the ", se_src, "\n"))
}
study_info <- do.call(rbind, info_rows)
write.table(study_info, file.path(out_dir, "meta_studies.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
labels <- names(studies)
k_all <- length(labels)

keys <- unique(unlist(lapply(studies, `[[`, "key")))
mk <- function(col) {
  m <- matrix(NA_real_, nrow = length(keys), ncol = k_all, dimnames = list(keys, labels))
  for (s in labels) m[studies[[s]]$key, s] <- studies[[s]][[col]]
  m
}
LFC <- mk("lfc"); SE <- mk("se"); P <- mk("p")
ids <- keys
for (s in rev(labels)) ids[match(studies[[s]]$key, keys)] <- studies[[s]]$id

pairs <- utils::combn(labels, 2)
conc <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(j) {
  a <- pairs[1, j]; b <- pairs[2, j]
  both <- !is.na(LFC[, a]) & !is.na(LFC[, b])
  fa <- p.adjust(P[, a], "BH"); fb <- p.adjust(P[, b], "BH")
  sig <- both & ((!is.na(fa) & fa < 0.05) | (!is.na(fb) & fb < 0.05))
  r_all <- if (sum(both) >= 10) cor(LFC[both, a], LFC[both, b], method = "spearman") else NA_real_
  r_sig <- if (sum(sig) >= 10) cor(LFC[sig, a], LFC[sig, b], method = "spearman") else NA_real_
  r <- if (!is.na(r_sig)) r_sig else r_all
  smaller <- min(sum(!is.na(LFC[, a])), sum(!is.na(LFC[, b])))
  flag <- if (is.na(r)) "too few genes" else if (r < 0) "NEGATIVE: check the orientation of the contrasts" else if (r < 0.1) "weak" else "ok"
  if (smaller > 0 && sum(both) < 0.5 * smaller) flag <- paste0(flag, "; few shared genes: check that both use the same gene identifiers")
  data.frame(study_1 = a, study_2 = b, genes_shared = sum(both), spearman_all = round(r_all, 3), genes_significant_in_either = sum(sig),
             spearman_significant = round(r_sig, 3), sign_agreement_significant = if (sum(sig)) round(mean(sign(LFC[sig, a]) == sign(LFC[sig, b])), 3) else NA,
             flag = flag, stringsAsFactors = FALSE)
}))
write.table(conc, file.path(out_dir, "meta_concordance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nConcordance of the log2FC between studies (Spearman, over the genes significant in either study when 10 or more, otherwise over all shared genes):\n")
print(conc[, c("study_1", "study_2", "genes_shared", "spearman_all", "spearman_significant", "flag")], row.names = FALSE)
if (any(grepl("^NEGATIVE", conc$flag))) cat("\nWARNING: a negative correlation usually means that a study compares the conditions the other way round; set reverse=yes for it if so.\n")

k_gene <- rowSums(!is.na(SE))
use <- which(k_gene >= min_studies)
if (length(use) == 0) stop("no gene is measured in ", min_studies, " or more studies: check that the studies use the same gene identifiers")
cat(paste0("\n", length(use), " of ", length(keys), " genes are measured in ", min_studies, " or more studies\n"))

ctrl <- list(stepadj = 0.5, maxiter = 1000)
fit_one <- function(y, s) {
  r <- tryCatch(suppressWarnings(metafor::rma.uni(yi = y, sei = s, method = tau_method, test = test, control = ctrl)), error = function(e) NULL)
  if (is.null(r)) r <- tryCatch(suppressWarnings(metafor::rma.uni(yi = y, sei = s, method = "DL", test = test)), error = function(e) NULL)
  r
}
fit_gene <- function(i) {
  ok <- !is.na(SE[i, ])
  y <- LFC[i, ok]; s <- SE[i, ok]; k <- sum(ok)
  w <- 1 / s^2
  fe <- sum(w * y) / sum(w); fe_se <- sqrt(1 / sum(w))
  r <- fit_one(y, s)
  if (is.null(r)) return(c(k, rep(NA_real_, 11), fe, fe_se, 2 * pnorm(-abs(fe / fe_se))))
  est <- as.numeric(r$beta); tau2 <- r$tau2
  pi_half <- if (k >= 3) qt(0.975, k - 2) * sqrt(tau2 + r$se^2) else NA_real_
  c(k, est, r$se, r$ci.lb, r$ci.ub, r$pval, tau2, r$I2, r$QE, r$QEp, est - pi_half, est + pi_half, fe, fe_se, 2 * pnorm(-abs(fe / fe_se)))
}
run_par <- function(idx, fun) {
  nch <- min(length(idx), cores * 4)
  chunks <- if (nch <= 1) list(idx) else split(idx, cut(seq_along(idx), nch, labels = FALSE))
  out <- parallel::mclapply(chunks, function(ch) t(vapply(ch, fun, numeric(15))), mc.cores = cores)
  failed <- vapply(out, inherits, logical(1), "try-error")
  if (any(failed)) stop("a parallel worker failed: ", as.character(out[failed][[1]]))
  do.call(rbind, out)
}
cat("Fitting the random-effects model of every gene...\n")
res <- run_par(use, fit_gene)
colnames(res) <- c("k", "logFC_RE", "SE_RE", "CI_low", "CI_high", "PValue_RE", "tau2", "I2_percent", "Q", "Q_PValue",
                   "PI_low", "PI_high", "logFC_FE", "SE_FE", "PValue_FE")
out <- data.frame(Gene_ID = ids[use], res, check.names = FALSE, stringsAsFactors = FALSE)
out$FDR_RE <- p.adjust(out$PValue_RE, "BH")
out$FDR_FE <- p.adjust(out$PValue_FE, "BH")

n_vec <- suppressWarnings(as.numeric(study_info$samples))
wst <- if (anyNA(n_vec)) rep(1, k_all) else sqrt(n_vec)
Z <- sign(LFC[use, , drop = FALSE]) * qnorm(pmax(P[use, , drop = FALSE], 1e-300) / 2, lower.tail = FALSE)
Z[is.na(SE[use, , drop = FALSE])] <- NA
W <- matrix(wst, nrow = nrow(Z), ncol = k_all, byrow = TRUE)
W[is.na(Z)] <- 0
out$Stouffer_Z <- rowSums(W * ifelse(is.na(Z), 0, Z)) / sqrt(rowSums(W^2))
out$PValue_Stouffer <- 2 * pnorm(-abs(out$Stouffer_Z))
out$FDR_Stouffer <- p.adjust(out$PValue_Stouffer, "BH")
cat(paste0("Stouffer weights: ", if (anyNA(n_vec)) "equal (the number of samples of a study is unknown)" else "square root of the number of samples", "\n"))
same <- rowSums(sign(LFC[use, , drop = FALSE]) == sign(out$logFC_RE) & !is.na(SE[use, , drop = FALSE]), na.rm = TRUE)
out$same_direction <- paste0(same, "/", out$k)

if (k_all >= 3) {
  cat("Leave-one-out: fitting the model without each study in turn...\n")
  hits <- matrix(FALSE, nrow = length(use), ncol = k_all)
  for (j in seq_len(k_all)) {
    has_j <- !is.na(SE[use, j])
    k_left <- out$k - has_j
    est <- out$logFC_RE; p <- out$PValue_RE
    refit <- which(has_j & k_left >= min_studies)
    if (length(refit)) {
      fit_wo <- function(ii) {
        i <- use[ii]
        ok <- !is.na(SE[i, ]); ok[j] <- FALSE
        r <- fit_one(LFC[i, ok], SE[i, ok])
        if (is.null(r)) c(NA_real_, NA_real_, rep(0, 13)) else c(as.numeric(r$beta), r$pval, rep(0, 13))
      }
      rr <- run_par(refit, fit_wo)
      est[refit] <- rr[, 1]; p[refit] <- rr[, 2]
    }
    p[has_j & k_left < min_studies] <- NA
    f <- p.adjust(p, "BH")
    hits[, j] <- !is.na(f) & f <= 0.05 & sign(est) == sign(out$logFC_RE)
    cat(paste0("  without ", labels[j], ": ", sum(!is.na(f) & f <= 0.05), " genes at FDR <= 0.05\n"))
  }
  out$LOO_significant <- paste0(rowSums(hits), "/", k_all)
  out$Robust <- ifelse(out$FDR_RE <= 0.05 & rowSums(hits) == k_all, "yes", "no")
} else {
  out$LOO_significant <- NA
  out$Robust <- NA
  cat("Leave-one-out skipped: it needs 3 or more studies\n")
}

for (s in labels) {
  out[[paste0("logFC_", s)]] <- LFC[use, s]
  out[[paste0("SE_", s)]] <- SE[use, s]
  out[[paste0("PValue_", s)]] <- P[use, s]
}
out <- out[order(out$PValue_RE, -abs(out$logFC_RE)), ]
num_cols <- vapply(out, is.numeric, logical(1)) & !names(out) %in% "k"
out[num_cols] <- lapply(out[num_cols], signif, 5)
write.table(out, file.path(out_dir, "meta_analysis_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

sig_re <- sum(out$FDR_RE <= 0.05, na.rm = TRUE)
summary_txt <- c(
  paste0("Studies: ", k_all, " (", paste(labels, collapse = ", "), ")"),
  paste0("Genes pooled (in ", min_studies, " or more studies): ", nrow(out), "; in every study: ", sum(out$k == k_all)),
  paste0("Random effects (", tau_method, ", ", if (test == "knha") "Hartung-Knapp-Sidik-Jonkman" else "z", " test), FDR <= 0.05: ", sig_re,
         " (up ", sum(out$FDR_RE <= 0.05 & out$logFC_RE > 0, na.rm = TRUE), ", down ", sum(out$FDR_RE <= 0.05 & out$logFC_RE < 0, na.rm = TRUE), ")"),
  paste0("Fixed effect, FDR <= 0.05: ", sum(out$FDR_FE <= 0.05, na.rm = TRUE)),
  paste0("Stouffer, FDR <= 0.05: ", sum(out$FDR_Stouffer <= 0.05, na.rm = TRUE)),
  if (k_all >= 3) paste0("Robust (FDR <= 0.05 with the same direction without each study in turn): ", sum(out$Robust == "yes", na.rm = TRUE)) else NULL,
  paste0("Median I2 of the genes in 3 or more studies: ", round(median(out$I2_percent[out$k >= 3], na.rm = TRUE), 1), "%")
)
writeLines(summary_txt, file.path(out_dir, "meta_analysis_summary.txt"))
cat("\n"); cat(summary_txt, sep = "\n")

suppressMessages(library(ggplot2, quietly = TRUE, warn.conflicts = FALSE))
pdf(file.path(out_dir, "meta_analysis_plots.pdf"), width = 8, height = 7)
cm <- diag(1, k_all); dimnames(cm) <- list(labels, labels)
for (j in seq_len(nrow(conc))) {
  v <- if (!is.na(conc$spearman_significant[j])) conc$spearman_significant[j] else conc$spearman_all[j]
  cm[conc$study_1[j], conc$study_2[j]] <- cm[conc$study_2[j], conc$study_1[j]] <- v
}
cd <- as.data.frame(as.table(cm)); names(cd) <- c("a", "b", "r")
print(ggplot(cd, aes(a, b, fill = r)) + geom_tile(colour = "white") + geom_text(aes(label = ifelse(is.na(r), "", sprintf("%.2f", r)))) +
        scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-1, 1), name = "Spearman") +
        labs(title = "Concordance of the log2FC between studies", subtitle = "Genes significant in either study (all shared genes when fewer than 10)", x = NULL, y = NULL) +
        theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
vd <- out[!is.na(out$PValue_RE), ]
vd$class <- ifelse(vd$FDR_RE <= 0.05, if (k_all >= 3) ifelse(vd$Robust == "yes", "FDR <= 0.05, robust", "FDR <= 0.05") else "FDR <= 0.05", "not significant")
print(ggplot(vd, aes(logFC_RE, -log10(PValue_RE), colour = class)) + geom_point(size = 0.6, alpha = 0.7) +
        scale_colour_manual(values = c("FDR <= 0.05, robust" = "#b2182b", "FDR <= 0.05" = "#ef8a62", "not significant" = "grey70"), name = NULL) +
        labs(title = "Random-effects meta-analysis", x = "Pooled log2FC", y = "-log10 p-value") + theme_bw())
if (any(out$k >= 3))
  print(ggplot(out[out$k >= 3, ], aes(I2_percent)) + geom_histogram(bins = 40, fill = "grey40") +
          labs(title = "Heterogeneity between studies (genes in 3 or more studies)", x = "I2 (%)", y = "Genes") + theme_bw())
invisible(dev.off())

top <- head(out[!is.na(out$PValue_RE), ], 20)
if (nrow(top)) {
  pdf(file.path(out_dir, "meta_forest_top_genes.pdf"), width = 8, height = max(4, 1.5 + 0.35 * k_all))
  for (g in seq_len(nrow(top))) {
    i <- match(top$Gene_ID[g], ids)
    ok <- !is.na(SE[i, ])
    r <- fit_one(LFC[i, ok], SE[i, ok])
    if (is.null(r)) next
    metafor::forest(r, slab = labels[ok], header = c("Study", "log2FC [95% CI]"), xlab = "log2 fold change", addpred = sum(ok) >= 3)
    title(main = paste0(top$Gene_ID[g], "  (FDR ", signif(top$FDR_RE[g], 2), ", I2 ", round(top$I2_percent[g]), "%)"))
  }
  invisible(dev.off())
}

writeLines(c(
  "Meta-analysis of differential expression over several reanalyzerGSE runs (R_meta_analysis.R)",
  "",
  "Each study contributes the log2 fold change and its standard error (logFC_SE column of the DE table; derived from the p-value for",
  "tables of earlier versions) of the chosen comparison. Gene identifiers are matched without Ensembl version suffixes and case.",
  "Genes that DESeq2 did not test (DESeq2_excluded: cooks_outlier, zero_counts) count as not measured in that study.",
  paste0("Genes measured in ", min_studies, " or more studies are pooled."),
  "",
  "meta_analysis_results.tsv, one row per gene, sorted by the random-effects p-value:",
  "  k: studies pooled; logFC_RE, SE_RE, CI_low, CI_high, PValue_RE, FDR_RE: random-effects estimate, its 95% confidence interval and test",
  paste0("     (tau2 by ", tau_method, if (test == "knha") ", Hartung-Knapp-Sidik-Jonkman t-test with k - 1 degrees of freedom" else ", z-test", ");"),
  "  tau2, I2_percent, Q, Q_PValue: between-study variance, share of the variation due to heterogeneity, Cochran's Q and its p-value;",
  "  PI_low, PI_high: 95% prediction interval of the log2FC in a new study (t with k - 2 degrees of freedom, genes in 3 or more studies);",
  "  logFC_FE, SE_FE, PValue_FE, FDR_FE: inverse-variance fixed-effect estimate and test;",
  "  Stouffer_Z, PValue_Stouffer, FDR_Stouffer: directional Stouffer combination of the per-study p-values, weighted by the square root of",
  "     the number of samples (equal weights when unknown);",
  "  same_direction: studies whose log2FC has the sign of the pooled one;",
  "  LOO_significant, Robust: (3 or more studies) the runs without one study in which the gene stays at FDR <= 0.05 with the same direction,",
  "     and 'yes' when that holds in every run and in the full model;",
  "  logFC_<study>, SE_<study>, PValue_<study>: the input of each study.",
  "meta_studies.tsv: the table, comparison, method, samples, genes used and DEGs of each study.",
  "meta_concordance.tsv: Spearman correlation of the log2FC for each pair of studies; a negative one usually means a reversed contrast.",
  "meta_analysis_plots.pdf: the concordance heatmap, the volcano plot of the pooled estimates and the distribution of I2.",
  "meta_forest_top_genes.pdf: forest plots of the 20 genes with the lowest random-effects p-value.",
  "meta_analysis_summary.txt and meta_analysis.log: the numbers above and the log of the run.",
  "",
  "With few studies the random-effects test has little power, and the Hartung-Knapp-Sidik-Jonkman test (knha) is conservative;",
  "the prediction interval and I2 say how much the effect varies between studies."
), file.path(out_dir, "README_meta_analysis.txt"))
cat(paste0("\nDone ", format(Sys.time()), ". Results in ", normalizePath(out_dir), "\n"))
sink()
close(log_con)
