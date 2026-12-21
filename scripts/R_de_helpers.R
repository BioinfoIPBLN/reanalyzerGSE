rgse_de_settings <- function() {
  lfc <- suppressWarnings(as.numeric(Sys.getenv("RGSE_LFC_THRESHOLD", "0")))
  if (is.na(lfc) || lfc < 0) lfc <- 0
  list(edger_test = tolower(Sys.getenv("RGSE_EDGER_TEST", "ql")),
       edger_dispersion = tolower(Sys.getenv("RGSE_EDGER_DISPERSION", "estimatedisp")),
       lfc = lfc,
       shrink = tolower(Sys.getenv("RGSE_LFC_SHRINK", "no")))
}

rgse_parse_covariates <- function(covariab, covariab_format) {
  if (is.null(covariab) || is.na(covariab) || covariab %in% c("none", "")) return(NULL)
  vals <- lapply(strsplit(as.character(covariab), ";", fixed = TRUE)[[1]], function(v) trimws(strsplit(v, ",", fixed = TRUE)[[1]]))
  fmts <- rep_len(trimws(strsplit(as.character(covariab_format), ";", fixed = TRUE)[[1]]), length(vals))
  n <- lengths(vals)
  if (length(unique(n)) != 1) stop("Every covariable given in -C must have one value per sample; got ", paste(n, collapse = ", "), " values")
  covs <- as.data.frame(lapply(seq_along(vals), function(k) if (fmts[k] == "fact") factor(vals[[k]]) else as.numeric(vals[[k]])))
  colnames(covs) <- paste0("Cov", seq_along(vals))
  if (any(sapply(covs, function(x) is.numeric(x) && anyNA(x)))) stop("A covariable declared 'num' in -Cf has non-numeric values: ", covariab)
  covs
}

rgse_subset_covariates <- function(covs, keep) {
  if (is.null(covs)) return(NULL)
  if (length(keep) == nrow(covs)) covs <- covs[keep, , drop = FALSE]
  covs
}

rgse_covariates_for_batch_removal <- function(covs) {
  if (is.null(covs)) return(NULL)
  covs <- droplevels(covs)
  m <- model.matrix(~ ., data = covs)
  m[, colnames(m) != "(Intercept)", drop = FALSE]
}

rgse_covariate_design <- function(Treat, covs, label = "") {
  Treat <- droplevels(as.factor(Treat))
  notes <- character(0)
  if (!is.null(covs)) {
    if (nrow(covs) != length(Treat)) stop("The covariables have ", nrow(covs), " values but the design has ", length(Treat), " samples", if (nzchar(label)) paste0(" (", label, ")"))
    covs <- droplevels(covs)
    const <- sapply(covs, function(x) length(unique(x)) < 2)
    if (any(const)) {
      notes <- c(notes, paste0("constant in these samples, not used: ", paste(colnames(covs)[const], collapse = ", ")))
      covs <- covs[, !const, drop = FALSE]
    }
  }
  build <- function(cv) {
    if (is.null(cv) || ncol(cv) == 0) return(model.matrix(~0 + Treat))
    model.matrix(as.formula(paste("~0 + Treat +", paste(colnames(cv), collapse = " + "))), data = cbind(data.frame(Treat = Treat), cv))
  }
  design <- build(covs)
  while (!is.null(covs) && ncol(covs) > 0 && qr(design)$rank < ncol(design)) {
    notes <- c(notes, paste0("confounded with the condition or with another covariable, not used: ", colnames(covs)[ncol(covs)]))
    covs <- covs[, -ncol(covs), drop = FALSE]
    design <- build(covs)
  }
  if (!is.null(covs) && ncol(covs) == 0) covs <- NULL
  list(design = design, covs = covs, notes = notes)
}

rgse_contrast <- function(design, comp) {
  idx <- match(paste0("Treat", sub("^__", "", comp)), colnames(design))
  if (length(idx) != 2 || anyNA(idx)) {
    idx <- match(paste0("Treat", comp), colnames(design))
  }
  if (length(idx) != 2 || anyNA(idx)) stop("The comparison ", paste(comp, collapse = " vs "), " could not be matched to the design columns: ", paste(colnames(design), collapse = ", "))
  contrast <- rep(0, ncol(design))
  contrast[idx] <- c(1, -1)
  contrast
}

rgse_de_method_label <- function(engine, settings, covs) {
  cov_txt <- if (is.null(covs)) "" else paste0(" + ", paste(colnames(covs), collapse = " + "))
  lfc_txt <- if (settings$lfc > 0) paste0(", H0: |log2FC| <= ", settings$lfc) else ""
  switch(engine,
         edgeR = if (settings$edger_test == "exact" && is.null(covs) && settings$lfc == 0) paste0("edgeR exactTest (~ condition", if (identical(settings$edger_dispersion, "classic")) ", classic common and tagwise dispersion" else "", ")")
                 else paste0("edgeR quasi-likelihood ", if (settings$lfc > 0) "glmTreat" else "F-test", " (~0 + condition", cov_txt, lfc_txt, ")"),
         DESeq2 = paste0("DESeq2 Wald test (~", sub("^ \\+ ", " ", paste0(cov_txt, " + condition")), lfc_txt,
                         if (settings$shrink == "yes") paste0(", shrunkLFC by lfcShrink type ", if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal") else "", ")"),
         limma = paste0("limma-voom moderated ", if (settings$lfc > 0) "treat" else "t-test", " (~0 + condition", cov_txt, lfc_txt, ", robust eBayes)"),
         wilcoxon = "Wilcoxon rank-sum test on TMM-normalised CPM (covariables and the fold-change threshold do not apply)",
         engine)
}

rgse_se_from_p <- function(logFC, p) {
  se <- abs(logFC) / qnorm(pmax(p, 1e-300) / 2, lower.tail = FALSE)
  se[is.na(p) | p >= 1 | is.na(logFC) | logFC == 0 | !is.finite(se)] <- NA_real_
  se
}

rgse_deseq2_excluded <- function(res) {
  ifelse(!is.na(res$baseMean) & res$baseMean == 0, "zero_counts",
         ifelse(is.na(res$pvalue), "cooks_outlier", ifelse(is.na(res$padj), "independent_filtering", "no")))
}

rgse_limma_se <- function(fit) as.vector(fit$stdev.unscaled[, 1] * sqrt(fit$s2.post))

rgse_de_table <- function(y, logFC, logCPM, stat, stat_name, p, fdr) {
  tab <- data.frame(Gene_ID = y$genes$Gene_ID, Length = y$genes$Length, logFC = logFC, logCPM = logCPM, stringsAsFactors = FALSE)
  if (!is.null(stat)) tab[[stat_name]] <- stat
  tab$PValue <- p
  tab$FDR <- fdr
  rownames(tab) <- rownames(y)
  tab
}

.rgse_bcv_cache <- new.env()

rgse_common_bcv <- function(y, design = NULL) {
  key <- paste(c(dim(y), colnames(y), as.character(y$samples$group), if (!is.null(design)) c(dim(design), design)), collapse = "\r")
  if (!is.null(.rgse_bcv_cache[[key]])) return(.rgse_bcv_cache[[key]])
  bcv <- tryCatch(suppressWarnings({
    d <- if (is.null(design)) edgeR::estimateDisp(y, robust = TRUE) else edgeR::estimateDisp(y, design, robust = TRUE)
    sqrt(d$common.dispersion)
  }), error = function(e) NA_real_)
  if (length(bcv) != 1 || !is.finite(bcv)) bcv <- NA_real_
  .rgse_bcv_cache[[key]] <- bcv
  bcv
}

rgse_bcv_txt <- function(bcv) if (is.null(bcv) || length(bcv) != 1 || is.na(bcv)) "" else as.character(signif(bcv, 3))

rgse_pair_key <- function(comp) paste(sort(sub("^__", "", as.character(comp))), collapse = "\r")

rgse_fixed_bcv_spec <- function(txt = Sys.getenv("RGSE_FIXED_BCV", "none")) {
  spec <- list(default = NA_real_, pairs = numeric(0), labels = character(0))
  txt <- trimws(txt)
  if (txt %in% c("", "none")) return(spec)
  for (entry in trimws(strsplit(txt, ",", fixed = TRUE)[[1]])) {
    if (entry == "") next
    v <- suppressWarnings(as.numeric(trimws(sub("^.*=", "", entry))))
    if (is.na(v) || v <= 0) stop("fixed_bcv: '", entry, "' does not end in a positive number")
    if (!grepl("=", entry, fixed = TRUE)) {
      spec$default <- v
      next
    }
    key <- trimws(sub("=[^=]*$", "", entry))
    conds <- trimws(strsplit(key, "_vs_", fixed = TRUE)[[1]])
    if (length(conds) != 2 || any(conds == "")) stop("fixed_bcv: '", entry, "' should read <condition1>_vs_<condition2>=<BCV>")
    k <- rgse_pair_key(conds)
    spec$pairs[k] <- v
    spec$labels[k] <- key
  }
  spec
}

rgse_fixed_bcv_for <- function(spec, comp) {
  k <- rgse_pair_key(comp)
  if (k %in% names(spec$pairs)) unname(spec$pairs[k]) else spec$default
}

rgse_fixed_bcv_test <- function(y, comp, bcv) {
  et <- edgeR::exactTest(y, pair = rev(comp), dispersion = bcv^2)
  tt <- edgeR::topTags(et, n = Inf, sort.by = "none")$table
  tab <- data.frame(Gene_ID = tt$Gene_ID, Length = tt$Length, logFC = tt$logFC, logCPM = tt$logCPM, PValue = tt$PValue, FDR = tt$FDR, stringsAsFactors = FALSE)
  tab$lfcSE <- rgse_se_from_p(tab$logFC, tab$PValue)
  rownames(tab) <- tab$Gene_ID
  list(table = tab, bcv = bcv,
       method = paste0("edgeR exactTest at a fixed BCV of ", bcv, " (dispersion ", signif(bcv^2, 4), "), as a condition has a single sample"))
}

rgse_adjust_counts <- function(count_matrix, a) {
  adjusted <- NULL
  if (!is.null(a$covs)) {
    adjusted <- limma::removeBatchEffect(x = edgeR::cpm(count_matrix, log = TRUE, prior.count = 2),
                                         covariates = rgse_covariates_for_batch_removal(a$covs), group = a$condition)
  }
  if (!is.null(a$batch)) {
    as_fmt <- function(v) if (a$batch_format == "fact") as.factor(v) else as.numeric(v)
    if (is.null(a$biological)) {
      adjusted <- sva::ComBat_seq(count_matrix, batch = as_fmt(a$batch), group = NULL)
    } else if (is.matrix(a$biological)) {
      adjusted <- sva::ComBat_seq(count_matrix, batch = as_fmt(a$batch), group = NULL, covar_mod = a$biological)
    } else {
      adjusted <- sva::ComBat_seq(count_matrix, batch = as_fmt(a$batch), group = as_fmt(a$biological))
    }
  }
  if (is.null(adjusted)) return(NULL)
  if ((!is.null(a$covs) && is.null(a$batch)) || any(adjusted < 0)) {
    quant <- matrix(0, nrow = nrow(count_matrix), ncol = ncol(count_matrix), dimnames = dimnames(adjusted))
    for (i in seq_len(ncol(quant))) quant[, i] <- sort(count_matrix[, i])[rank(adjusted[, i], ties.method = "first")]
    adjusted <- quant
  }
  adjusted
}

rgse_subset_adjust_inputs <- function(a, idx) {
  if (is.null(a)) return(NULL)
  a$condition <- a$condition[idx]
  if (!is.null(a$covs)) {
    a$covs <- droplevels(a$covs[idx, , drop = FALSE])
    a$covs <- a$covs[, vapply(a$covs, function(x) length(unique(x)) > 1, logical(1)), drop = FALSE]
    if (ncol(a$covs) == 0) a$covs <- NULL
  }
  if (!is.null(a$batch)) a$batch <- a$batch[idx]
  if (!is.null(a$biological)) a$biological <- if (is.matrix(a$biological)) a$biological[idx, , drop = FALSE] else a$biological[idx]
  if (!is.null(a$batch) && length(unique(a$batch)) < 2) {
    a$batch <- NULL
    a$biological <- NULL
  }
  a
}

rgse_de_test <- function(y, comp, covs = NULL, engine = "edgeR", settings = rgse_de_settings()) {
  bcv <- NULL
  groups <- as.character(y$samples$group)
  cd <- rgse_covariate_design(groups, covs)
  covs <- cd$covs
  design <- cd$design
  rownames(design) <- colnames(y)
  out_cols <- function(logFC, logCPM, stat, stat_name, p, fdr) rgse_de_table(y, logFC, logCPM, stat, stat_name, p, fdr)
  if (engine == "edgeR") {
    if (settings$edger_test == "exact" && is.null(covs) && settings$lfc == 0) {
      if (identical(settings$edger_dispersion, "classic")) {
        y$trended.dispersion <- NULL
        y$tagwise.dispersion <- NULL
        y <- edgeR::estimateCommonDisp(y)
        if (!is.na(y$common.dispersion)) y <- edgeR::estimateTagwiseDisp(y)
      } else if (is.null(y$common.dispersion)) y <- edgeR::estimateDisp(y, robust = TRUE)
      bcv <- if (is.na(y$common.dispersion)) NA_real_ else sqrt(y$common.dispersion)
      if (is.na(y$common.dispersion)) y$common.dispersion <- 0.4^2
      tab <- edgeR::topTags(edgeR::exactTest(y, pair = rev(comp)), n = nrow(y), adjust.method = "BH", sort.by = "PValue")$table
      tab$lfcSE <- rgse_se_from_p(tab$logFC, tab$PValue)
    } else {
      if (ncol(y) - ncol(design) < 1) stop("no residual degrees of freedom for the quasi-likelihood fit")
      fit <- edgeR::glmQLFit(y, design, robust = TRUE)
      contrast <- rgse_contrast(design, comp)
      res <- if (settings$lfc > 0) edgeR::glmTreat(fit, contrast = contrast, lfc = settings$lfc) else edgeR::glmQLFTest(fit, contrast = contrast)
      tab <- edgeR::topTags(res, n = nrow(y), adjust.method = "BH", sort.by = "PValue")$table
      tab$unshrunk.logFC <- NULL
      p0 <- if (settings$lfc > 0) edgeR::glmQLFTest(fit, contrast = contrast)$table[rownames(tab), "PValue"] else tab$PValue
      tab$lfcSE <- rgse_se_from_p(tab$logFC, p0)
    }
  } else if (engine == "DESeq2") {
    counts_mat <- round(as.matrix(y$counts)); mode(counts_mat) <- "integer"
    coldata <- data.frame(condition = factor(sub("^__", "", groups)), row.names = colnames(counts_mat))
    if (!is.null(covs)) coldata <- cbind(coldata, covs)
    form <- as.formula(paste("~", paste(c(colnames(covs), "condition"), collapse = " + ")))
    dds <- DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(countData = counts_mat, colData = coldata, design = form), quiet = TRUE)
    ctr <- c("condition", sub("^__", "", comp[1]), sub("^__", "", comp[2]))
    res <- DESeq2::results(dds, contrast = ctr, lfcThreshold = settings$lfc, altHypothesis = "greaterAbs")
    tab <- out_cols(res$log2FoldChange, edgeR::aveLogCPM(y), res$stat, "stat", res$pvalue, res$padj)
    tab$PValue[is.na(tab$PValue)] <- 1
    tab$FDR[is.na(tab$FDR)] <- 1
    tab$lfcSE <- res$lfcSE
    if (settings$shrink == "yes") {
      shr_type <- if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal"
      shr <- suppressMessages(DESeq2::lfcShrink(dds, contrast = ctr, res = res, type = shr_type, quiet = TRUE))
      tab$shrunkLFC <- shr$log2FoldChange
    }
    tab$DESeq2_excluded <- rgse_deseq2_excluded(res)
    tab <- tab[order(tab$PValue), ]
  } else if (engine == "limma") {
    if (ncol(y) - ncol(design) < 1) stop("no residual degrees of freedom for limma")
    v <- limma::voom(y, design)
    fit <- limma::contrasts.fit(limma::lmFit(v, design), rgse_contrast(design, comp))
    if (settings$lfc > 0) {
      fit <- limma::treat(fit, lfc = settings$lfc, robust = TRUE)
      tt <- limma::topTreat(fit, coef = 1, number = Inf, sort.by = "none")
    } else {
      fit <- limma::eBayes(fit, robust = TRUE)
      tt <- limma::topTable(fit, coef = 1, number = Inf, sort.by = "none")
    }
    tab <- out_cols(tt$logFC, tt$AveExpr, tt$t, "t", tt$P.Value, tt$adj.P.Val)
    tab$lfcSE <- rgse_limma_se(fit)
    tab <- tab[order(tab$PValue), ]
  } else if (engine == "wilcoxon") {
    g1 <- groups == comp[1]; g2 <- groups == comp[2]
    if (min(sum(g1), sum(g2)) < 8) cat(paste0("WARNING: the Wilcoxon rank-sum test with ", sum(g1), " vs ", sum(g2), " samples has little power and coarse p-values; it is meant for about 8 or more samples per condition\n"))
    cpm_m <- edgeR::cpm(y)
    lcpm <- edgeR::cpm(y, log = TRUE, prior.count = 2)
    w <- t(apply(cpm_m, 1, function(x) {
      r <- suppressWarnings(wilcox.test(x[g1], x[g2]))
      c(r$statistic, r$p.value)
    }))
    p <- w[, 2]; p[is.na(p)] <- 1
    tab <- out_cols(rowMeans(lcpm[, g1, drop = FALSE]) - rowMeans(lcpm[, g2, drop = FALSE]), edgeR::aveLogCPM(y), w[, 1], "W", p, p.adjust(p, "BH"))
    row_var <- function(m) if (ncol(m) < 2) rep(NA_real_, nrow(m)) else rowSums((m - rowMeans(m))^2) / (ncol(m) - 1)
    tab$lfcSE <- sqrt(row_var(lcpm[, g1, drop = FALSE]) / sum(g1) + row_var(lcpm[, g2, drop = FALSE]) / sum(g2))
    tab <- tab[order(tab$PValue), ]
  } else {
    stop("Unknown differential expression engine: ", engine)
  }
  if (is.null(bcv)) bcv <- rgse_common_bcv(y, design)
  list(table = tab, method = rgse_de_method_label(engine, settings, covs), notes = cd$notes, bcv = bcv)
}

rgse_replicate_outliers <- function(y, comp, ids = colnames(y)) {
  groups <- as.character(y$samples$group)
  lcpm <- edgeR::cpm(y, log = TRUE)
  cutoff <- log2(10 / (median(y$samples$lib.size) * 1e-6) + 2 / (mean(y$samples$lib.size) * 1e-6))
  calls <- rep("", nrow(lcpm))
  for (g in comp) {
    idx <- which(groups == g)
    if (length(idx) < 3) next
    for (i in idx) {
      peers <- lapply(setdiff(idx, i), function(j) lcpm[, j])
      other_max <- do.call(pmax, peers)
      other_min <- do.call(pmin, peers)
      lab <- ifelse(lcpm[, i] - other_max >= 1 & lcpm[, i] >= cutoff, paste(ids[i], "up"),
                    ifelse(lcpm[, i] - other_min <= -1 & other_min >= cutoff, paste(ids[i], "down"), ""))
      calls <- ifelse(nzchar(lab), ifelse(nzchar(calls), paste0(calls, ", ", lab), lab), calls)
    }
  }
  calls[!nzchar(calls)] <- "no"
  setNames(calls, rownames(y))
}

rgse_parse_contrasts <- function(txt) {
  items <- trimws(strsplit(txt, ";", fixed = TRUE)[[1]])
  items <- items[nzchar(items)]
  if (!length(items) || any(!grepl("=", items, fixed = TRUE))) stop("every contrast in -Dcon/design_contrasts must be 'name=expression', separated by ';'")
  nm <- make.names(trimws(sub("=.*$", "", items)), unique = TRUE)
  setNames(trimws(sub("^[^=]*=", "", items)), nm)
}

rgse_custom_design <- function(meta, formula_txt) {
  design <- model.matrix(as.formula(formula_txt), data = meta)
  colnames(design) <- make.names(colnames(design), unique = TRUE)
  empty <- colSums(abs(design)) == 0
  if (any(empty)) design <- design[, !empty, drop = FALSE]
  if (qr(design)$rank < ncol(design)) stop("the custom model ", formula_txt, " is not of full rank with these samples (coefficients: ", paste(colnames(design), collapse = ", "), "); drop a term or a confounded covariable")
  if (nrow(design) - ncol(design) < 1) stop("the custom model ", formula_txt, " leaves no residual degrees of freedom (", nrow(design), " samples, ", ncol(design), " coefficients)")
  rownames(design) <- rownames(meta)
  design
}

rgse_contrast_matrix <- function(contrasts, design) {
  cm <- tryCatch(limma::makeContrasts(contrasts = unname(contrasts), levels = design),
                 error = function(e) stop("a contrast could not be built from the coefficients ", paste(colnames(design), collapse = ", "), ": ", conditionMessage(e)))
  colnames(cm) <- names(contrasts)
  cm
}

rgse_de_test_contrast <- function(y, design, cvec, engine = "edgeR", settings = rgse_de_settings(), label = "") {
  lfc_txt <- if (settings$lfc > 0) paste0(", H0: |log2FC| <= ", settings$lfc) else ""
  if (engine == "edgeR") {
    y <- edgeR::estimateDisp(y, design, robust = TRUE)
    bcv <- if (is.na(y$common.dispersion)) NA_real_ else sqrt(y$common.dispersion)
    fit <- edgeR::glmQLFit(y, design, robust = TRUE)
    res <- if (settings$lfc > 0) edgeR::glmTreat(fit, contrast = cvec, lfc = settings$lfc) else edgeR::glmQLFTest(fit, contrast = cvec)
    tab <- edgeR::topTags(res, n = nrow(y), adjust.method = "BH", sort.by = "PValue")$table
    tab$unshrunk.logFC <- NULL
    p0 <- if (settings$lfc > 0) edgeR::glmQLFTest(fit, contrast = cvec)$table[rownames(tab), "PValue"] else tab$PValue
    tab$lfcSE <- rgse_se_from_p(tab$logFC, p0)
    method <- paste0("edgeR quasi-likelihood ", if (settings$lfc > 0) "glmTreat" else "F-test")
  } else if (engine == "DESeq2") {
    counts_mat <- round(as.matrix(y$counts)); mode(counts_mat) <- "integer"
    coldata <- data.frame(sample = colnames(counts_mat), row.names = colnames(counts_mat))
    dds <- DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(countData = counts_mat, colData = coldata, design = design), quiet = TRUE)
    res <- DESeq2::results(dds, contrast = cvec, lfcThreshold = settings$lfc, altHypothesis = "greaterAbs")
    tab <- rgse_de_table(y, res$log2FoldChange, edgeR::aveLogCPM(y), res$stat, "stat", res$pvalue, res$padj)
    tab$PValue[is.na(tab$PValue)] <- 1
    tab$FDR[is.na(tab$FDR)] <- 1
    tab$lfcSE <- res$lfcSE
    if (settings$shrink == "yes" && requireNamespace("ashr", quietly = TRUE)) {
      shr <- suppressMessages(DESeq2::lfcShrink(dds, contrast = cvec, res = res, type = "ashr", quiet = TRUE))
      tab$shrunkLFC <- shr$log2FoldChange
    }
    tab$DESeq2_excluded <- rgse_deseq2_excluded(res)
    tab <- tab[order(tab$PValue), ]
    method <- "DESeq2 Wald test"
  } else if (engine == "limma") {
    v <- limma::voom(y, design)
    fit <- limma::contrasts.fit(limma::lmFit(v, design), cvec)
    if (settings$lfc > 0) {
      fit <- limma::treat(fit, lfc = settings$lfc, robust = TRUE)
      tt <- limma::topTreat(fit, coef = 1, number = Inf, sort.by = "none")
    } else {
      fit <- limma::eBayes(fit, robust = TRUE)
      tt <- limma::topTable(fit, coef = 1, number = Inf, sort.by = "none")
    }
    tab <- rgse_de_table(y, tt$logFC, tt$AveExpr, tt$t, "t", tt$P.Value, tt$adj.P.Val)
    tab$lfcSE <- rgse_limma_se(fit)
    tab <- tab[order(tab$PValue), ]
    method <- paste0("limma-voom moderated ", if (settings$lfc > 0) "treat" else "t-test")
  } else {
    stop("the custom model needs edgeR, DESeq2 or limma, not ", engine)
  }
  if (engine != "edgeR") bcv <- rgse_common_bcv(y, design)
  list(table = tab, method = paste0(method, " (custom model", if (nzchar(label)) paste0(" ", label) else "", lfc_txt, ")"), bcv = bcv)
}

rgse_design_key <- function(v) paste(match(as.character(v), unique(as.character(v))), collapse = ",")

rgse_design_number <- function(files) suppressWarnings(as.integer(sub("^design_possible_full_?([0-9]+).*$", "\\1", basename(files))))

rgse_select_designs <- function(files, verbose = TRUE, selection = Sys.getenv("RGSE_DESIGN_SELECT", "")) {
  if (!nzchar(selection) || length(files) == 0) return(files)
  wanted <- as.integer(strsplit(selection, ",", fixed = TRUE)[[1]])
  num <- rgse_design_number(files)
  absent <- setdiff(wanted, num)
  if (length(absent)) stop("design_custom asks for design(s) ", paste(absent, collapse = ", "), ", but the designs in reads_study_info are ",
                           paste(sort(unique(num[!is.na(num)])), collapse = ", "), " (their groups are in possible_designs_all.txt)")
  if (verbose) cat(paste0("\nDesign(s) selected with design_custom: ", paste(basename(files[num %in% wanted]), collapse = ", "), "\n"))
  files[num %in% wanted]
}

rgse_design_files <- function(info_dir, verbose = TRUE) {
  files <- list.files(pattern = "design_possible_full", recursive = TRUE, full.names = TRUE, path = info_dir)
  if (length(files) == 0) return(files)
  files <- files[order(rgse_design_number(files), files)]
  files <- rgse_select_designs(files, verbose)
  keys <- vapply(files, function(z) tryCatch(rgse_design_key(read.table(z, header = FALSE, blank.lines.skip = FALSE)$V1),
                                             error = function(e) z), character(1))
  dup <- duplicated(keys)
  if (verbose && any(dup)) cat(paste0("\nDesign(s) grouping the samples exactly like an earlier design, not analysed again: ",
                                      paste(basename(files[dup]), collapse = ", "), "\n"))
  unname(files[!dup])
}
