#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) if (length(args) >= i && !is.na(args[i]) && nzchar(args[i])) args[i] else default
dge_dir <- args[1]
organism <- args[2]
out_dir <- args[3]
cache_dir <- arg(4, file.path(out_dir, "network_cache"))
ortho_map <- arg(5, "")
minsize <- suppressWarnings(as.integer(arg(6, "5")))
if (is.na(minsize) || minsize < 1L) minsize <- 5L

.scripts_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
for (f in c("R_qs_helpers.R", "R_net_config.R", "R_gene_id_helpers.R", "R_ensembl_to_symbol.R")) source(file.path(.scripts_dir, f))
.rgse_net_configure()
suppressMessages(library(ggplot2, quietly = TRUE, warn.conflicts = FALSE))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dge_dir <- normalizePath(dge_dir)
out_dir <- normalizePath(out_dir)
cache_dir <- normalizePath(cache_dir)
if (nzchar(ortho_map) && file.exists(ortho_map)) ortho_map <- normalizePath(ortho_map)
options(omnipathr.logdir = file.path(out_dir, "omnipathr-log"))
setwd(out_dir)
info <- list(organism = organism, network = "CollecTRI", method = "decoupleR run_ulm", minsize = minsize)
write_info <- function(...) {
  kv <- c(info, list(...))
  writeLines(paste0(names(kv), "=", vapply(kv, function(v) gsub("[\r\n]+", " ", paste(v, collapse = ",")), "")),
             file.path(out_dir, "tf_activity_info.txt"))
}
finish_skip <- function(msg) {
  cat(msg, "\n")
  write_info(status = "skipped", message = msg)
  quit(save = "no", status = 0)
}

files <- list.files(dge_dir, pattern = "^DGE_analysis_comp[0-9]+\\.txt$", full.names = TRUE)
files <- files[order(as.integer(gsub("\\D", "", basename(files))))]
if (length(files) == 0) finish_skip("No DGE_analysis_comp*.txt table was found.")

org_info <- rgse_organism_info(organism)
native <- c("Homo sapiens" = "human", "Mus musculus" = "mouse", "Rattus norvegicus" = "rat")
net_org <- if (!is.null(org_info) && org_info$name %in% names(native)) unname(native[org_info$name]) else NA_character_
ortho <- NULL
if (is.na(net_org)) {
  if (!nzchar(ortho_map) || !file.exists(ortho_map))
    finish_skip(paste0("CollecTRI has the regulons of human, mouse and rat. The genes of ", organism,
                       " have to be mapped to their human orthologs first: enable -od/-ortho_detection with -faa/-proteome_faa."))
  ortho <- read.delim(ortho_map, colClasses = "character", check.names = FALSE, quote = "")
  ortho <- ortho[!is.na(ortho$human_symbol) & nzchar(ortho$human_symbol), c("query_gene", "human_symbol")]
  if (nrow(ortho) == 0) finish_skip("No gene of the human ortholog table has a human symbol.")
  net_org <- "human"
}
info$network_organism <- net_org
info$mapping <- if (is.null(ortho)) "symbols" else "human_orthologs"

cache_file <- file.path(cache_dir, paste0("collectri_", net_org, ".tsv"))
if (file.exists(cache_file) && file.size(cache_file) > 0) {
  net <- read.delim(cache_file, colClasses = c("character", "character", "numeric"), quote = "")
  cat(paste0("CollecTRI (", net_org, ") read from ", cache_file, "\n"))
} else {
  net <- .rgse_net_retry(suppressMessages(suppressWarnings(decoupleR::get_collectri(organism = net_org, split_complexes = FALSE))),
                         label = "CollecTRI from OmniPath")
  if (is.null(net) || nrow(net) == 0) finish_skip("The CollecTRI network could not be downloaded from OmniPath, see tf_activity.log.")
  net <- unique(as.data.frame(net)[, c("source", "target", "mor")])
  write.table(net, cache_file, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(paste0("CollecTRI (", net_org, ") downloaded from OmniPath and saved to ", cache_file, "\n"))
}
net <- net[!is.na(net$source) & !is.na(net$target) & !is.na(net$mor), ]
info$network_date <- format(file.mtime(cache_file), "%Y-%m-%d")
info$network_interactions <- nrow(net)
info$network_tfs <- length(unique(net$source))
cat(paste0("CollecTRI: ", nrow(net), " interactions of ", info$network_tfs, " TFs\n"))

tabs <- lapply(files, function(f) read.delim(f, check.names = FALSE, stringsAsFactors = FALSE, quote = ""))
all_ids <- unique(unlist(lapply(tabs, function(d) as.character(d$Gene_ID))))
net_targets <- unique(net$target)
target_of <- setNames(net_targets, toupper(net_targets))
key <- all_ids
if (!is.null(ortho)) {
  h <- ortho$human_symbol[match(toupper(all_ids), toupper(ortho$query_gene))]
  key <- ifelse(is.na(h), paste0("query:", all_ids), h)
} else if (is_ensembl_id(all_ids)) {
  gtf <- Sys.getenv("ANNOTATION_FILE", unset = "")
  gmap <- if (nzchar(gtf) && file.exists(gtf)) build_gtf_ensembl_map(gtf) else NULL
  if (!is.null(gmap)) {
    m <- gmap[toupper(strip_ensembl_version(all_ids))]
    key[!is.na(m)] <- unname(m[!is.na(m)])
  }
  left <- key == all_ids
  if (any(left) && identical(rgse_orgdb_check(org_info), "ok"))
    key[left] <- ensembl_to_symbol(all_ids[left], orgdb_name = rgse_orgdb_attach(org_info), symbol_keytype = rgse_symbol_keytype(org_info))
}
hit <- unname(target_of[toupper(key)])
key <- ifelse(is.na(hit), key, hit)
key <- setNames(key, all_ids)
info$genes <- length(all_ids)
info$genes_in_network <- sum(key %in% net_targets)
cat(paste0(info$genes_in_network, " of the ", length(all_ids), " genes of the DE tables are targets in CollecTRI\n"))
if (info$genes_in_network == 0) finish_skip("None of the genes of the DE tables is a target in CollecTRI: the gene identifiers could not be matched to gene symbols.")

summary_rows <- list(); all_res <- list(); labels <- character(0)
for (i in seq_along(files)) {
  d <- tabs[[i]]
  comp <- sub("^DGE_analysis_(comp[0-9]+)\\.txt$", "\\1", basename(files[i]))
  fc_col <- grep("^logFC", colnames(d), value = TRUE)[1]
  row <- data.frame(Comparison = comp, Label = "", Statistic = "", Genes = 0L, Genes_in_network = 0L,
                    TFs_tested = 0L, TFs_higher = 0L, TFs_lower = 0L, Status = "ok", stringsAsFactors = FALSE)
  if (is.na(fc_col)) {
    row$Status <- "no log2FC column"
    summary_rows[[comp]] <- row
    next
  }
  lab <- gsub("__VS__", " vs ", sub("^logFC", "", fc_col), fixed = TRUE)
  labels[comp] <- lab
  row$Label <- lab
  lfc <- suppressWarnings(as.numeric(d[[fc_col]]))
  p <- if ("PValue" %in% colnames(d)) suppressWarnings(as.numeric(d$PValue)) else rep(NA_real_, nrow(d))
  if (any(!is.na(p))) {
    stat <- sign(lfc) * qnorm(pmax(p, 1e-300) / 2, lower.tail = FALSE)
    row$Statistic <- "signed z of the p-value"
  } else {
    stat <- lfc
    row$Statistic <- "log2FC (no test)"
  }
  if ("DESeq2_excluded" %in% colnames(d)) stat[d$DESeq2_excluded %in% c("cooks_outlier", "zero_counts")] <- NA
  k <- unname(key[as.character(d$Gene_ID)])
  ok <- which(is.finite(stat) & !is.na(k))
  ok <- ok[order(-abs(stat[ok]))]
  ok <- ok[!duplicated(k[ok])]
  row$Genes <- length(ok)
  row$Genes_in_network <- sum(k[ok] %in% net_targets)
  mat <- matrix(stat[ok], ncol = 1, dimnames = list(k[ok], comp))
  res <- tryCatch(as.data.frame(decoupleR::run_ulm(mat = mat, network = net, .source = "source", .target = "target", .mor = "mor", minsize = minsize)),
                  error = function(e) e)
  if (inherits(res, "error") || nrow(res) == 0) {
    row$Status <- if (inherits(res, "error")) paste0("failed: ", conditionMessage(res)) else paste0("no TF with ", minsize, " or more measured targets")
    summary_rows[[comp]] <- row
    next
  }
  res$FDR <- p.adjust(res$p_value, "BH")
  res <- res[order(res$p_value, -abs(res$score)), ]
  sub_net <- net[net$target %in% rownames(mat), ]
  by_tf <- split(sub_net, sub_net$source)
  st_k <- setNames(stat[ok], k[ok])
  lfc_k <- setNames(lfc[ok], k[ok])
  shown <- function(g) ifelse(startsWith(g, "query:"), sub("^query:", "", g), g)
  top_targets <- mapply(function(tf, sc) {
    x <- by_tf[[tf]]
    if (is.null(x) || nrow(x) == 0) return("")
    contr <- x$mor * st_k[x$target] * sign(sc)
    o <- order(-contr)
    o <- head(o[contr[o] > 0], 5)
    if (length(o) == 0) return("")
    paste0(shown(x$target[o]), " (", sprintf("%.2f", lfc_k[x$target[o]]), ")", collapse = ", ")
  }, res$source, res$score)
  out <- data.frame(Comparison = comp, TF = res$source, score = signif(res$score, 4), p_value = signif(res$p_value, 4), FDR = signif(res$FDR, 4),
                    direction = ifelse(res$score > 0, "higher", "lower"),
                    targets_measured = vapply(res$source, function(tf) if (is.null(by_tf[[tf]])) 0L else nrow(by_tf[[tf]]), 0L),
                    top_targets = unname(top_targets), stringsAsFactors = FALSE)
  write.table(out[, -1], file.path(out_dir, paste0("tf_activity_", comp, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  row$TFs_tested <- nrow(out)
  row$TFs_higher <- sum(out$FDR < 0.05 & out$score > 0)
  row$TFs_lower <- sum(out$FDR < 0.05 & out$score < 0)
  summary_rows[[comp]] <- row
  all_res[[comp]] <- out
  cat(paste0(comp, " (", lab, "): ", row$Genes, " genes, ", nrow(out), " TFs tested, ", row$TFs_higher, " higher and ", row$TFs_lower,
             " lower at FDR < 0.05 (", row$Statistic, ")\n"))
}
summary_tab <- do.call(rbind, summary_rows)
write.table(summary_tab, file.path(out_dir, "tf_activity_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (length(all_res) == 0) finish_skip(paste0("No comparison could be scored: ", paste(unique(summary_tab$Status), collapse = "; ")))
long <- do.call(rbind, all_res)
write.table(long, file.path(out_dir, "tf_activity_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
wide <- reshape(long[, c("TF", "Comparison", "score")], idvar = "TF", timevar = "Comparison", direction = "wide")
colnames(wide) <- sub("^score\\.", "score_", colnames(wide))
write.table(wide, file.path(out_dir, "tf_activity_score_matrix.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

bar_plot <- function(r, title) {
  pos <- r[r$score > 0, ]
  pos <- head(pos[order(-pos$score), ], 15)
  neg <- r[r$score < 0, ]
  neg <- head(neg[order(neg$score), ], 15)
  b <- rbind(pos, neg)
  b$TF <- factor(b$TF, levels = unique(b$TF[order(b$score)]))
  b$sig <- factor(ifelse(b$FDR < 0.05, "FDR < 0.05", "FDR >= 0.05"), levels = c("FDR < 0.05", "FDR >= 0.05"))
  ggplot(b, aes(x = score, y = TF, fill = score > 0, alpha = sig)) +
    geom_col() +
    scale_fill_manual(values = c(`TRUE` = "#b2182b", `FALSE` = "#2166ac"), guide = "none") +
    scale_alpha_manual(values = c("FDR < 0.05" = 1, "FDR >= 0.05" = 0.35), name = NULL, drop = FALSE) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    labs(title = title, x = "Activity score (t-value of the univariate linear model)", y = NULL) +
    theme_bw(base_size = 10)
}
pdf(file.path(out_dir, "tf_activity_barplots.pdf"), width = 8, height = 7.5)
for (comp in names(all_res)) {
  r <- all_res[[comp]]
  p <- bar_plot(r, paste0(comp, ": ", labels[comp], " (the 15 highest and lowest scores)"))
  print(p)
  ggsave(file.path(out_dir, paste0("tf_activity_", comp, ".png")), p, width = 8, height = min(7.5, 1.5 + 0.2 * min(30, nrow(r))), dpi = 100)
}
invisible(dev.off())

if (length(all_res) > 1) {
  best <- tapply(long$FDR, long$TF, min)
  maxabs <- tapply(abs(long$score), long$TF, max)
  sig <- names(best)[best < 0.05]
  tfs <- if (length(sig) > 0) head(sig[order(-maxabs[sig])], 40) else head(names(sort(-maxabs)), 25)
  hm <- long[long$TF %in% tfs, ]
  m <- tapply(hm$score, list(hm$TF, hm$Comparison), function(x) x[1])
  m[is.na(m)] <- 0
  tf_order <- if (nrow(m) > 2) rownames(m)[hclust(dist(m))$order] else rownames(m)
  hm$TF <- factor(hm$TF, levels = tf_order)
  hm$Comparison <- factor(paste0(hm$Comparison, ": ", labels[hm$Comparison]), levels = paste0(names(all_res), ": ", labels[names(all_res)]))
  title <- if (length(sig) > 0) "TFs with FDR < 0.05 in any comparison (* marks FDR < 0.05)" else "No TF with FDR < 0.05: the 25 with the largest scores"
  p <- ggplot(hm, aes(x = Comparison, y = TF, fill = score)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(FDR < 0.05, "*", "")), vjust = 0.75) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, name = "Score") +
    labs(title = title, x = NULL, y = NULL) +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  h <- min(12, 2 + 0.22 * length(tfs))
  w <- min(14, 4 + 0.5 * length(all_res))
  ggsave(file.path(out_dir, "tf_activity_heatmap.pdf"), p, width = w, height = h)
  ggsave(file.path(out_dir, "tf_activity_heatmap.png"), p, width = w, height = h, dpi = 100)
}

writeLines(c(
  "Transcription factor activity of each comparison (reanalyzerGSE)",
  "",
  "The activity of each transcription factor (TF) is inferred from the expression changes of its targets in CollecTRI,",
  "a curated collection of signed TF-target interactions (activation +1, repression -1), retrieved from OmniPath with decoupleR.",
  "For each comparison, decoupleR's univariate linear model (run_ulm) regresses the gene statistic on the TF's interaction signs.",
  "The gene statistic is the signed z of the p-value of the differential expression test (sign of the log2FC, size from the p-value),",
  "or the log2FC when the comparison has no test (a condition with a single sample).",
  "A positive score means that the targets change as the TF's regulation predicts for a TF more active in the first condition of",
  "the comparison (the positive log2FC side); a negative score, less active. TFs with fewer than the minimum number of measured",
  "targets are not tested. The p-values are adjusted by Benjamini-Hochberg within each comparison.",
  if (identical(info$mapping, "human_orthologs")) "The genes were mapped to their human orthologs (orthologs_human/gene_to_human.tsv) and scored with the human CollecTRI regulons." else NULL,
  "",
  "tf_activity_summary.tsv: per comparison, the statistic used, the genes scored, those that are targets in CollecTRI, the TFs tested, and those higher and lower at FDR < 0.05.",
  "tf_activity_<comparison>.tsv: every TF tested, with its score, p-value, FDR, direction, the number of measured targets and the five targets that weigh most in the score (with their log2FC).",
  "tf_activity_all.tsv: the same for every comparison; tf_activity_score_matrix.tsv: the scores as a TF x comparison table.",
  "tf_activity_barplots.pdf and tf_activity_<comparison>.png: the 15 highest and lowest scores of each comparison.",
  "tf_activity_heatmap.pdf/.png: (with two or more comparisons) the scores of the TFs with FDR < 0.05 in any comparison.",
  paste0("The CollecTRI network was saved on ", info$network_date, " in reads_study_info/collectri_cache/ of the project; delete that file to download it again.")
), file.path(out_dir, "README_tf_activity.txt"))

write_info(status = "done", comparisons = names(all_res), genes = info$genes, genes_in_network = info$genes_in_network)
cat("Done\n")
