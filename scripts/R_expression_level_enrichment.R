#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) if (length(args) >= i && !is.na(args[i]) && nzchar(args[i])) args[i] else default
final_dir <- args[1]
samples_info <- args[2]
organism <- args[3]
out_dir <- args[4]
uni <- arg(5, "detected")
padj <- arg(6, "BH")
minGS <- as.numeric(arg(7, "10"))
maxGS <- as.numeric(arg(8, "500"))
go_file <- arg(9, "")
kegg_file <- arg(10, "")
cores <- suppressWarnings(as.integer(arg(11, "1")))
if (is.na(cores) || cores < 1L) cores <- 1L
trigger <- arg(12, "yes")

.scripts_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
for (f in c("R_qs_helpers.R", "R_net_config.R", "R_gene_id_helpers.R", "R_ensembl_to_symbol.R")) source(file.path(.scripts_dir, f))
.rgse_net_configure()
suppressMessages(library(clusterProfiler, quietly = TRUE, warn.conflicts = FALSE))
suppressMessages(library(ggplot2, quietly = TRUE, warn.conflicts = FALSE))

dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
info <- list(trigger = trigger, universe = uni, p_adjust = padj, organism = organism)
write_info <- function(...) {
  kv <- c(info, list(...))
  writeLines(paste0(names(kv), "=", vapply(kv, function(v) gsub("[\r\n]+", " ", paste(v, collapse = ",")), "")),
             file.path(out_dir, "expression_level_info.txt"))
}
finish_skip <- function(msg) {
  cat(msg, "\n")
  write_info(status = "skipped", message = msg)
  quit(save = "no", status = 0)
}

tpm_file <- file.path(final_dir, "TPM_counts_genes.txt")
if (!file.exists(tpm_file)) finish_skip("TPM_counts_genes.txt was not found, so the genes could not be grouped by expression level.")
tpm <- as.data.frame(data.table::fread(tpm_file, header = TRUE, check.names = FALSE))
gene_ids <- as.character(tpm$Gene_ID)
expr <- as.matrix(tpm[, setdiff(colnames(tpm), "Gene_ID"), drop = FALSE])
samples <- colnames(expr)

si <- read.delim(samples_info, header = FALSE, colClasses = "character")
cond_col <- if (ncol(si) >= 3) 3 else 2
si_ids <- NULL
for (k in seq_len(min(2, ncol(si)))) {
  cand <- rgse_sample_id(si[[k]])
  if (all(samples %in% cand)) { si_ids <- cand; break }
}
if (is.null(si_ids)) finish_skip(paste0("The samples of the TPM table (", paste(samples, collapse = ", "), ") could not be matched to samples_info.txt."))
condition <- si[[cond_col]][match(samples, si_ids)]
conds <- intersect(unique(si[[cond_col]]), condition)
cat(paste0("Genes: ", length(gene_ids), "; conditions: ", paste(conds, collapse = ", "), "\n"))

levels5 <- c("Very_Low", "Low", "Medium", "High", "Very_High")
set_levels <- c("Very_High", "High", "Low", "Very_Low")
fifth <- function(x) pmin(5L, as.integer(floor(5 * (rank(x, ties.method = "min") - 1) / length(x))) + 1L)
log_expr <- log2(expr + 1)
mean_by <- vapply(conds, function(cn) rowMeans(log_expr[, condition == cn, drop = FALSE]), numeric(length(gene_ids)))
mean_by <- matrix(mean_by, ncol = length(conds), dimnames = list(gene_ids, conds))
bins <- matrix(vapply(seq_along(conds), function(j) fifth(mean_by[, j]), integer(length(gene_ids))), ncol = length(conds))
apart <- matrix(FALSE, nrow = length(gene_ids), ncol = length(conds))
if (length(conds) > 1) {
  for (j in seq_along(conds)) apart[, j] <- bins[, j] != 3L & apply(abs(bins[, -j, drop = FALSE] - bins[, j]) >= 2, 1, all)
}

units <- list()
for (j in seq_along(conds)) for (lv in set_levels) {
  in_set <- bins[, j] == match(lv, levels5)
  units[[length(units) + 1]] <- list(condition = conds[j], set = lv, genes = gene_ids[in_set])
  if (length(conds) > 1) units[[length(units) + 1]] <- list(condition = conds[j], set = paste0(lv, "_only"), genes = gene_ids[in_set & apart[, j]])
}
set_order <- unique(vapply(units, `[[`, "", "set"))

safe <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)
first_cols <- function(d) setNames(d[, 1:2], c("term", "gene"))
db_names <- character(0)
if (nzchar(go_file) || nzchar(kegg_file)) {
  mode <- "annotation"
  norm_key <- function(x) toupper(gsub(":.*", "", x))
  key <- norm_key(gene_ids)
  read_terms <- function(f) {
    d <- as.data.frame(data.table::fread(f, header = FALSE, fill = TRUE, select = 1:2, colClasses = "character"))
    d <- d[d[[1]] != "source_id", , drop = FALSE]
    s <- strsplit(d[[2]], "[;,|]")
    out <- data.frame(term = trimws(unlist(s)), gene = rep(norm_key(d[[1]]), lengths(s)), stringsAsFactors = FALSE)
    out <- out[nzchar(out$term) & out$term != "N/A" & nzchar(out$gene), , drop = FALSE]
    if (nrow(out) > 0 && !any(out$gene %in% key)) {
      u <- unique(out$gene)
      hit <- vapply(u, function(s) { h <- key[grep(s, key, fixed = TRUE)]; if (length(h) > 0) h[1] else s }, "")
      out$gene <- unname(hit[out$gene])
    }
    unique(out)
  }
  t2g <- list(); t2n <- list()
  if (nzchar(go_file) && file.exists(go_file)) {
    go <- read_terms(go_file)
    go <- go[grepl("^GO:[0-9]{7}$", go$term), , drop = FALSE]
    if (nrow(go) > 0) {
      full <- first_cols(clusterProfiler::buildGOmap(data.frame(GO = go$term, Gene = go$gene)))
      gt <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys = unique(full$term), columns = c("TERM", "ONTOLOGY"), keytype = "GOID"))
      gt <- gt[!duplicated(gt$GOID) & !is.na(gt$ONTOLOGY), ]
      for (o in c("BP", "MF", "CC")) {
        ids <- gt$GOID[gt$ONTOLOGY == o]
        if (length(ids) == 0) next
        t2g[[paste0("GO_", o)]] <- unique(full[full$term %in% ids, ])
        t2n[[paste0("GO_", o)]] <- gt[gt$ONTOLOGY == o, c("GOID", "TERM")]
      }
    }
  }
  if (nzchar(kegg_file) && file.exists(kegg_file)) {
    kg <- read_terms(kegg_file)
    if (nrow(kg) > 0) t2g$KEGG <- kg
  }
  db_names <- names(t2g)
  if (length(db_names) == 0) finish_skip("No GO or KEGG term could be read from the annotation, so there is nothing to test.")
  universe_keys <- if (uni == "all") NULL else unique(key)
  orig_of <- setNames(gene_ids[!duplicated(key)], key[!duplicated(key)])
  run_db <- function(dbname, set_genes) {
    g <- unique(key[match(set_genes, gene_ids)])
    a <- list(gene = g, TERM2GENE = t2g[[dbname]], pAdjustMethod = padj, pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = minGS, maxGSSize = maxGS)
    if (!is.null(t2n[[dbname]])) a$TERM2NAME <- t2n[[dbname]]
    if (!is.null(universe_keys)) a$universe <- universe_keys
    res <- suppressMessages(do.call(clusterProfiler::enricher, a))
    list(res = res, ids = orig_of)
  }
  annotated_n <- length(unique(unlist(lapply(t2g, function(d) intersect(d$gene, key)))))
} else {
  mode <- "orgdb"
  org_info <- rgse_organism_info(organism)
  st <- rgse_orgdb_check(org_info)
  if (st != "ok") finish_skip(paste(rgse_organism_note(organism, org_info, st),
                                    "Without an annotation package, provide GO terms with -non_reference_funct_enrichm (a GAF, GMT or GO-annotated GFF/GTF)."))
  orgDB <- rgse_orgdb_attach(org_info)
  sym_kt <- rgse_symbol_keytype(org_info)
  db <- get(orgDB)
  key <- gene_ids
  if (is_ensembl_id(gene_ids)) {
    gtf <- Sys.getenv("ANNOTATION_FILE", unset = "")
    gmap <- if (nzchar(gtf) && file.exists(gtf)) build_gtf_ensembl_map(gtf) else NULL
    if (!is.null(gmap)) {
      m <- gmap[toupper(strip_ensembl_version(gene_ids))]
      key[!is.na(m)] <- unname(m[!is.na(m)])
    }
    left <- key == gene_ids
    if (any(left)) key[left] <- ensembl_to_symbol(gene_ids[left], orgdb_name = orgDB, symbol_keytype = sym_kt)
  }
  key <- canonicalise_gene_ids(key)
  annotated <- key %in% AnnotationDbi::keys(db, keytype = sym_kt)
  annotated_n <- length(unique(key[annotated]))
  eg <- tryCatch(suppressMessages(AnnotationDbi::select(db, keys = unique(key[annotated]), keytype = sym_kt, columns = "ENTREZID")), error = function(e) NULL)
  eg_of <- character(0)
  if (!is.null(eg)) {
    eg <- eg[!is.na(eg$ENTREZID) & !duplicated(eg[[sym_kt]]), ]
    eg_of <- setNames(as.character(eg$ENTREZID), eg[[sym_kt]])
  }
  sym_of_eg <- setNames(names(eg_of), eg_of)
  universe_keys <- if (uni == "all") NULL else unique(key[annotated])
  universe_eg <- if (uni == "all") NULL else unique(unname(eg_of[universe_keys][!is.na(eg_of[universe_keys])]))
  db_names <- c("GO_BP", "GO_MF", "GO_CC")
  kegg <- NULL
  if (!is.na(org_info$kegg) && length(eg_of) > 0) {
    kegg <- tryCatch(clusterProfiler::download_KEGG(org_info$kegg), error = function(e) { cat(paste0("KEGG pathways not available: ", conditionMessage(e), "\n")); NULL })
    if (!is.null(kegg)) {
      kegg$KEGGPATHID2NAME[[2]] <- sub(" - [^-]+ \\([^()]+\\)$", "", kegg$KEGGPATHID2NAME[[2]])
      db_names <- c(db_names, "KEGG")
    }
  }
  if (!is.na(org_info$reactome) && length(eg_of) > 0 && requireNamespace("ReactomePA", quietly = TRUE)) db_names <- c(db_names, "Reactome")
  run_db <- function(dbname, set_genes) {
    g <- unique(key[match(set_genes, gene_ids)])
    common <- list(pAdjustMethod = padj, pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = minGS, maxGSSize = maxGS)
    if (startsWith(dbname, "GO_")) {
      a <- c(list(gene = g, OrgDb = orgDB, keyType = sym_kt, ont = sub("GO_", "", dbname)), common)
      if (!is.null(universe_keys)) a$universe <- universe_keys
      return(list(res = suppressMessages(do.call(clusterProfiler::enrichGO, a)), ids = NULL))
    }
    ge <- unique(unname(eg_of[g][!is.na(eg_of[g])]))
    if (dbname == "KEGG") {
      a <- c(list(gene = ge, TERM2GENE = kegg$KEGGPATHID2EXTID, TERM2NAME = kegg$KEGGPATHID2NAME), common)
      if (!is.null(universe_eg)) a$universe <- universe_eg
      return(list(res = suppressMessages(do.call(clusterProfiler::enricher, a)), ids = sym_of_eg))
    }
    a <- c(list(gene = ge, organism = org_info$reactome), common)
    if (!is.null(universe_eg)) a$universe <- universe_eg
    list(res = suppressMessages(do.call(ReactomePA::enrichPathway, a)), ids = sym_of_eg)
  }
  for (o in c("BP", "MF", "CC")) try(run_db(paste0("GO_", o), head(gene_ids[annotated], 50)), silent = TRUE)
  if ("Reactome" %in% db_names) invisible(try(run_db("Reactome", head(gene_ids[annotated], 50)), silent = TRUE))
}
cat(paste0("Annotation: ", mode, "; databases: ", paste(db_names, collapse = ", "), "; genes in the annotation: ", annotated_n, "\n"))

min_set <- 10L
is_sig <- function(tab) tab$p.adjust < 0.05 & tab$Count >= 3
top_terms <- function(tab) {
  s <- tab[is_sig(tab), , drop = FALSE]
  if (nrow(s) == 0) return("")
  s <- head(s[order(s$p.adjust), ], 3)
  paste0(s$Description, " (", formatC(s$p.adjust, format = "e", digits = 1), ")", collapse = "; ")
}
run_unit <- function(u) {
  rows <- list(); sig <- list()
  for (d in db_names) {
    status <- "ok"; tab <- NULL
    out <- if (length(u$genes) < min_set) NULL else tryCatch(run_db(d, u$genes), error = function(e) e)
    if (length(u$genes) < min_set) {
      status <- if (length(u$genes) == 0) "empty set" else paste0("fewer than ", min_set, " genes, not tested")
    } else if (inherits(out, "error")) {
      status <- paste0("error: ", gsub("[\r\n\t]+", " ", conditionMessage(out)))
    } else if (is.null(out$res) || NROW(out$res@result) == 0) {
      status <- "no term of the database contains these genes"
    } else {
      tab <- out$res@result
      if (!is.null(out$ids)) tab$geneID <- vapply(strsplit(tab$geneID, "/", fixed = TRUE), function(x) {
        y <- unname(out$ids[x]); y[is.na(y)] <- x[is.na(y)]; paste(y, collapse = "/")
      }, "")
      tab$Description[is.na(tab$Description) | !nzchar(tab$Description)] <- tab$ID[is.na(tab$Description) | !nzchar(tab$Description)]
      tab <- tab[order(tab$p.adjust, tab$pvalue), , drop = FALSE]
      tab <- data.frame(Condition = u$condition, Set = u$set, Database = d, tab, check.names = FALSE, row.names = NULL)
      write.table(tab, file.path(out_dir, "tables", paste0(paste(safe(u$condition), u$set, d, sep = "__"), ".tsv")),
                  sep = "\t", quote = FALSE, row.names = FALSE)
      sig[[d]] <- tab[is_sig(tab), , drop = FALSE]
    }
    rows[[d]] <- data.frame(Condition = u$condition, Set = u$set, Genes = length(u$genes), Database = d,
                            Genes_in_annotation = if (is.null(tab)) 0L else as.integer(sub(".*/", "", tab$GeneRatio[1])),
                            Terms_tested = if (is.null(tab)) 0L else nrow(tab),
                            Terms_significant = if (is.null(tab)) 0L else sum(is_sig(tab)),
                            Top_terms = if (is.null(tab)) "" else top_terms(tab), Status = status, check.names = FALSE)
  }
  list(summary = do.call(rbind, rows), sig = do.call(rbind, sig))
}
cat(paste0("Running ", length(units), " gene sets x ", length(db_names), " databases on ", min(cores, length(units)), " core(s)...\n"))
results <- parallel::mclapply(units, function(u) tryCatch(run_unit(u), error = function(e) e), mc.cores = min(cores, length(units)), mc.preschedule = FALSE)
failed <- vapply(results, function(r) inherits(r, "error") || is.null(r$summary), logical(1))
if (any(failed)) cat(paste0("WARNING: ", sum(failed), " gene set(s) failed: ",
                            paste(vapply(units[failed], function(u) paste(u$condition, u$set), ""), collapse = ", "), "\n"))
summary_tab <- do.call(rbind, lapply(results[!failed], `[[`, "summary"))
if (is.null(summary_tab)) finish_skip("Every gene set failed, see expression_level_enrichment.log.")
sig_tab <- do.call(rbind, lapply(results[!failed], `[[`, "sig"))
keep_cols <- c("Condition", "Set", "Database", "ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "Count", "geneID")
if (is.null(sig_tab) || nrow(sig_tab) == 0) {
  sig_tab <- setNames(data.frame(matrix(ncol = length(keep_cols), nrow = 0)), keep_cols)
} else {
  sig_tab <- sig_tab[, intersect(keep_cols, colnames(sig_tab)), drop = FALSE]
}
write.table(summary_tab, file.path(out_dir, "expression_level_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sig_tab, file.path(out_dir, "expression_level_enrichment_significant.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

sets_tab <- data.frame(Gene_ID = gene_ids, check.names = FALSE)
if (mode == "orgdb" && any(key != gene_ids, na.rm = TRUE)) sets_tab[[sym_kt]] <- key
for (j in seq_along(conds)) {
  sets_tab[[paste0("mean_log2TPM_", conds[j])]] <- round(mean_by[, j], 3)
  sets_tab[[paste0("level_", conds[j])]] <- levels5[bins[, j]]
  if (length(conds) > 1) sets_tab[[paste0("only_", conds[j])]] <- ifelse(apart[, j], "yes", "")
}
write.table(sets_tab, file.path(out_dir, "expression_level_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

dot_plot <- function(d, title) {
  d$ratio <- vapply(strsplit(d$GeneRatio, "/", fixed = TRUE), function(x) as.numeric(x[1]) / as.numeric(x[2]), 0)
  top <- unique(unlist(lapply(split(d, d$Condition), function(x) head(x$Description[order(x$p.adjust)], 10))))
  best <- sort(tapply(d$p.adjust, d$Description, min)[top])
  terms <- head(names(best), 30)
  d <- d[d$Description %in% terms, , drop = FALSE]
  d$Description <- factor(d$Description, levels = rev(terms))
  d$Condition <- factor(d$Condition, levels = conds)
  p <- ggplot(d, aes(x = Condition, y = Description, size = ratio, colour = -log10(p.adjust))) +
    geom_point() +
    scale_colour_gradient(low = "#9ecae1", high = "#08306b") +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(labels = function(x) ifelse(nchar(x) > 70, paste0(substr(x, 1, 67), "..."), x)) +
    labs(title = title, x = NULL, y = NULL, size = "Gene ratio", colour = "-log10(adj. p)") +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  list(plot = p, n = length(terms))
}
for (s in set_order) {
  plots <- list()
  for (d in db_names) {
    sub <- sig_tab[sig_tab$Set == s & sig_tab$Database == d, , drop = FALSE]
    if (nrow(sub) == 0) next
    dp <- dot_plot(sub, paste0(s, ": ", sub("_", " ", d), " (adjusted p < 0.05, 3 or more genes; top 10 terms per condition)"))
    plots[[d]] <- dp$plot
    if (d == "GO_BP") ggsave(file.path(out_dir, paste0("dotplot_", s, "_GO_BP.png")), dp$plot, width = 10, height = min(14, 2 + 0.22 * dp$n), dpi = 100)
  }
  if (length(plots) == 0) next
  pdf(file.path(out_dir, paste0("dotplots_", s, ".pdf")), width = 10, height = 11)
  for (p in plots) print(p)
  dev.off()
}

writeLines(c(
  "Functional enrichment of the genes grouped by expression level (reanalyzerGSE)",
  "",
  "The genes that passed the expression filter are split into fifths by their mean log2(TPM + 1) over the samples of each condition:",
  "Very_Low (bottom fifth), Low, Medium (not tested), High and Very_High (top fifth). Genes tied at the same value share a fifth.",
  "A set ending in _only keeps the genes of that fifth that are at least two fifths away in every other condition",
  "(e.g. Very_High here and Medium or lower in all the others).",
  paste0("Background: ", if (uni == "all") "every gene in the annotation." else "the genes that passed the expression filter and are in the annotation."),
  "These sets come from no statistical test between conditions: the results describe each condition's transcriptional profile.",
  "Sets of fewer than 10 genes are not tested. A term is significant with an adjusted p-value below 0.05 and 3 or more genes of the set.",
  "",
  "expression_level_sets.tsv: mean log2(TPM + 1), level and _only flag of every gene in each condition.",
  "expression_level_summary.tsv: per condition, set and database, the genes in the set and in the annotation, the terms tested and significant, the top 3 terms.",
  "expression_level_enrichment_significant.tsv: every significant term.",
  "dotplots_<set>.pdf: the top terms of each condition, one page per database (only for sets with significant terms).",
  "tables/<condition>__<set>__<database>.tsv: every term tested."
), file.path(out_dir, "README_expression_level.txt"))

write_info(status = "done", mode = mode, conditions = conds, databases = db_names,
           universe_genes = if (uni == "all") "all" else length(universe_keys), annotated_genes = annotated_n,
           failed_sets = sum(failed))
cat("Done\n")
