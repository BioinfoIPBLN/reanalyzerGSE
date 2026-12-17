#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
table_enrich <- args[1]
table_dge <- args[2]
organism <- args[3]
rev_thres <- as.numeric(args[4])
cache_dir <- if (length(args) >= 5 && !is.na(args[5])) args[5] else ""
suppressMessages(library(data.table,quiet = T,warn.conflicts = F))

a <- data.table::fread(table_enrich)

### Add up and down:
if ("geneID" %in% colnames(a) && !("Gene_ID_up" %in% colnames(a)) && file.exists(table_dge)) {
  b <- data.table::fread(table_dge)
  fc_col <- grep("^logFC", colnames(b), value = TRUE)[1]
  if ("Gene_ID" %in% colnames(b) && !is.na(fc_col)) {
    ids <- toupper(as.character(b$Gene_ID))
    fc <- suppressWarnings(as.numeric(b[[fc_col]]))
    ids_unversioned <- sub("\\.[0-9]+$", "", ids)
    up <- unique(c(ids[which(fc > 0)], ids_unversioned[which(fc > 0)]))
    down <- unique(c(ids[which(fc < 0)], ids_unversioned[which(fc < 0)]))
    genes <- lapply(strsplit(gsub(";", "/", ifelse(is.na(a$geneID), "", as.character(a$geneID))), "/"), function(x) x[nzchar(x)])
    pick <- function(set) vapply(genes, function(x) { s <- paste(x[toupper(x) %in% set], collapse = "/"); if (nzchar(s)) s else "-" }, character(1))
    count <- function(v) vapply(strsplit(v, "/"), function(x) sum(nzchar(x) & x != "-"), integer(1))
    a$Gene_ID_num <- vapply(genes, length, integer(1))
    a$Gene_ID_up <- pick(up)
    a$Gene_ID_up_num <- count(a$Gene_ID_up)
    a$Gene_ID_down <- pick(down)
    a$Gene_ID_down_num <- count(a$Gene_ID_down)
    write.table(a, file = table_enrich, quote = F, row.names = F, col.names = T, sep = "\t")
  }
}

### Apply Revigo to the significant GO terms:
table_base <- basename(table_enrich)
revigo_pdf <- paste0(table_enrich, "_revigo.pdf")
ontology <- if (grepl("Cellular|_CC([_.]|$)", table_base, ignore.case = TRUE)) "CC" else
            if (grepl("Molecular|_MF([_.]|$)", table_base, ignore.case = TRUE)) "MF" else
            if (grepl("Biological|_BP([_.]|$)", table_base, ignore.case = TRUE)) "BP" else NA
a <- as.data.frame(a)
id_col <- intersect(c("ID", "Term"), colnames(a))[1]
pval_col <- grep("^pval|^p.val|^P.valu", colnames(a), value = TRUE)[1]
adj_col <- intersect(c("Adjusted.P.value", "p.adjust", "padj", "FDR"), colnames(a))[1]
max_terms <- 500
min_terms <- 3

if (grepl("^GO_", table_base, ignore.case = TRUE) && !is.na(ontology) && !is.na(id_col) && !is.na(pval_col) && !file.exists(revigo_pdf)) {
  sig_col <- if (!is.na(adj_col)) adj_col else pval_col
  ids <- sub(".*(GO:[0-9]{7}).*", "\\1", as.character(a[[id_col]]))
  p <- suppressWarnings(as.numeric(a[[pval_col]]))
  q <- suppressWarnings(as.numeric(a[[sig_col]]))
  keep <- grepl("^GO:[0-9]{7}$", ids) & !is.na(p) & !is.na(q) & q < 0.05
  sel <- data.frame(id = ids[keep], p = p[keep], stringsAsFactors = FALSE)
  sel <- sel[order(sel$p), , drop = FALSE]
  sel <- sel[!duplicated(sel$id), , drop = FALSE]
  n_sig <- nrow(sel)
  if (n_sig > max_terms) sel <- sel[seq_len(max_terms), , drop = FALSE]
  if (n_sig < min_terms) {
    print(paste0("REVIGO skipped for ", table_enrich, ": ", n_sig, " GO term(s) with ", sig_col, " < 0.05, at least ", min_terms, " needed"))
  } else {
    source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "R_gene_id_helpers.R"))
    .org_info <- rgse_organism_info(organism)
    orgDB <- if (identical(rgse_orgdb_check(.org_info, need = "GO"), "ok")) .org_info$orgdb else NULL
    if (is.null(orgDB)) {
      print(paste0("REVIGO skipped for ", table_enrich, ": no GO annotation package for ", organism))
    } else tryCatch({
      suppressMessages(library(rrvgo, quiet = T, warn.conflicts = F))
      db <- getExportedValue(orgDB, orgDB)
      print(paste0("Applying REVIGO with threshold ", rev_thres, " for ", organism, " to ", nrow(sel), " of ", n_sig, " GO terms with ", sig_col, " < 0.05 in table ", table_enrich, " ..."))
      cache_file <- if (nzchar(cache_dir)) file.path(cache_dir, paste0("godata_", orgDB, "_", ontology, ".rds")) else ""
      semdata <- if (nzchar(cache_file) && file.exists(cache_file)) tryCatch(readRDS(cache_file), error = function(e) NULL) else NULL
      if (is.null(semdata)) {
        semdata <- suppressMessages(GOSemSim::godata(annoDb = db, ont = ontology, keytype = "ENTREZID"))
        if (nzchar(cache_file)) {
          dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
          tmp_file <- paste0(cache_file, ".", Sys.getpid())
          saveRDS(semdata, tmp_file)
          file.rename(tmp_file, cache_file)
        }
      }
      anc <- GOSemSim:::getAncestors(ontology)
      x <- sel$id[sel$id %in% names(semdata@IC) & sel$id %in% names(anc)]
      if (length(x) < length(sel$id)) print(paste0("Removed ", length(sel$id) - length(x), " terms without IC or ancestor information for ", ontology))
      if (length(x) < min_terms) stop(length(x), " GO term(s) left with IC information")
      m <- GOSemSim::termSim(x, x, semData = semdata, method = "Rel")
      m <- matrix(round(as.numeric(m), 3), ncol = length(x), dimnames = list(x, x))
      ok <- !apply(m, 2, function(v) all(is.na(v)))
      simMatrix <- m[ok, ok, drop = FALSE]
      if (nrow(simMatrix) < min_terms) stop(nrow(simMatrix), " GO term(s) left after the similarity calculation")
      scores <- setNames(-log10(pmax(sel$p, 1e-300)), sel$id)
      reducedTerms <- reduceSimMatrix(simMatrix,
                                      scores,
                                      threshold=rev_thres,
                                      orgdb=db)
      n <- nrow(simMatrix)
      pdf(revigo_pdf, paper="a4")
      treemapPlot(reducedTerms)
      print(scatterPlot(simMatrix, reducedTerms))
      heatmapPlot(simMatrix,
            reducedTerms,
            annotateParent=TRUE,
            annotationLabel="parentTerm",
            fontsize=6,
            show_rownames=n <= 80,
            show_colnames=n <= 80)
      wordcloudPlot(reducedTerms, min.freq=1, colors="black")
      dev.off()
      print(paste0("REVIGO done for ", table_enrich, ": ", n, " terms in ", length(unique(reducedTerms$parent)), " groups"))
    }, error = function(e) {
      while (dev.cur() > 1) dev.off()
      unlink(revigo_pdf)
      print(paste0("REVIGO failed for ", table_enrich, ": ", conditionMessage(e)))
    })
  }
}
