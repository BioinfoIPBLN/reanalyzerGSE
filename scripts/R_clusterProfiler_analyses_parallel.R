#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
path <- args[1]
organism <- args[2]
cores <- as.numeric(args[3])
padjustmethod <- args[4]
all_analyses <- args[5] # if not provided, "no"
cluster_enrich <- args[6] # if not provided, "no"
pattern_search <- args[7]
uni <- args[8] # if not provided, "detected"
minGS <- as.numeric(args[9]) # if not provided, 10
maxGS <- as.numeric(args[10]) # if not provided, 500
gsea_default <- if (length(args) >= 11 && !is.na(args[11]) && nzchar(args[11])) args[11] else "yes" # clusterProfiler_gsea: GSEA of GO, KEGG and Reactome in every run
pmc_plots <- if (length(args) >= 12 && !is.na(args[12]) && nzchar(args[12])) args[12] else "no"
go_description_tables <- if (length(args) >= 13 && !is.na(args[13]) && nzchar(args[13])) args[13] else "no"

### Preparing:
print(paste0("Current date: ",date()))
print("Performing clusterProfiler's functional enrichment analyses...")
print("The majority of statistical analyses are going to be tested, and the most common plots performed. Even so, please do comprehensively check the whole vignette/manual, as for example there are dozens of possible plots. Links include:")
print("https://yulab-smu.top/biomedical-knowledge-mining-book/index.html"); print("https://bioc.ism.ac.jp/packages/3.7/bioc/vignettes/enrichplot/inst/doc/enrichplot.html") 
suppressMessages(library(clusterProfiler,quiet = T,warn.conflicts = F))
suppressMessages(library(AnnotationDbi,quiet = T,warn.conflicts = F))
suppressMessages(library(ReactomePA,quiet = T,warn.conflicts = F))
suppressMessages(library(DOSE,quiet = T,warn.conflicts = F))
suppressMessages(library(pathview,quiet = T,warn.conflicts = F))
suppressMessages(library(enrichplot,quiet = T,warn.conflicts = F))
suppressMessages(library(parallel,quiet = T,warn.conflicts = F))
suppressMessages(library(ggplot2,quiet = T,warn.conflicts = F))
suppressMessages(library(aPEAR,quiet = T,warn.conflicts = F))

# Source shared ENSEMBL helper
script_dir <- dirname(sub("^--file=", "", commandArgs()[grep("--file=", commandArgs())]))
source(file.path(script_dir, "R_net_config.R"))
.rgse_net_configure()
Sys.setenv(BIOMART_CACHE = file.path(tempdir(), "biomart_cache"))
ensembl_helper <- file.path(script_dir, "R_ensembl_to_symbol.R")
if (file.exists(ensembl_helper)) source(ensembl_helper)
source(file.path(script_dir, "R_gene_id_helpers.R"))

print(paste0("Trying to use as many as ",cores," cores, but if many subsets of genes/comparisons, please expect a lenghty process of at least a few hours"))
.org_info <- rgse_organism_info(organism)
.org_status <- rgse_orgdb_check(.org_info)
if (.org_status != "ok") {
  print(rgse_organism_note(organism, .org_info, .org_status))
  print("Skipping the clusterProfiler analyses")
  quit(save = "no", status = 0)
}
organism_cp <- .org_info$name
organism_cp_react <- .org_info$reactome
orgDB <- rgse_orgdb_attach(.org_info)
org <- .org_info$kegg
.sym_kt <- rgse_symbol_keytype(.org_info)
.wp_org <- .org_info$wikipathways

.kegg_memo <- new.env(parent = emptyenv())
local({
  ns <- asNamespace("clusterProfiler")
  for (fn in c("download_KEGG", "kegg_release")) {
    if (!exists(fn, envir = ns, inherits = FALSE)) next
    orig <- get(fn, envir = ns)
    memoised <- local({
      f <- orig; nm <- fn
      function(...) {
        k <- paste(nm, paste(vapply(list(...), function(z) paste(as.character(z), collapse = ","), ""), collapse = "|"), sep = "|")
        if (!nzchar(k) || is.null(.kegg_memo[[k]])) assign(k, f(...), envir = .kegg_memo)
        .kegg_memo[[k]]
      }
    })
    try(utils::assignInNamespace(fn, memoised, ns = "clusterProfiler"), silent = TRUE)
  }
})
for (.kt in c("KEGG", "MKEGG")) try(suppressMessages(clusterProfiler:::prepare_KEGG(org, .kt, "kegg")), silent = TRUE)

.rgse_kegg_cache <- function() {
  d <- Sys.getenv("RGSE_KEGG_CACHE", unset = "")
  if (!nzchar(d)) d <- file.path(tempdir(), "rgse_kegg_cache")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

.rgse_kegg_stem <- function(pathway.id, species) paste0(species, sub(paste0("^", species), "", pathway.id))

.rgse_kegg_fetch <- function(pathway.id, species, cache, timeout = 300) {
  stem <- .rgse_kegg_stem(pathway.id, species)
  want <- file.path(cache, paste0(stem, c(".xml", ".png")))
  ready <- function() all(file.exists(want)) && all(file.info(want)$size > 0, na.rm = TRUE)
  if (ready()) return(TRUE)
  lockdir <- file.path(cache, paste0(".lock_", stem))
  if (!suppressWarnings(dir.create(lockdir, showWarnings = FALSE))) {
    waited <- 0
    while (!ready() && waited < timeout && dir.exists(lockdir)) { Sys.sleep(1); waited <- waited + 1 }
    if (ready()) return(TRUE)
  } else {
    on.exit(unlink(lockdir, recursive = TRUE), add = TRUE)
  }
  staging <- file.path(cache, paste0(".stage_", stem, "_", Sys.getpid()))
  dir.create(staging, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  st <- try(suppressMessages(pathview::download.kegg(
    pathway.id = sub(paste0("^", species), "", pathway.id), species = species, kegg.dir = staging)), silent = TRUE)
  if (inherits(st, "try-error")) return(FALSE)
  for (nm in paste0(stem, c(".xml", ".png"))) {
    src <- file.path(staging, nm)
    if (file.exists(src) && isTRUE(file.info(src)$size > 0)) file.rename(src, file.path(cache, nm))
  }
  ready()
}

.rgse_go_cache_dir <- local({
  d <- NULL
  function() {
    if (!is.null(d)) return(d)
    base <- Sys.getenv("RGSE_GOXPLORE_CACHE", unset = "")
    if (!nzchar(base)) {
      k <- Sys.getenv("RGSE_KEGG_CACHE", unset = "")
      base <- if (nzchar(k)) file.path(dirname(k), ".goxplore_cache") else file.path(tempdir(), "rgse_goxplore_cache")
    }
    dir.create(base, recursive = TRUE, showWarnings = FALSE)
    d <<- base
    d
  }
})

.rgse_gene2go <- function(genes, organism, domain) {
  genes <- sort(unique(as.character(genes[!is.na(genes)])))
  if (length(genes) == 0) stop("no genes supplied for GO level mapping")
  f <- file.path(.rgse_go_cache_dir(),
                 paste0("gene2go_", gsub("[^A-Za-z0-9]+", "_", organism), "_", domain, "_",
                        digest::digest(genes, algo = "md5"), ".rds"))
  if (file.exists(f)) {
    v <- tryCatch(readRDS(f), error = function(e) NULL)
    if (!is.null(v) && NROW(v) > 0) return(v)
  }
  v <- tryCatch(GOxploreR::Gene2GOTermAndLevel(genes = genes, organism = organism, domain = domain),
                error = function(e) NULL)
  if (is.null(v) || NROW(v) == 0) {
    for (attempt in 1:3) {
      v <- tryCatch(GOxploreR::Gene2GOTermAndLevel_ON(genes = genes, organism = organism, domain = domain),
                    error = function(e) NULL)
      if (!is.null(v) && NROW(v) > 0) break
      Sys.sleep(10 * attempt)
    }
  }
  if (is.null(v) || NROW(v) == 0) stop("Gene2GOTermAndLevel failed offline and online for domain ", domain)
  tmp <- paste0(f, ".tmp", Sys.getpid())
  tryCatch({ saveRDS(v, tmp); file.rename(tmp, f) }, error = function(e) unlink(tmp))
  v
}

rgse_skip <- function(reason) stop(structure(class = c("rgse_skip", "error", "condition"), list(message = reason, call = NULL)))

.rgse_skip_patterns <- c("applied to an object of class \"NULL\"", "No gene can be mapped", "no genes supplied", "None of the keys entered are valid keys",
                         "'height' must be a vector", "Viewport has zero dimension", "elements of 'k' must be between", "No gene sets have size",
                         "no term enriched", "convertIdentifiers")

.rgse_write_fail <- function(e, prefix) {
  msg <- conditionMessage(e)
  skipped <- inherits(e, "rgse_skip") || any(vapply(.rgse_skip_patterns, function(p) grepl(p, msg, fixed = TRUE), logical(1)))
  if (skipped) {
    writeLines(if (inherits(e, "rgse_skip")) paste0("Skipped: ", msg) else paste0("Skipped: no usable result for this gene set (", trimws(gsub("[\r\n]+", " ", msg)), ")"), paste0(prefix, "_skipped.txt"))
  } else {
    writeLines(as.character(e), paste0(prefix, "_err.txt"))
  }
  invisible(skipped)
}

.rgse_safe_plot <- function(plot, filename, ...) {
  tryCatch(suppressMessages(ggplot2::ggsave(filename = filename, plot = plot, ...)), error = function(e) {
    cat(paste0(basename(filename), "\t", gsub("[\r\n]+", " ", conditionMessage(e)), "\n"), file = file.path(dirname(filename), "plots_not_drawn.txt"), append = TRUE)
    invisible(NULL)
  })
}

.rgse_mclapply_timeout <- function(X, mc.cores, timeout_s, FUN) {
  X <- as.list(X)
  if (length(X) == 0) return(invisible(NULL))
  n <- max(1L, as.integer(mc.cores))
  i <- 1L
  while (i <= length(X)) {
    idx  <- i:min(i + n - 1L, length(X))
    jobs <- lapply(X[idx], function(x) parallel::mcparallel(FUN(x)))
    names(jobs) <- vapply(jobs, function(j) as.character(j$pid), character(1))
    pending  <- names(jobs)
    deadline <- Sys.time() + timeout_s
    while (length(pending) > 0 && Sys.time() < deadline) {
      got <- names(parallel::mccollect(jobs[pending], wait = FALSE, timeout = 5))
      if (length(got) > 0) pending <- setdiff(pending, got)
    }
    for (p in pending) {
      print(paste0("Timed out after ", timeout_s, "s; abandoning one pathway rendering (pid ", p, ")"))
      tryCatch(tools::pskill(as.integer(p), if (identical(Sys.getenv("RGSE_NFS_LOCK_WORKAROUND"), "yes")) tools::SIGKILL else tools::SIGTERM), error = function(e) NULL)
    }
    tryCatch(parallel::mccollect(jobs, wait = FALSE), error = function(e) NULL)
    i <- max(idx) + 1L
  }
  invisible(NULL)
}

safe_pathview <- function(gene.data, pathway.id, species, out_file = NULL, keep_kegg_copy = NULL, ...) {
  cache <- .rgse_kegg_cache()
  if (!isTRUE(.rgse_kegg_fetch(pathway.id, species, cache))) return(FALSE)
  stem <- .rgse_kegg_stem(pathway.id, species)
  if (!is.null(keep_kegg_copy)) {
    dir.create(keep_kegg_copy, recursive = TRUE, showWarnings = FALSE)
    for (nm in paste0(stem, c(".xml", ".png"))) {
      src <- file.path(cache, nm)
      if (file.exists(src)) file.copy(src, file.path(keep_kegg_copy, nm), overwrite = TRUE)
    }
  }
  render <- file.path(tempdir(), paste0("rgse_pv_", stem, "_", Sys.getpid(), "_", as.integer(stats::runif(1, 0, 1e9))))
  dir.create(render, recursive = TRUE, showWarnings = FALSE)
  old <- getwd()
  on.exit({ setwd(old); unlink(render, recursive = TRUE) }, add = TRUE)
  setwd(render)
  res <- try(suppressMessages(pathview::pathview(
    gene.data = gene.data, pathway.id = pathway.id, species = species, kegg.dir = cache, ...)), silent = TRUE)
  if (!is.null(out_file)) {
    produced <- list.files(render, pattern = "pathview[.](png|pdf)$", full.names = TRUE)
    if (length(produced) > 0) {
      dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
      file.copy(produced[1], out_file, overwrite = TRUE)
    }
  }
  !inherits(res, "try-error")
}
entrez_ids_keys <- select(eval(parse(text=orgDB)), keys=keys(eval(parse(text=orgDB)),keytype="ENTREZID"), columns=c(.sym_kt), keytype="ENTREZID"); colnames(entrez_ids_keys)[colnames(entrez_ids_keys) == .sym_kt] <- "SYMBOL"
entrez_ids_keys$Custom_ID <- paste(entrez_ids_keys$SYMBOL,entrez_ids_keys$ENTREZID,sep="_")

### Create objects of interest to iterate later:
print(paste0("Creating subsets of genes of interest..."))
files <- list.files(path=path,pattern=pattern_search) # If you are at any time using this script outside the main pipeline be aware of these input files... there may be confounding...
# Detect if gene IDs are ENSEMBL and build mapping if so
.ensembl_detected <- FALSE
.ensembl_map <- NULL
if (exists("is_ensembl_id") && length(files) > 0) {
  .test_ids <- read.table(paste0(path,"/",files[1]),head=T,sep="\t",quote="",comment.char="")$Gene_ID
  if (is_ensembl_id(.test_ids)) {
    .ensembl_detected <- TRUE
    print("Detected ENSEMBL gene IDs — converting to symbols for enrichment analyses...")
    # Try GTF from environment variable, then fall back to org.db
    .gtf_file <- Sys.getenv("ANNOTATION_FILE", unset = "")
    .ensembl_map <- if (nchar(.gtf_file) > 0 && file.exists(.gtf_file)) {
      build_gtf_ensembl_map(.gtf_file)
    } else NULL
  }
}

for (f in files){
  a <- read.table(paste0(path,"/",f),head=T,sep="\t",quote="",comment.char="")
  # Convert ENSEMBL IDs to symbols if detected
  if (.ensembl_detected && exists("ensembl_to_symbol")) {
    a$Gene_ID_original <- a$Gene_ID
    if (!is.null(.ensembl_map)) {
      stripped <- toupper(strip_ensembl_version(a$Gene_ID))
      mapped <- .ensembl_map[stripped]
      found <- !is.na(mapped)
      a$Gene_ID[found] <- unname(mapped[found])
    } else {
      a$Gene_ID <- ensembl_to_symbol(a$Gene_ID, orgdb_name = orgDB, symbol_keytype = .sym_kt)
    }
  }
  #readlist_cpm_fdr_05 <- a$logCP[a$FDR<0.05]
  #names(readlist_cpm_fdr_05) <- a$Gene_ID[a$FDR<0.05]
  #assign(paste0(f,"_","readlist_cpm_fdr_05"), readlist_cpm_fdr_05,envir = .GlobalEnv)
  #readlist_cpm_fdr_01 <- a$logCP[a$FDR<0.01]
  #names(readlist_cpm_fdr_01) <- a$Gene_ID[a$FDR<0.01]
  #assign(paste0(f,"_","readlist_cpm_fdr_01"), readlist_cpm_fdr_01,envir = .GlobalEnv)
  #readlist_cpm_pval_05 <- a$logCP[a$PValue<0.05]
  #names(readlist_cpm_pval_05) <- a$Gene_ID[a$PValue<0.05]
  #assign(paste0(f,"_","readlist_cpm_pval_05"), readlist_cpm_pval_05,envir = .GlobalEnv)
  #readlist_cpm_pval_01 <- a$logCP[a$PValue<0.01]
  #names(readlist_cpm_pval_01) <- a$Gene_ID[a$PValue<0.01]
  #assign(paste0(f,"_","readlist_cpm_pval_01"), readlist_cpm_pval_01,envir = .GlobalEnv)
  readlist_fc_fdr_05 <- a$logFC[a$FDR<0.05]
  names(readlist_fc_fdr_05) <- a$Gene_ID[a$FDR<0.05]
  readlist_fc_fdr_01 <- a$logFC[a$FDR<0.01]
  names(readlist_fc_fdr_01) <- a$Gene_ID[a$FDR<0.01]
  #readlist_fc_pval_05 <- a$logFC[a$PValue<0.05]
  #names(readlist_fc_pval_05) <- a$Gene_ID[a$PValue<0.05]
  #readlist_fc_pval_01 <- a$logFC[a$PValue<0.01]
  #names(readlist_fc_pval_01) <- a$Gene_ID[a$PValue<0.01]
  readlist_fc_backg <- a$logFC
  names(readlist_fc_backg) <- a$Gene_ID

  genes_of_interest <- list(fdr_05=a$Gene_ID[a$FDR<0.05],
                            fdr_01=a$Gene_ID[a$FDR<0.01],
                            #pval_05=a$Gene_ID[a$PValue<0.05],
                            #pval_01=a$Gene_ID[a$PValue<0.01],
                            fdr_05_logpos=a$Gene_ID[a$FDR<0.05 & a$logFC>0],
                            fdr_05_logneg=a$Gene_ID[a$FDR<0.05 & a$logFC<0],
                            fdr_01_logpos=a$Gene_ID[a$FDR<0.01 & a$logFC>0],
                            fdr_01_logneg=a$Gene_ID[a$FDR<0.01 & a$logFC<0],
                            #pval_05_fc_pos=a$Gene_ID[a$PValue<0.05 & a$logFC>0],
                            #pval_01_fc_pos=a$Gene_ID[a$PValue<0.01 & a$logFC>0],
                            #fdr_01_fc_neg=a$Gene_ID[a$FDR<0.01 & a$logFC<0],
                            #pval_05_fc_neg=a$Gene_ID[a$PValue<0.05 & a$logFC<0],
                            #pval_01_fc_neg=a$Gene_ID[a$PValue<0.01 & a$logFC<0],
                            readlist_fc_fdr_05=readlist_fc_fdr_05,
                            readlist_fc_fdr_01=readlist_fc_fdr_01,
                            #readlist_fc_pval_05=readlist_fc_pval_05,
                            #readlist_fc_pval_01=readlist_fc_pval_01,
                            readlist_fc_backg=readlist_fc_backg,
                            genes_backg=a$Gene_ID
                            )
  genes_of_interest <- genes_of_interest[unname(unlist(lapply(genes_of_interest,length)))!=0]
  assign(paste0(f,"_","genes_of_interest"), genes_of_interest,envir = .GlobalEnv) 
}
print(paste0("Done!"))
# grep("^readlist_|^entrez|^genes_of",ls(),val=T)
rm(genes_of_interest);rm(readlist_fc_fdr_01);rm(readlist_fc_fdr_05)

# Deduce the naming convention in the orgDB package:
check_naming <- function(names) {
  names <- grep("[[:punct:]]|orf|p43|p45",names,val=T,invert=T)  
  print(paste0("Looking at the annotation of ",length(names)," genes..."))
  all_upper <- grepl("^[A-Z0-9]+$", names)
  all_lower <- grepl("^[a-z0-9]+$", names)
  
  # Checks if the first letter is uppercase followed by lowercase letters or numbers, for names with at least one letter
  first_upper_rest_lower <- sapply(names, function(name) {
    if (grepl("[A-Za-z]", name)) { # Check if the name contains at least one letter
      # Extract the first letter and the rest of the string separately
      first_letter <- substr(name, regexpr("[A-Za-z]", name), regexpr("[A-Za-z]", name))
      rest <- substr(name, regexpr("[A-Za-z]", name) + 1, nchar(name))
      # Check if the first letter is uppercase and the rest of the string is lowercase or numeric (ignoring leading numbers)
      return(grepl("^[A-Z]$", first_letter) && grepl("^[a-z0-9]*$", rest))
    } else {
      return(TRUE) # If the name doesn't contain letters, it trivially satisfies the condition
    }
  })

  if(!all(all_upper) && !all(all_lower) && !all(first_upper_rest_lower)){
    pattern_results <- which.max(c(sum(all_upper),sum(all_lower),sum(first_upper_rest_lower)))
    num_genes <- c(sum(all_upper),sum(all_lower),sum(first_upper_rest_lower))[pattern_results]
    pattern_result_final <- c("all_upper","all_lower","first_upper_rest_lower")[pattern_results]
    print(paste0("Identified pattern for gene naming is ",pattern_result_final, ", accounting for ",num_genes," genes"))
  } else {
    pattern_result_final <- c("all_upper","all_lower","first_upper_rest_lower")[c(all(all_upper),all(all_lower),all(first_upper_rest_lower))]
    print(paste0("Identified pattern for gene naming is ",pattern_result_final, ", accounting for all annotated genes"))
  }
  
  return(pattern_result_final)

  
}
convert_ids <- function(ids,mode) {
  if(mode=="all_upper"){
    ids2 <- toupper(ids)
  } else if (mode=="all_lower") {
    ids2 <- tolower(ids)
  } else if (mode=="first_upper_rest_lower") {
    ids2 <- stringr::str_to_title(ids)
  } else {
    ids2 <- ids
  }
  if (exists("canonicalise_gene_ids")) return(canonicalise_gene_ids(ids))
  return(ids2)
}
mode <- check_naming(keys(eval(parse(text=orgDB)), keytype = .sym_kt))

### clusterProfiler objects kept for exploreDE (DGE/clusterProfiler_objects/<comparison>.qs2):
cp_objects_dir <- file.path(path, "clusterProfiler_objects")
cp_slots <- c(fdr_05 = "bothGenes", fdr_05_logpos = "upGenes", fdr_05_logneg = "downGenes", ranked = "ranked")
keep_cp_object <- function(obj, kind, ont, geneset, comp) {
  slot <- unname(cp_slots[geneset])
  if (is.na(slot) || !inherits(obj, c("enrichResult", "gseaResult"))) return(invisible(NULL))
  d <- file.path(cp_objects_dir, comp)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  qs2::qs_save(obj, file.path(d, paste(kind, ont, slot, "qs2", sep = ".")))
}
bundle_cp_objects <- function(comp) {
  d <- file.path(cp_objects_dir, comp)
  fs <- list.files(d, pattern = "\\.qs2$")
  if (length(fs) == 0) return(invisible(NULL))
  out <- list(ora = list(), gsea = list())
  for (f in fs) {
    k <- strsplit(f, ".", fixed = TRUE)[[1]]
    obj <- qs2::qs_read(file.path(d, f))
    if (k[1] == "ora") {
      if (is.null(out$ora[[k[2]]])) out$ora[[k[2]]] <- list()
      out$ora[[k[2]]][[k[3]]] <- obj
    } else {
      out$gsea[[k[2]]] <- obj
    }
  }
  qs2::qs_save(Filter(length, out), file.path(cp_objects_dir, paste0(comp, ".qs2")))
  unlink(d, recursive = TRUE)
}

#save.image(file.path(path,"funct_enrich_clusterProfiler_globalenvir1.RData"))
process_file <- function(file){
  tryCatch(invisible(biomaRt::biomartCacheClear()), error = function(e) NULL)
  # file="DGE_analysis_comp1.txt"
  print(paste0("Processing ",file, "_Current date: ",date()))

  basename <- gsub(".txt","",file)
  name <- paste0(file,"_genes_of_interest")
  unlink(file.path(cp_objects_dir, c(basename, paste0(basename, ".qs2"))), recursive = TRUE)

  a <- read.table(paste0(path,"/",file),head=T,sep="\t",quote="",comment.char="")
  # Convert ENSEMBL IDs to symbols if detected at startup
  if (.ensembl_detected && !is.null(.ensembl_map)) {
    stripped <- toupper(strip_ensembl_version(a$Gene_ID))
    mapped <- .ensembl_map[stripped]
    found <- !is.na(mapped)
    a$Gene_ID[found] <- unname(mapped[found])
  } else if (.ensembl_detected && exists("ensembl_to_symbol")) {
    a$Gene_ID <- ensembl_to_symbol(a$Gene_ID, orgdb_name = orgDB, symbol_keytype = .sym_kt)
  }
  a$Gene_ID <- convert_ids(a$Gene_ID,mode)
  a <- a[order(a$Gene_ID),] # Crucial to avoid issues later with genes with numbers or special characters/symbols
  a$logFC_sense <- a$logFC>0
  a$logFC_sense[a$logFC_sense] <- "POS"; a$logFC_sense[a$logFC_sense=="FALSE"] <- "NEG"
  path2 <- paste0(path,"/",basename,"_funct_enrich_clusterProfiler")
  genes_of_interest <- eval(parse(text=name))
  
  # FUNCTION INTERNAL:
  process_file_within <- function(name_internal){
    tryCatch(invisible(biomaRt::biomartCacheClear()), error = function(e) NULL)
    print(paste0("Processing ",file,"_",name_internal))
    geneset <- name_internal
    ora_unit <- !identical(geneset, "ranked")
    i <- padjustmethod
    entrez_ids <- entrez_ids_keys$ENTREZID[entrez_ids_keys$SYMBOL %in% convert_ids(genes_of_interest[[geneset]],mode)]
    entrez_ids_backg <- entrez_ids_keys$ENTREZID[entrez_ids_keys$SYMBOL %in% convert_ids(genes_of_interest[["genes_backg"]],mode)]
    .n_valid_genes <- sum(convert_ids(genes_of_interest[[geneset]],mode) %in% entrez_ids_keys$SYMBOL)
    dir.create(paste0(path2,"/kegg_paths_snapshots"),recursive=T,showWarnings=F); dir.create(paste0(path2,"/reactome_paths_snapshots"),recursive=T,showWarnings=F);dir.create(paste0(path2,"/go_figs/"),recursive=T,showWarnings=F)
    setwd(path2)
    suppressMessages(library(orgDB, character.only = TRUE,quiet = T,warn.conflicts = F)) # Crucial apparently, so the functions using the orgDB object can be done in parallel

    if(uni=="detected"){
      universe <- convert_ids(genes_of_interest[["genes_backg"]],mode)
      universe_2 <- entrez_ids_backg      
    } else if (uni=="all"){
      universe <- unname(as.character(eval(parse(text=paste0(gsub(".db","",orgDB), .sym_kt)))))
      universe_2 <- entrez_ids_keys$ENTREZID
    }
    writeLines(c(paste0("mode=", uni), paste0("genes=", length(unique(universe))), paste0("entrez=", length(unique(universe_2)))),
               file.path(path2, "universe.txt"))

    if(go_description_tables == "yes" && ora_unit) {
      print(paste0("Processing ",file,"_",name_internal,"... Gene classification based on GO distribution at a specific level (2-6)"))
      ###### 1. Gene classification based on GO distribution at a specific level:
        while(dev.cur() > 1) dev.off()
        for (levelgo in 2:6){
          # print(paste0("groupGO_level_",levelgo))
          tryCatch({
            ggo <- c()
            ggo <- groupGO(gene     = convert_ids(genes_of_interest[[geneset]],mode),
                           OrgDb    = orgDB,
                           keyType  = .sym_kt,
                           ont      = "BP",
                           level    = levelgo,
                           readable = TRUE)
            # ggo@result
            # ggo@result$Count
            write.table(ggo@result,file=paste0("GO_description_level_",levelgo,"_",geneset,"_groupGO_BP.txt"),col.names = T,row.names = F,quote = F,sep="\t")
          }, error = function(e) {
            .rgse_write_fail(e, paste0("GO_description_level_",levelgo,"_",geneset,"_groupGO_BP"))
          })
          tryCatch({
            ggo <- c()
            ggo <- groupGO(gene     = convert_ids(genes_of_interest[[geneset]],mode),
                           OrgDb    = orgDB,
                           keyType  = .sym_kt,
                           ont      = "MF",
                           level    = levelgo,
                           readable = TRUE)
            # ggo@result
            # ggo@result$Count
            write.table(ggo@result,file=paste0("GO_description_level_",levelgo,"_",geneset,"_groupGO_MF.txt"),col.names = T,row.names = F,quote = F,sep="\t")
          }, error = function(e) {
            .rgse_write_fail(e, paste0("GO_description_level_",levelgo,"_",geneset,"_groupGO_MF"))
          })
          tryCatch({
            ggo <- c()
            ggo <- groupGO(gene     = convert_ids(genes_of_interest[[geneset]],mode),
                         OrgDb    = orgDB,
                         keyType  = .sym_kt,
                         ont      = "CC",
                         level    = levelgo,
                         readable = TRUE)
            # ggo@result
            # ggo@result$Count
            write.table(ggo@result,file=paste0("GO_description_level_",levelgo,"_",geneset,"_groupGO_CC.txt"),col.names = T,row.names = F,quote = F,sep="\t")
        }, error = function(e) {
            .rgse_write_fail(e, paste0("GO_description_level_",levelgo,"_",geneset,"_groupGO_CC"))
          })
        }
        tryCatch({
          b <- c()
          b <- .rgse_gene2go(genes = entrez_ids_keys$ENTREZID[entrez_ids_keys$SYMBOL %in% convert_ids(genes_of_interest[[geneset]],mode)], organism = organism_cp, domain = "BP")
          b$GO_Description <- Term(b$"GO ID"); b$Gene_ID <- sapply(b$"Entrezgene ID",function(x){paste(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x],collapse=",")})
          # Assuming your data is in a data frame named 'df'
          d <- do.call(rbind, lapply(split(b, b$"GO ID"), function(group) {data.frame(GO_ID = unique(group$"GO ID"),GO_Description = unique(group$GO_Description),
                                                                                      Level = mean(group$Level), Gene_ID = paste(group$Gene_ID, collapse = ","),ENTREZ_ID = paste(group$"Entrezgene ID", collapse = ","))}))
          write.table(d,file=paste0("GO_description_all_",geneset,"_BP.txt"),col.names = T,row.names = F,quote = F,sep="\t")
        }, error = function(e) {
            .rgse_write_fail(e, paste0("GO_description_all_",geneset,"_BP"))
        })
        tryCatch({
          b <- c()
          b <- .rgse_gene2go(genes = entrez_ids_keys$ENTREZID[entrez_ids_keys$SYMBOL %in% convert_ids(genes_of_interest[[geneset]],mode)], organism = organism_cp, domain = "MF")
          b$GO_Description <- Term(b$"GO ID"); b$Gene_ID <- sapply(b$"Entrezgene ID",function(x){paste(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x],collapse=",")})
          # Assuming your data is in a data frame named 'df'
          d <- do.call(rbind, lapply(split(b, b$"GO ID"), function(group) {data.frame(GO_ID = unique(group$"GO ID"),GO_Description = unique(group$GO_Description),
                                                                                      Level = mean(group$Level), Gene_ID = paste(group$Gene_ID, collapse = ","),ENTREZ_ID = paste(group$"Entrezgene ID", collapse = ","))}))
          write.table(d,file=paste0("GO_description_all_",geneset,"_MF.txt"),col.names = T,row.names = F,quote = F,sep="\t")
        }, error = function(e) {
            .rgse_write_fail(e, paste0("GO_description_all_",geneset,"_MF"))
        })
        tryCatch({
          b <- c()
          b <- .rgse_gene2go(genes = entrez_ids_keys$ENTREZID[entrez_ids_keys$SYMBOL %in% convert_ids(genes_of_interest[[geneset]],mode)], organism = organism_cp, domain = "CC")
          b$GO_Description <- Term(b$"GO ID"); b$Gene_ID <- sapply(b$"Entrezgene ID",function(x){paste(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x],collapse=",")})
          # Assuming your data is in a data frame named 'df'
          d <- do.call(rbind, lapply(split(b, b$"GO ID"), function(group) {data.frame(GO_ID = unique(group$"GO ID"),GO_Description = unique(group$GO_Description),
                                                                                      Level = mean(group$Level), Gene_ID = paste(group$Gene_ID, collapse = ","),ENTREZ_ID = paste(group$"Entrezgene ID", collapse = ","))}))
          write.table(d,file=paste0("GO_description_all_",geneset,"_CC.txt"),col.names = T,row.names = F,quote = F,sep="\t")
        }, error = function(e) {
            .rgse_write_fail(e, paste0("GO_description_all_",geneset,"_CC"))
        })
      
    }
    if (ora_unit) {
    ###### 2. GO over-representation analyses:
      while(dev.cur() > 1) dev.off()
      print(paste0("Processing ",file,"_",name_internal,"... GO over-representation analyses"))
      tryCatch({
                  ego <- c()
                  if (.n_valid_genes == 0) rgse_skip("none of the genes in this set is in the annotation"); ego <- enrichGO(gene          = convert_ids(genes_of_interest[[geneset]],mode),                                
                                universe = universe,
                                minGSSize = minGS,
                                maxGSSize = maxGS,
                                OrgDb         = orgDB,
                                keyType  = .sym_kt,
                                ont           = "ALL",
                                pAdjustMethod = i,
                                pvalueCutoff  = 1,
                                qvalueCutoff  = 1,
                                readable      = TRUE)
                  # head(ego)
                  ego_df <- rgse_sort_gene_cells(ego)
                  if (NROW(ego_df) == 0) rgse_skip("no GO term within the gene set size limits contains these genes")
                  ego_df$summary_LogFC <- unlist(lapply(lapply(ego_df$geneID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                  ego_df$summary_LogFC_2 <- unlist(lapply(strsplit(ego_df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                  ego_df$summary_LogFC <- unlist(lapply(strsplit(ego_df$geneID,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                  ego_df$summary_POS <- unlist(lapply(strsplit(ego_df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                  ego_df$summary_NEG <- unlist(lapply(strsplit(ego_df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                  write.table(ego_df,file=paste0("GO_overrepresentation_test_",i,"_",geneset,".txt"),col.names = T,row.names = F,quote = F,sep="\t")
                  if(cluster_enrich=="yes"){
                    clusters <- findPathClusters(ego@result)
                    p <- plotPathClusters(enrichment = ego@result, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                    ggsave(p, filename = paste0("GO_overrepresentation_test_",i,"_",geneset,"_aPEAR.pdf"),width=15, height=15)
                    suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_overrepresentation_test_",i,"_",geneset,"_aPEAR.html"),selfcontained = TRUE))
                    write.table(clusters$clusters,file=paste0("GO_overrepresentation_test_",i,"_",geneset,"_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    write.table(clusters$similarity,file=paste0("GO_overrepresentation_test_",i,"_",geneset,"_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                  }
      }, error = function(e) {
          .rgse_write_fail(e, paste0("GO_overrepresentation_test_",i,"_",geneset,""))
      })
      tryCatch({
                  ego <- c()
                  if (.n_valid_genes == 0) rgse_skip("none of the genes in this set is in the annotation"); ego <- enrichGO(gene          = convert_ids(genes_of_interest[[geneset]],mode),
                                universe = universe,
                                minGSSize = minGS,
                                maxGSSize = maxGS,
                                OrgDb         = orgDB,
                                keyType  = .sym_kt,
                                ont           = "BP",
                                pAdjustMethod = i,
                                pvalueCutoff  = 1,
                                qvalueCutoff  = 1,
                                readable      = TRUE)
                  ego_df <- rgse_sort_gene_cells(ego)
                  if (NROW(ego_df) == 0) rgse_skip("no GO term within the gene set size limits contains these genes")
                  ego_df$summary_LogFC <- unlist(lapply(lapply(ego_df$geneID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                  ego_df$summary_LogFC_2 <- unlist(lapply(strsplit(ego_df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                  ego_df$summary_LogFC <- unlist(lapply(strsplit(ego_df$geneID,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                  ego_df$summary_POS <- unlist(lapply(strsplit(ego_df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                  ego_df$summary_NEG <- unlist(lapply(strsplit(ego_df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                  write.table(ego_df,file=paste0("GO_overrepresentation_test_BP_",i,"_",geneset,".txt"),col.names = T,row.names = F,quote = F,sep="\t")
                  keep_cp_object(ego, "ora", "BP", geneset, basename)
                  .rgse_safe_plot(goplot(ego), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_BP_",i,"_",geneset,".pdf"),width=15, height=15)
                  .rgse_safe_plot(barplot(ego, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_BP_",i,"_",geneset,"_barplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(dotplot(ego, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_BP_",i,"_",geneset,"_dotplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(cnetplot(ego), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_BP_",i,"_",geneset,"_cnetplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(heatplot(ego, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_BP_",i,"_",geneset,"_heatplot.pdf"),width=15, height=15)
                  delayedAssign(".termsim", pairwise_termsim(ego))
                  .rgse_safe_plot(treeplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_BP_",i,"_",geneset,"_treeplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(emapplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_BP_",i,"_",geneset,"_emapplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(upsetplot(ego), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_BP_",i,"_",geneset,"_upsetplot.pdf"),width=15, height=15)
                  if (pmc_plots == "yes") .rgse_safe_plot(pmcplot(ego$Description[1:10], 2010:as.integer(format(Sys.Date(), "%Y"))), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_BP_",i,"_",geneset,"_pmcplot.pdf"),width=15, height=15)
                  if(cluster_enrich=="yes"){          
                    clusters <- findPathClusters(ego@result)
                    p <- plotPathClusters(enrichment = ego@result, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                    ggsave(p, filename = paste0("GO_overrepresentation_test_BP_",i,"_",geneset,"_aPEAR.pdf"),width=15, height=15)
                    suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_overrepresentation_test_BP_",i,"_",geneset,"_aPEAR.html"),selfcontained = TRUE))
                    write.table(clusters$clusters,file=paste0("GO_overrepresentation_test_BP_",i,"_",geneset,"_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    write.table(clusters$similarity,file=paste0("GO_overrepresentation_test_BP_",i,"_",geneset,"_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")                  
                  }
      }, error = function(e) {
          .rgse_write_fail(e, paste0("GO_overrepresentation_test_BP_",i,"_",geneset,""))
      })
      tryCatch({
                  ego <- c()
                  if (.n_valid_genes == 0) rgse_skip("none of the genes in this set is in the annotation"); ego <- enrichGO(gene          = convert_ids(genes_of_interest[[geneset]],mode),
                                universe = universe,
                                minGSSize = minGS,
                                maxGSSize = maxGS,
                                OrgDb         = orgDB,
                                keyType  = .sym_kt,
                                ont           = "MF",
                                pAdjustMethod = i,
                                pvalueCutoff  = 1,
                                qvalueCutoff  = 1,
                                readable      = TRUE)
                  ego_df <- rgse_sort_gene_cells(ego)
                  if (NROW(ego_df) == 0) rgse_skip("no GO term within the gene set size limits contains these genes")
                  ego_df$summary_LogFC <- unlist(lapply(lapply(ego_df$geneID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                  ego_df$summary_LogFC_2 <- unlist(lapply(strsplit(ego_df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                  ego_df$summary_LogFC <- unlist(lapply(strsplit(ego_df$geneID,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                  ego_df$summary_POS <- unlist(lapply(strsplit(ego_df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                  ego_df$summary_NEG <- unlist(lapply(strsplit(ego_df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                  write.table(ego_df,file=paste0("GO_overrepresentation_test_MF_",i,"_",geneset,".txt"),col.names = T,row.names = F,quote = F,sep="\t")
                  keep_cp_object(ego, "ora", "MF", geneset, basename)
                  .rgse_safe_plot(goplot(ego), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_MF_",i,"_",geneset,".pdf"),width=15, height=15)
                  .rgse_safe_plot(barplot(ego, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_MF_",i,"_",geneset,"_barplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(dotplot(ego, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_MF_",i,"_",geneset,"_dotplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(cnetplot(ego), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_MF_",i,"_",geneset,"_cnetplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(heatplot(ego, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_MF_",i,"_",geneset,"_heatplot.pdf"),width=15, height=15)
                  delayedAssign(".termsim", pairwise_termsim(ego))
                  .rgse_safe_plot(treeplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_MF_",i,"_",geneset,"_treeplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(emapplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_MF_",i,"_",geneset,"_emapplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(upsetplot(ego), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_MF_",i,"_",geneset,"_upsetplot.pdf"),width=15, height=15)
                  if (pmc_plots == "yes") .rgse_safe_plot(pmcplot(ego$Description[1:10], 2010:as.integer(format(Sys.Date(), "%Y"))), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_MF_",i,"_",geneset,"_pmcplot.pdf"),width=15, height=15)
                  if(cluster_enrich=="yes"){
                    clusters <- findPathClusters(ego@result)
                    p <- plotPathClusters(enrichment = ego@result, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                    ggsave(p, filename = paste0("GO_overrepresentation_test_MF_",i,"_",geneset,"_aPEAR.pdf"),width=15, height=15)
                    suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_overrepresentation_test_MF_",i,"_",geneset,"_aPEAR.html"),selfcontained = TRUE))
                    write.table(clusters$clusters,file=paste0("GO_overrepresentation_test_MF_",i,"_",geneset,"_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    write.table(clusters$similarity,file=paste0("GO_overrepresentation_test_MF_",i,"_",geneset,"_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")                  
                  }
      }, error = function(e) {
          .rgse_write_fail(e, paste0("GO_overrepresentation_test_MF_",i,"_",geneset,""))
      })
      tryCatch({
                  ego <- c()
                  if (.n_valid_genes == 0) rgse_skip("none of the genes in this set is in the annotation"); ego <- enrichGO(gene          = convert_ids(genes_of_interest[[geneset]],mode),
                              universe = universe,
                              minGSSize = minGS,
                              maxGSSize = maxGS,
                              OrgDb         = orgDB,
                              keyType  = .sym_kt,
                              ont           = "CC",
                              pAdjustMethod = i,
                              pvalueCutoff  = 1,
                              qvalueCutoff  = 1,
                              readable      = TRUE)
                  ego_df <- rgse_sort_gene_cells(ego)
                  if (NROW(ego_df) == 0) rgse_skip("no GO term within the gene set size limits contains these genes")
                  ego_df$summary_LogFC <- unlist(lapply(lapply(ego_df$geneID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                  ego_df$summary_LogFC_2 <- unlist(lapply(strsplit(ego_df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                  ego_df$summary_LogFC <- unlist(lapply(strsplit(ego_df$geneID,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                  ego_df$summary_POS <- unlist(lapply(strsplit(ego_df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                  ego_df$summary_NEG <- unlist(lapply(strsplit(ego_df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                  write.table(ego_df,file=paste0("GO_overrepresentation_test_CC_",i,"_",geneset,".txt"),col.names = T,row.names = F,quote = F,sep="\t")
                  keep_cp_object(ego, "ora", "CC", geneset, basename)
                  .rgse_safe_plot(goplot(ego), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_CC_",i,"_",geneset,".pdf"),width=15, height=15)
                  .rgse_safe_plot(barplot(ego, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_CC_",i,"_",geneset,"_barplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(dotplot(ego, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_CC_",i,"_",geneset,"_dotplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(cnetplot(ego), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_CC_",i,"_",geneset,"_cnetplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(heatplot(ego, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_CC_",i,"_",geneset,"_heatplot.pdf"),width=15, height=15)
                  delayedAssign(".termsim", pairwise_termsim(ego))
                  .rgse_safe_plot(treeplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_CC_",i,"_",geneset,"_treeplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(emapplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_CC_",i,"_",geneset,"_emapplot.pdf"),width=15, height=15)
                  .rgse_safe_plot(upsetplot(ego), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_CC_",i,"_",geneset,"_upsetplot.pdf"),width=15, height=15)
                  if (pmc_plots == "yes") .rgse_safe_plot(pmcplot(ego$Description[1:10], 2010:as.integer(format(Sys.Date(), "%Y"))), filename = paste0(getwd(),"/go_figs/","GO_overrepresentation_test_CC_",i,"_",geneset,"_pmcplot.pdf"),width=15, height=15)
                  if(cluster_enrich=="yes"){
                    clusters <- findPathClusters(ego@result)
                    p <- plotPathClusters(enrichment = ego@result, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                    ggsave(p, filename = paste0("GO_overrepresentation_test_CC_",i,"_",geneset,"_aPEAR.pdf"),width=15, height=15)
                    suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_overrepresentation_test_CC_",i,"_",geneset,"_aPEAR.html"),selfcontained = TRUE))
                    write.table(clusters$clusters,file=paste0("GO_overrepresentation_test_CC_",i,"_",geneset,"_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    write.table(clusters$similarity,file=paste0("GO_overrepresentation_test_CC_",i,"_",geneset,"_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")                  
                  }
      }, error = function(e) {
          .rgse_write_fail(e, paste0("GO_overrepresentation_test_CC_",i,"_",geneset,""))
      })

      ###### 3. KEGG over-representation:    
          while(dev.cur() > 1) dev.off()
          Sys.sleep(sample(1:5, size = 1))
          print(paste0("Processing ",file,"_",name_internal,"... KEGG over-representation"))
          tryCatch({
              if (length(entrez_ids) == 0) rgse_skip("none of the genes in this set has an Entrez ID"); kk <- suppressMessages(enrichKEGG(gene= entrez_ids,
                               organism     = org,
                               universe = universe_2,
                               minGSSize = minGS,
                               maxGSSize = maxGS,
                               pAdjustMethod = i,
                               pvalueCutoff = 1,
                               qvalueCutoff = 1))
              .rgse_safe_plot(barplot(kk, showCategory=20), filename = paste0(getwd(),"/kegg_paths_snapshots/","KEGG_overrepresentation_test",i,"_",geneset,"_barplot.pdf"),width=15, height=15)
              .rgse_safe_plot(dotplot(kk, showCategory=20), filename = paste0(getwd(),"/kegg_paths_snapshots/","KEGG_overrepresentation_test",i,"_",geneset,"_dotplot.pdf"),width=15, height=15)
              .rgse_safe_plot(cnetplot(kk), filename = paste0(getwd(),"/kegg_paths_snapshots/","KEGG_overrepresentation_test",i,"_",geneset,"_cnetplot.pdf"),width=15, height=15)
              .rgse_safe_plot(heatplot(kk, showCategory=20), filename = paste0(getwd(),"/kegg_paths_snapshots/","KEGG_overrepresentation_test",i,"_",geneset,"_heatplot.pdf"),width=15, height=15)
              .rgse_safe_plot(emapplot(pairwise_termsim(kk)), filename = paste0(getwd(),"/kegg_paths_snapshots/","KEGG_overrepresentation_test",i,"_",geneset,"_emapplot.pdf"),width=15, height=15)
              .rgse_safe_plot(upsetplot(kk), filename = paste0(getwd(),"/kegg_paths_snapshots/","KEGG_overrepresentation_test",i,"_",geneset,"_upsetplot.pdf"),width=15, height=15)
              kk_write <- rgse_sort_gene_cells(kk@result)
              kk_write$Gene_ID <-  unlist(lapply(strsplit(kk_write$geneID,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
              kk_write$Custom_id <- unlist(lapply(strsplit(kk_write$geneID,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
              kk_write$summary_LogFC <- unlist(lapply(lapply(kk_write$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
              kk_write$summary_LogFC_2 <- unlist(lapply(strsplit(kk_write$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
              kk_write$summary_LogFC <- unlist(lapply(strsplit(kk_write$Gene_ID,","),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))              
              kk_write$summary_up <- unlist(lapply(strsplit(kk_write$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
              kk_write$summary_down <- unlist(lapply(strsplit(kk_write$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
              write.table(kk_write,file=paste0("KEGG_enrich_",i,"_",geneset,".txt"),col.names = T,row.names = F,quote = F,sep="\t")
              if(cluster_enrich=="yes"){
                clusters <- findPathClusters(kk_write)
                p <- plotPathClusters(enrichment = kk_write, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                ggsave(p, filename = paste0("KEGG_enrich_",i,"_",geneset,"_aPEAR.pdf"),width=15, height=15)
                suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("KEGG_enrich_",i,"_",geneset,"_aPEAR.html"),selfcontained = TRUE))
                write.table(clusters$clusters,file=paste0("KEGG_enrich_",i,"_",geneset,"_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                write.table(clusters$similarity,file=paste0("KEGG_enrich_",i,"_",geneset,"_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
              }
          }, error = function(e) {
              .rgse_write_fail(e, paste0("KEGG_enrich_",i,"_",geneset,""))
          })        
        
      ###### 4. KEGG pathways visualization:
              while(dev.cur() > 1) dev.off()
              Sys.sleep(sample(1:5, size = 1))
              print(paste0("Processing ",file,"_",name_internal,"... KEGG pathways visualization"))
              paths_list <- unique(unlist(lapply(list.files(path = getwd(), pattern = paste0("^KEGG_enrich_", i, "_", geneset, "\\.txt$"), full.names = TRUE), function(x){
                data <- read.delim(x)
                data_filtered <- data$ID[data$pvalue < 0.05]
              })))
              .kegg_fc <- genes_of_interest[["readlist_fc_backg"]]
              .kegg_fc <- .kegg_fc[names(.kegg_fc) %in% genes_of_interest[[geneset]]]
              names(.kegg_fc) <- convert_ids(names(.kegg_fc), mode)
              .kegg_fc <- .kegg_fc[names(.kegg_fc) %in% entrez_ids_keys$SYMBOL]
              names(.kegg_fc) <- entrez_ids_keys$ENTREZID[match(names(.kegg_fc), entrez_ids_keys$SYMBOL)]
              .kegg_fc <- .kegg_fc[!is.na(names(.kegg_fc)) & !duplicated(names(.kegg_fc))]
              .kegg_wd <- getwd()
              .rgse_mclapply_timeout(paths_list, .rgse_inner_cores, 3600, function(f){
                tryCatch({
                  safe_pathview(gene.data=.kegg_fc,pathway.id=f,species=org,
                                out_file=paste0(.kegg_wd,"/kegg_paths_snapshots/",f,"_",geneset,".pathview.png"),
                                keep_kegg_copy=paste0(.kegg_wd,"/kegg_paths_snapshots"))
                }, error = function(e) {
                  writeLines(as.character(e), paste0(.kegg_wd,"/kegg_paths_snapshots/err.txt"))
                })
              })

      ###### 5. Reactome over-representation:      
          while(dev.cur() > 1) dev.off()
          print(paste0("Processing ",file,"_",name_internal,"... Reactome over-representation"))
          tryCatch({
            gse_enrich <- c()
            if (length(entrez_ids) == 0) rgse_skip("none of the genes in this set has an Entrez ID"); gse_enrich <- suppressMessages(enrichPathway(gene= entrez_ids,
                                                    organism = organism_cp_react,
                                                    universe = universe_2,
                                                    minGSSize = minGS,
                                                    maxGSSize = maxGS,
                                                    pvalueCutoff = 1,
                                                    qvalueCutoff = 1,
                                                    pAdjustMethod = i))
            df <- rgse_sort_gene_cells(gse_enrich@result)
            df$Gene_ID <- unlist(lapply(strsplit(df$geneID,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
            df$Custom_ID <- unlist(lapply(strsplit(df$geneID,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
            df$summary_LogFC <- unlist(lapply(lapply(df$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
            df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
            df$summary_LogFC <- unlist(lapply(strsplit(df$Gene_ID,","),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
            df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
            df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
            write.table(df,file=paste0("REACT_",i,"_",geneset,".txt"),col.names = T,row.names = F,quote = F,sep="\t")
            if(cluster_enrich=="yes"){
              clusters <- findPathClusters(df)
              p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
              ggsave(p, filename = paste0("REACT_",i,"_",geneset,"_aPEAR.pdf"),width=15, height=15)
              suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("REACT_",i,"_",geneset,"_aPEAR.html"),selfcontained = TRUE))
              write.table(clusters$clusters,file=paste0("REACT_",i,"_",geneset,"_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
              write.table(clusters$similarity,file=paste0("REACT_",i,"_",geneset,"_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
            }
          }, error = function(e) {
                  .rgse_write_fail(e, paste0("REACT_",i,"_",geneset,""))
          })

      ###### 6. Reactome pathways visualization:
          while(dev.cur() > 1) dev.off()
          print(paste0("Processing ",file,"_",name_internal,"... Reactome pathways visualization"))
          paths_list <- unique(unlist(lapply(list.files(path = getwd(), pattern = paste0("^REACT_", i, "_", geneset, "\\.txt$"), full.names = TRUE), function(x){
              data <- read.delim(x)
              data_filtered <- data$Description[data$pvalue < 0.05]
          })))
          .react_wd <- getwd()
          .not_drawn <- setdiff(paths_list, .react_graphite)
          if (length(.not_drawn)) cat(paste0(.not_drawn, "\n"), sep = "", file = paste0(.react_wd, "/reactome_paths_snapshots/not_in_graphite.txt"), append = TRUE)
          paths_list <- intersect(paths_list, .react_graphite)
          dir.create(.react_claims, recursive = TRUE, showWarnings = FALSE)
          paths_list <- Filter(function(f) suppressWarnings(dir.create(file.path(.react_claims, utils::URLencode(gsub(" ","_",substr(f,0,40)), reserved = TRUE)), showWarnings = FALSE)), paths_list)
          .rgse_mclapply_timeout(paths_list, .rgse_inner_cores, 3600, function(f){
            tryCatch({
              .rgse_safe_plot(viewPathway(f,readable = TRUE,organism = organism_cp_react),filename = paste0(.react_wd,"/reactome_paths_snapshots/",gsub(" ","_",substr(f,0,40)),"_Reactome.pdf"),width=15, height=15, create.dir=T)
            }, error = function(e) {
              .rgse_write_fail(e, paste0(.react_wd,"/reactome_paths_snapshots/",gsub(" ","_",substr(f,0,40)),"_Reactome"))
            })
          })        
    }

    if(all_analyses=="yes" || gsea_default=="yes"){
        print(paste0("Processing ",file,"_",name_internal,"... Gene Set Enrichment Analysis of Gene Ontology"))
      
      ###### 7. Gene Set Enrichment Analysis of Gene Ontology:
          while(dev.cur() > 1) dev.off()
          if(identical(geneset, .rgse_gsea_unit)){
              f <- "readlist_fc_backg"
              b <- sort(unlist(genes_of_interest[f]),decreasing=T); names(b) <- convert_ids(gsub(paste0(f,"."),"",names(b)),mode); b <- b[!is.na(names(b)) & nzchar(names(b)) & !duplicated(names(b))]
              tryCatch({
                        gse_enrich <- c()
                        set.seed(123); gse_enrich <- suppressMessages(gseGO(geneList= b,                                           
                                           minGSSize = minGS,
                                           maxGSSize = maxGS,
                                           OrgDb        = orgDB,
                                           ont          = "ALL",
                                           keyType  = .sym_kt,
                                           pvalueCutoff = 1,
                                           pAdjustMethod = i,
                                           verbose      = FALSE))
                        df <- gse_enrich@result
                        df$summary_LogFC <- unlist(lapply(lapply(df$core_enrichment, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                        df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                        df$summary_LogFC <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                        df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                        df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                        write.table(df,file=paste0("GO_GSEA_",f,"_",i,"_fgsea.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        if(cluster_enrich=="yes"){
                          clusters <- findPathClusters(df)
                          p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                          ggsave(p, filename = paste0("GO_GSEA_",f,"_",i,"_fgsea_aPEAR.pdf"),width=15, height=15)
                          suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_GSEA_",f,"_",i,"_fgsea_aPEAR.html"),selfcontained = TRUE))
                          write.table(clusters$clusters,file=paste0("GO_GSEA_",f,"_",i,"_fgsea_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                          write.table(clusters$similarity,file=paste0("GO_GSEA_",f,"_",i,"_fgsea_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        }
              }, error = function(e) {
                        .rgse_write_fail(e, paste0("GO_GSEA_",f,"_",i,"_fgsea"))
              })
              tryCatch({
                        gse_enrich <- c()
                        set.seed(123); gse_enrich <- suppressMessages(gseGO(geneList=b,
                                         minGSSize = minGS,
                                         maxGSSize = maxGS,
                                         OrgDb        = orgDB,
                                         ont          = "BP",
                                         keyType  = .sym_kt,
                                         pvalueCutoff = 1,
                                         pAdjustMethod = i,
                                         verbose      = FALSE))
                        df <- gse_enrich@result
                        df$summary_LogFC <- unlist(lapply(lapply(df$core_enrichment, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                        df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                        df$summary_LogFC <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                        df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                        df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                        write.table(df,file=paste0("GO_GSEA_",f,"_",i,"_fgsea_BP.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        keep_cp_object(gse_enrich, "gsea", "BP", geneset, basename)
                        .rgse_safe_plot(goplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_BP.pdf"),width=15, height=15)
                        .rgse_safe_plot(dotplot(gse_enrich, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_BP_dotplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(cnetplot(gse_enrich,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_BP_cnetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(heatplot(gse_enrich, showCategory=20,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_BP_heatplot.pdf"),width=15, height=15)
                        delayedAssign(".termsim", pairwise_termsim(gse_enrich))
                        if (all_analyses == "yes") .rgse_safe_plot(treeplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_BP_treeplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(emapplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_BP_emapplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(upsetplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_BP_upsetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes" && pmc_plots == "yes") .rgse_safe_plot(pmcplot(gse_enrich@result$Description[1:10], 2010:as.integer(format(Sys.Date(), "%Y"))), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_BP_pmcplot.pdf"),width=15, height=15)
                        .rgse_safe_plot(ridgeplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_BP_ridgeplot.pdf"),width=15, height=15)
                        if(cluster_enrich=="yes"){
                          clusters <- findPathClusters(df)
                          p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                          ggsave(p, filename = paste0("GO_GSEA_",f,"_",i,"_fgsea_BP_aPEAR.pdf"),width=15, height=15)
                          suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_GSEA_",f,"_",i,"_fgsea_BP_aPEAR.html"),selfcontained = TRUE))
                          write.table(clusters$clusters,file=paste0("GO_GSEA_",f,"_",i,"_fgsea_BP_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                          write.table(clusters$similarity,file=paste0("GO_GSEA_",f,"_",i,"_fgsea_BP_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        }
              }, error = function(e) {
                        .rgse_write_fail(e, paste0("GO_GSEA_",f,"_",i,"_fgsea_BP"))
              })
              tryCatch({
                        gse_enrich <- c()
                        set.seed(123); gse_enrich <- suppressMessages(gseGO(geneList=b,
                                         minGSSize = minGS,
                                         maxGSSize = maxGS,
                                         OrgDb        = orgDB,
                                         ont          = "MF",
                                         keyType  = .sym_kt,
                                         pvalueCutoff = 1,
                                         pAdjustMethod = i,
                                         verbose      = FALSE))
                        df <- gse_enrich@result
                        df$summary_LogFC <- unlist(lapply(lapply(df$core_enrichment, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                        df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                        df$summary_LogFC <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                        df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                        df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                        write.table(df,file=paste0("GO_GSEA_",f,"_",i,"_fgsea_MF.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        keep_cp_object(gse_enrich, "gsea", "MF", geneset, basename)
                        .rgse_safe_plot(goplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_MF.pdf"),width=15, height=15)
                        .rgse_safe_plot(dotplot(gse_enrich, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_MF_dotplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(cnetplot(gse_enrich,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_MF_cnetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(heatplot(gse_enrich, showCategory=20,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_MF_heatplot.pdf"),width=15, height=15)
                        delayedAssign(".termsim", pairwise_termsim(gse_enrich))
                        if (all_analyses == "yes") .rgse_safe_plot(treeplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_MF_treeplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(emapplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_MF_emapplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(upsetplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_MF_upsetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes" && pmc_plots == "yes") .rgse_safe_plot(pmcplot(gse_enrich@result$Description[1:10], 2010:as.integer(format(Sys.Date(), "%Y"))), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_MF_pmcplot.pdf"),width=15, height=15)
                        .rgse_safe_plot(ridgeplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_MF_ridgeplot.pdf"),width=15, height=15)
                        if(cluster_enrich=="yes"){
                          clusters <- findPathClusters(df)
                          p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                          ggsave(p, filename = paste0("GO_GSEA_",f,"_",i,"_fgsea_MF_aPEAR.pdf"),width=15, height=15)
                          suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_GSEA_",f,"_",i,"_fgsea_MF_aPEAR.html"),selfcontained = TRUE))
                          write.table(clusters$clusters,file=paste0("GO_GSEA_",f,"_",i,"_fgsea_MF_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                          write.table(clusters$similarity,file=paste0("GO_GSEA_",f,"_",i,"_fgsea_MF_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        }
              }, error = function(e) {
                        .rgse_write_fail(e, paste0("GO_GSEA_",f,"_",i,"_fgsea_MF"))
              })
              tryCatch({
                        gse_enrich <- c()
                        set.seed(123); gse_enrich <- suppressMessages(gseGO(geneList=b,
                                         minGSSize = minGS,
                                         maxGSSize = maxGS,
                                         OrgDb        = orgDB,
                                         ont          = "CC",
                                         keyType  = .sym_kt,
                                         pvalueCutoff = 1,
                                         pAdjustMethod = i,
                                         verbose      = FALSE))
                        df <- gse_enrich@result
                        df$summary_LogFC <- unlist(lapply(lapply(df$core_enrichment, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                        df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                        df$summary_LogFC <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                        df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                        df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                        write.table(df,file=paste0("GO_GSEA_",f,"_",i,"_fgsea_CC.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        keep_cp_object(gse_enrich, "gsea", "CC", geneset, basename)
                        .rgse_safe_plot(goplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_CC.pdf"),width=15, height=15)
                        .rgse_safe_plot(dotplot(gse_enrich, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_CC_dotplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(cnetplot(gse_enrich,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_CC_cnetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(heatplot(gse_enrich, showCategory=20,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_CC_heatplot.pdf"),width=15, height=15)
                        delayedAssign(".termsim", pairwise_termsim(gse_enrich))
                        if (all_analyses == "yes") .rgse_safe_plot(treeplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_CC_treeplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(emapplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_CC_emapplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(upsetplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_CC_upsetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes" && pmc_plots == "yes") .rgse_safe_plot(pmcplot(gse_enrich@result$Description[1:10], 2010:as.integer(format(Sys.Date(), "%Y"))), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_CC_pmcplot.pdf"),width=15, height=15)
                        .rgse_safe_plot(ridgeplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_fgsea_CC_ridgeplot.pdf"),width=15, height=15)
                        if(cluster_enrich=="yes"){
                          clusters <- findPathClusters(df)
                          p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                          ggsave(p, filename = paste0("GO_GSEA_",f,"_",i,"_fgsea_CC_aPEAR.pdf"),width=15, height=15)
                          suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_GSEA_",f,"_",i,"_fgsea_CC_aPEAR.html"),selfcontained = TRUE))
                          write.table(clusters$clusters,file=paste0("GO_GSEA_",f,"_",i,"_fgsea_CC_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                          write.table(clusters$similarity,file=paste0("GO_GSEA_",f,"_",i,"_fgsea_CC_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        }
              }, error = function(e) {
                        .rgse_write_fail(e, paste0("GO_GSEA_",f,"_",i,"_fgsea_CC"))
              })
              if (all_analyses == "yes") tryCatch({
                        gse_enrich <- c()
                        set.seed(123); gse_enrich <- suppressMessages(gseGO(geneList=b,
                                         minGSSize = minGS,
                                         maxGSSize = maxGS,
                                         OrgDb        = orgDB,
                                         ont          = "ALL",
                                         keyType  = .sym_kt,
                                         pvalueCutoff = 1,
                                         pAdjustMethod = i,
                                         verbose      = FALSE,
                                         nPerm = 100))
                        df <- gse_enrich@result
                        df$summary_LogFC <- unlist(lapply(lapply(df$core_enrichment, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                        df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                        df$summary_LogFC <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                        df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                        df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                        write.table(df,file=paste0("GO_GSEA_",f,"_",i,"_DOSE.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        if(cluster_enrich=="yes"){
                          clusters <- findPathClusters(df)
                          p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                          ggsave(p, filename = paste0("GO_GSEA_",f,"_",i,"_DOSE_aPEAR.pdf"),width=15, height=15)
                          suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_GSEA_",f,"_",i,"_DOSE_aPEAR.html"),selfcontained = TRUE))
                          write.table(clusters$clusters,file=paste0("GO_GSEA_",f,"_",i,"_DOSE_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                          write.table(clusters$similarity,file=paste0("GO_GSEA_",f,"_",i,"_DOSE_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        }
              }, error = function(e) {
                        .rgse_write_fail(e, paste0("GO_GSEA_",f,"_",i,"_DOSE"))
              })
              if (all_analyses == "yes") tryCatch({
                        gse_enrich <- c()
                        set.seed(123); gse_enrich <- suppressMessages(gseGO(geneList=b,
                                        minGSSize = minGS,
                                        maxGSSize = maxGS,
                                        OrgDb        = orgDB,
                                        ont          = "BP",
                                        keyType  = .sym_kt,
                                        pvalueCutoff = 1,
                                        pAdjustMethod = padjustmethod,
                                        verbose      = FALSE,
                                        nPerm = 100))
                        df <- gse_enrich@result
                        df$summary_LogFC <- unlist(lapply(lapply(df$core_enrichment, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                        df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                        df$summary_LogFC <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                        df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                        df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                        write.table(df,file=paste0("GO_GSEA_",f,"_",i,"_DOSE_BP.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        .rgse_safe_plot(goplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_BP.pdf"),width=15, height=15)
                        .rgse_safe_plot(dotplot(gse_enrich, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_BP_dotplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(cnetplot(gse_enrich,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_BP_cnetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(heatplot(gse_enrich, showCategory=20,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_BP_heatplot.pdf"),width=15, height=15)
                        delayedAssign(".termsim", pairwise_termsim(gse_enrich))
                        if (all_analyses == "yes") .rgse_safe_plot(treeplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_BP_treeplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(emapplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_BP_emapplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(upsetplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_BP_upsetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes" && pmc_plots == "yes") .rgse_safe_plot(pmcplot(gse_enrich@result$Description[1:10], 2010:as.integer(format(Sys.Date(), "%Y"))), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_BP_pmcplot.pdf"),width=15, height=15)
                        .rgse_safe_plot(ridgeplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_BP_ridgeplot.pdf"),width=15, height=15)
                        if(cluster_enrich=="yes"){
                          clusters <- findPathClusters(df)
                          p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                          ggsave(p, filename = paste0("GO_GSEA_",f,"_",i,"_DOSE_BP_aPEAR.pdf"),width=15, height=15)
                          suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_GSEA_",f,"_",i,"_DOSE_BP_aPEAR.html"),selfcontained = TRUE))
                          write.table(clusters$clusters,file=paste0("GO_GSEA_",f,"_",i,"_DOSE_BP_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                          write.table(clusters$similarity,file=paste0("GO_GSEA_",f,"_",i,"_DOSE_BP_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        }
              }, error = function(e) {
                        .rgse_write_fail(e, paste0("GO_GSEA_",f,"_",i,"_DOSE_BP"))
              })
              if (all_analyses == "yes") tryCatch({
                        gse_enrich <- c()
                        set.seed(123); gse_enrich <- suppressMessages(gseGO(geneList=b,
                                        minGSSize = minGS,
                                        maxGSSize = maxGS,
                                        OrgDb        = orgDB,
                                        ont          = "MF",
                                        keyType  = .sym_kt,
                                        pvalueCutoff = 1,
                                        pAdjustMethod = i,
                                        verbose      = FALSE,
                                        nPerm = 100))
                        df <- gse_enrich@result
                        df$summary_LogFC <- unlist(lapply(lapply(df$core_enrichment, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                        df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                        df$summary_LogFC <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                        df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                        df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                        write.table(df,file=paste0("GO_GSEA_",f,"_",i,"_DOSE_MF.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        .rgse_safe_plot(goplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_MF.pdf"),width=15, height=15)
                        .rgse_safe_plot(dotplot(gse_enrich, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_MF_dotplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(cnetplot(gse_enrich,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_MF_cnetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(heatplot(gse_enrich, showCategory=20,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_MF_heatplot.pdf"),width=15, height=15)
                        delayedAssign(".termsim", pairwise_termsim(gse_enrich))
                        if (all_analyses == "yes") .rgse_safe_plot(treeplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_MF_treeplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(emapplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_MF_emapplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(upsetplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_MF_upsetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes" && pmc_plots == "yes") .rgse_safe_plot(pmcplot(gse_enrich@result$Description[1:10], 2010:as.integer(format(Sys.Date(), "%Y"))), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_MF_pmcplot.pdf"),width=15, height=15)
                        .rgse_safe_plot(ridgeplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_MF_ridgeplot.pdf"),width=15, height=15)
                        if(cluster_enrich=="yes"){
                          clusters <- findPathClusters(df)
                          p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                          ggsave(p, filename = paste0("GO_GSEA_",f,"_",i,"_DOSE_MF_aPEAR.pdf"),width=15, height=15)
                          suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_GSEA_",f,"_",i,"_DOSE_MF_aPEAR.html"),selfcontained = TRUE))
                          write.table(clusters$clusters,file=paste0("GO_GSEA_",f,"_",i,"_DOSE_MF_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                          write.table(clusters$similarity,file=paste0("GO_GSEA_",f,"_",i,"_DOSE_MF_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        }
              }, error = function(e) {
                        .rgse_write_fail(e, paste0("GO_GSEA_",f,"_",i,"_DOSE_MF"))
              })
              if (all_analyses == "yes") tryCatch({
                        gse_enrich <- c()
                        set.seed(123); gse_enrich <- suppressMessages(gseGO(geneList=b,
                                        minGSSize = minGS,
                                        maxGSSize = maxGS,
                                        OrgDb        = orgDB,
                                        ont          = "CC",
                                        keyType  = .sym_kt,
                                        pvalueCutoff = 1,
                                        pAdjustMethod = i,
                                        verbose      = FALSE,
                                        nPerm = 100))
                        df <- gse_enrich@result
                        df$summary_LogFC <- unlist(lapply(lapply(df$core_enrichment, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,"/"))]}),function(y){paste(y,collapse=",")}))
                        df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                        df$summary_LogFC <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                        df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                        df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                        write.table(df,file=paste0("GO_GSEA_",f,"_",i,"_DOSE_CC.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        .rgse_safe_plot(goplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_CC.pdf"),width=15, height=15)
                        .rgse_safe_plot(dotplot(gse_enrich, showCategory=20), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_CC_dotplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(cnetplot(gse_enrich,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_CC_cnetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(heatplot(gse_enrich, showCategory=20,foldChange=b), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_CC_heatplot.pdf"),width=15, height=15)
                        delayedAssign(".termsim", pairwise_termsim(gse_enrich))
                        if (all_analyses == "yes") .rgse_safe_plot(treeplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_CC_treeplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(emapplot(.termsim), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_CC_emapplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes") .rgse_safe_plot(upsetplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_CC_upsetplot.pdf"),width=15, height=15)
                        if (all_analyses == "yes" && pmc_plots == "yes") .rgse_safe_plot(pmcplot(gse_enrich@result$Description[1:10], 2010:as.integer(format(Sys.Date(), "%Y"))), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_CC_pmcplot.pdf"),width=15, height=15)
                        .rgse_safe_plot(ridgeplot(gse_enrich), filename = paste0(getwd(),"/go_figs/","GO_GSEA_",f,"_",i,"_DOSE_CC_ridgeplot.pdf"),width=15, height=15)
                        if(cluster_enrich=="yes"){
                          clusters <- findPathClusters(df)
                          p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                          ggsave(p, filename = paste0("GO_GSEA_",f,"_",i,"_DOSE_CC_aPEAR.pdf"),width=15, height=15)
                          suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("GO_GSEA_",f,"_",i,"_DOSE_CC_aPEAR.html"),selfcontained = TRUE))
                          write.table(clusters$clusters,file=paste0("GO_GSEA_",f,"_",i,"_DOSE_CC_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                          write.table(clusters$similarity,file=paste0("GO_GSEA_",f,"_",i,"_DOSE_CC_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        }
              }, error = function(e) {
                        .rgse_write_fail(e, paste0("GO_GSEA_",f,"_",i,"_DOSE_CC"))
              })
          }         
                
        ###### 8. Gene Set Enrichment Analysis of KEGG:
          while(dev.cur() > 1) dev.off()
          if(identical(geneset, .rgse_gsea_unit)){
              print(paste0("Processing ",file,"_",name_internal,"... Gene Set Enrichment Analysis of KEGG"))
              f <- "readlist_fc_backg"
              b <- sort(unlist(genes_of_interest[f]),decreasing=T); names(b) <- convert_ids(gsub(paste0(f,"."),"",names(b)),mode); b <- b[!is.na(names(b)) & nzchar(names(b)) & !duplicated(names(b))]
              b <- b[names(b) %in% entrez_ids_keys$SYMBOL]; names(b) <- entrez_ids_keys$ENTREZID[match(names(b),entrez_ids_keys$SYMBOL)]
              tryCatch({
                      gse_enrich <- c(); Sys.sleep(sample(1:5, size = 1))
                      set.seed(123); gse_enrich <- suppressMessages(gseKEGG(geneList= b,
                                                             minGSSize = minGS,
                                                             maxGSSize = maxGS,
                                                             organism = org,
                                                             pvalueCutoff = 1,
                                                             pAdjustMethod = i,
                                                             verbose      = FALSE))
                      df <- gse_enrich@result
                      df$Gene_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                      df$Custom_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                      df$summary_LogFC <- unlist(lapply(lapply(df$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
                      df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                      df$summary_LogFC <- unlist(lapply(strsplit(df$Gene_ID,","),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                      df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                      df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                      write.table(df,file=paste0("KEGG_GSEA_",f,"_",i,"_fgsea.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      for (k in if (all_analyses == "yes") gse_enrich@result$ID[gse_enrich@result$pvalue < 0.05] else character(0)){
                        safe_pathview(gene.data=b,pathway.id=k,species=org,
                                      out_file=paste0(getwd(),"/kegg_paths_snapshots/",k,"_","KEGG_GSEA_",f,"_",i,"_fgsea.png"))
                      }
                      if(cluster_enrich=="yes"){
                        clusters <- findPathClusters(df)
                        p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                        ggsave(p, filename = paste0("KEGG_GSEA_",f,"_",i,"_fgsea_aPEAR.pdf"),width=15, height=15)
                        suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("KEGG_GSEA_",f,"_",i,"_fgsea_aPEAR.html"),selfcontained = TRUE))
                        write.table(clusters$clusters,file=paste0("KEGG_GSEA_",f,"_",i,"_fgsea_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        write.table(clusters$similarity,file=paste0("KEGG_GSEA_",f,"_",i,"_fgsea_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      }
              }, error = function(e) {
                  .rgse_write_fail(e, paste0("KEGG_GSEA_",f,"_",i,"_fgsea"))
              })
              if (all_analyses == "yes") tryCatch({
                      gse_enrich <- c(); Sys.sleep(sample(1:5, size = 1))
                      set.seed(123); gse_enrich <- suppressMessages(gseKEGG(geneList= b,
                                                             minGSSize = minGS,
                                                             maxGSSize = maxGS,
                                                             organism = org,
                                                             pvalueCutoff = 1,
                                                             pAdjustMethod = i,
                                                             verbose      = FALSE))
                      df <- gse_enrich@result
                      df$Gene_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                      df$Custom_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                      df$summary_LogFC <- unlist(lapply(lapply(df$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
                      df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                      df$summary_LogFC <- unlist(lapply(strsplit(df$Gene_ID,","),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                      df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                      df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                      write.table(df,file=paste0("KEGG_DOSE_",f,"_",i,"_DOSE.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      for (k in if (all_analyses == "yes") gse_enrich@result$ID[gse_enrich@result$pvalue < 0.05] else character(0)){
                        safe_pathview(gene.data=b,pathway.id=k,species=org,
                                      out_file=paste0(getwd(),"/kegg_paths_snapshots/",k,"_","KEGG_DOSE_",f,"_",i,"_DOSE.png"))
                      }
                      if(cluster_enrich=="yes"){
                        clusters <- findPathClusters(df)
                        p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                        ggsave(p, filename = paste0("KEGG_GSEA_",f,"_",i,"_DOSE_aPEAR.pdf"),width=15, height=15)
                        suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("KEGG_GSEA_",f,"_",i,"_DOSE_aPEAR.html"),selfcontained = TRUE))
                        write.table(clusters$clusters,file=paste0("KEGG_GSEA_",f,"_",i,"_DOSE_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        write.table(clusters$similarity,file=paste0("KEGG_GSEA_",f,"_",i,"_DOSE_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      }
              }, error = function(e) {
                  .rgse_write_fail(e, paste0("KEGG_DOSE_",f,"_",i,"_DOSE"))
              })
          }
        
        
        ###### 9. KEGG Module over-representation:
          while(dev.cur() > 1) dev.off()
          print(paste0("Processing ",file,"_",name_internal,"... KEGG Module over-representation"))
          if (ora_unit && all_analyses == "yes") tryCatch({
                gse_enrich <- c(); Sys.sleep(sample(1:5, size = 1))
                gse_enrich <- suppressMessages(enrichMKEGG(gene= entrez_ids,
                                                           universe = universe_2,
                                                           minGSSize = minGS,
                                                           maxGSSize = maxGS,
                                                           organism = org,
                                                           pvalueCutoff = 1,
                                                           qvalueCutoff = 1,
                                                           pAdjustMethod = i))
                kk_write <- rgse_sort_gene_cells(gse_enrich@result)
                kk_write$Gene_ID <-  unlist(lapply(strsplit(kk_write$geneID,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                kk_write$Custom_id <- unlist(lapply(strsplit(kk_write$geneID,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                kk_write$summary_LogFC <- unlist(lapply(lapply(kk_write$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
                kk_write$summary_LogFC_2 <- unlist(lapply(strsplit(kk_write$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")})); kk_write$summary_LogFC <- unlist(lapply(strsplit(kk_write$Gene_ID,","),function(x){paste(x,a$logFC_sense[a$Gene_ID %in% x],sep="_",collapse="/")}))
                kk_write$summary_up <- unlist(lapply(strsplit(kk_write$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                kk_write$summary_down <- unlist(lapply(strsplit(kk_write$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                write.table(kk_write,file=paste0("MKEGG_",i,"_",geneset,".txt"),col.names = T,row.names = F,quote = F,sep="\t")
                if(cluster_enrich=="yes"){
                  clusters <- findPathClusters(kk_write)
                  p <- plotPathClusters(enrichment = kk_write, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                  ggsave(p, filename = paste0("MKEGG_",i,"_",geneset,"_aPEAR.pdf"),width=15, height=15)
                  suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("MKEGG_",i,"_",geneset,"_aPEAR.html"),selfcontained = TRUE))
                  write.table(clusters$clusters,file=paste0("MKEGG_",i,"_",geneset,"_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                  write.table(clusters$similarity,file=paste0("MKEGG_",i,"_",geneset,"_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                }
          }, error = function(e) {
                  .rgse_write_fail(e, paste0("MKEGG_",i,"_",geneset,""))
          })
        
        
        ###### 10. Gene Set Enrichment Analysis of KEGG modules:
          while(dev.cur() > 1) dev.off()
          if(identical(geneset, .rgse_gsea_unit) && all_analyses == "yes"){
                print(paste0("Processing ",file,"_",name_internal,"... Gene Set Enrichment Analysis of KEGG modules"))
                f <- "readlist_fc_backg"
                b <- sort(unlist(genes_of_interest[f]),decreasing=T); names(b) <- convert_ids(gsub(paste0(f,"."),"",names(b)),mode); b <- b[!is.na(names(b)) & nzchar(names(b)) & !duplicated(names(b))]
                b <- b[names(b) %in% entrez_ids_keys$SYMBOL]; names(b) <- entrez_ids_keys$ENTREZID[match(names(b),entrez_ids_keys$SYMBOL)]
                tryCatch({
                      gse_enrich <- c(); Sys.sleep(sample(1:5, size = 1))
                      set.seed(123); gse_enrich <- suppressMessages(gseMKEGG(geneList= b,
                                                              minGSSize = minGS,
                                                              maxGSSize = maxGS,
                                                              organism = org,
                                                              pvalueCutoff = 1,
                                                              pAdjustMethod = i,
                                                              verbose      = FALSE))
                      df <- gse_enrich@result
                      df$Gene_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                      df$Custom_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                      df$summary_LogFC <- unlist(lapply(lapply(df$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
                      df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                      df$summary_LogFC <- unlist(lapply(strsplit(df$Gene_ID,","),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                      df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                      df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                      write.table(df,file=paste0("MKEGG_GSEA_",f,"_",i,"_fgsea.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      if(cluster_enrich=="yes"){
                        clusters <- findPathClusters(df)
                        p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                        ggsave(p, filename = paste0("MKEGG_GSEA_",f,"_",i,"_fgsea_aPEAR.pdf"),width=15, height=15)
                        suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("MKEGG_GSEA_",f,"_",i,"_fgsea_aPEAR.html"),selfcontained = TRUE))
                        write.table(clusters$clusters,file=paste0("MKEGG_GSEA_",f,"_",i,"_fgsea_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        write.table(clusters$similarity,file=paste0("MKEGG_GSEA_",f,"_",i,"_fgsea_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      }
                }, error = function(e) {
                  .rgse_write_fail(e, paste0("MKEGG_GSEA_",f,"_",i,"_fgsea"))
                })
                tryCatch({
                      gse_enrich <- c(); Sys.sleep(sample(1:5, size = 1))
                      set.seed(123); gse_enrich <- suppressMessages(gseMKEGG(geneList= b,
                                                              minGSSize = minGS,
                                                              maxGSSize = maxGS,
                                                              organism = org,
                                                              pvalueCutoff = 1,
                                                              pAdjustMethod = i,
                                                              verbose      = FALSE,
                                                              nPerm = 100))
                      df <- gse_enrich@result
                      df$Gene_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                      df$Custom_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                      df$summary_LogFC <- unlist(lapply(lapply(df$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
                      df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                      df$summary_LogFC <- unlist(lapply(strsplit(df$Gene_ID,","),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                      df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                      df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                      write.table(df,file=paste0("MKEGG_GSEA_",f,"_",i,"_DOSE.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      if(cluster_enrich=="yes"){
                        clusters <- findPathClusters(df)
                        p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                        ggsave(p, filename = paste0("MKEGG_GSEA_",f,"_",i,"_DOSE_aPEAR.pdf"),width=15, height=15)
                        suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("MKEGG_GSEA_",f,"_",i,"_DOSE_aPEAR.html"),selfcontained = TRUE))
                        write.table(clusters$clusters,file=paste0("MKEGG_GSEA_",f,"_",i,"_DOSE_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                        write.table(clusters$similarity,file=paste0("MKEGG_GSEA_",f,"_",i,"_DOSE_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      }
                }, error = function(e) {
                  .rgse_write_fail(e, paste0("MKEGG_GSEA_",f,"_",i,"_DOSE"))
                })
          }    
        
        
        ###### 11. WikiPathways over-representation:
          while(dev.cur() > 1) dev.off()
          print(paste0("Processing ",file,"_",name_internal,"... WikiPathways over-representation"))
          if (ora_unit && all_analyses == "yes") tryCatch({
            gse_enrich <- c(); Sys.sleep(sample(1:5, size = 1))
            if (is.na(.wp_org)) rgse_skip("WikiPathways has no gene sets for this organism"); gse_enrich <- suppressMessages(enrichWP(gene= entrez_ids,
                                                       universe = universe_2,
                                                       minGSSize = minGS,
                                                       maxGSSize = maxGS,
                                                       organism = .wp_org,
                                                       pvalueCutoff = 1,
                                                       qvalueCutoff = 1,
                                                       pAdjustMethod = i))
            df <- rgse_sort_gene_cells(gse_enrich@result)
            df$Gene_ID <- unlist(lapply(strsplit(df$geneID,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
            df$Custom_ID <- unlist(lapply(strsplit(df$geneID,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
            df$summary_LogFC <- unlist(lapply(lapply(df$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
            df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
            df$summary_LogFC <- unlist(lapply(strsplit(df$Gene_ID,","),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
            df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
            df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
            write.table(df,file=paste0("WP_",i,"_",geneset,".txt"),col.names = T,row.names = F,quote = F,sep="\t")
            if(cluster_enrich=="yes"){
              clusters <- findPathClusters(df)
              p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
              ggsave(p, filename = paste0("WP_",i,"_",geneset,"_aPEAR.pdf"),width=15, height=15)
              suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("WP_",i,"_",geneset,"_aPEAR.html"),selfcontained = TRUE))
              write.table(clusters$clusters,file=paste0("WP_",i,"_",geneset,"_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
              write.table(clusters$similarity,file=paste0("WP_",i,"_",geneset,"_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
            }
          }, error = function(e) {
                  .rgse_write_fail(e, paste0("WP_",i,"_",geneset,""))
          })            
        
        
        ###### 12. Gene set enrichment analyses of WikiPathways:
          while(dev.cur() > 1) dev.off()
          if(identical(geneset, .rgse_gsea_unit) && all_analyses == "yes"){
            print(paste0("Processing ",file,"_",name_internal,"... Gene set enrichment analyses of WikiPathways"))
            f <- "readlist_fc_backg"
            b <- sort(unlist(genes_of_interest[f]),decreasing=T); names(b) <- convert_ids(gsub(paste0(f,"."),"",names(b)),mode); b <- b[!is.na(names(b)) & nzchar(names(b)) & !duplicated(names(b))]
            b <- b[names(b) %in% entrez_ids_keys$SYMBOL]; names(b) <- entrez_ids_keys$ENTREZID[match(names(b),entrez_ids_keys$SYMBOL)]
            tryCatch({
                    gse_enrich <- c(); Sys.sleep(sample(1:5, size = 1))
                    if (is.na(.wp_org)) rgse_skip("WikiPathways has no gene sets for this organism"); set.seed(123); gse_enrich <- suppressMessages(gseWP(geneList= b,                                                            
                                                            minGSSize = minGS,
                                                            maxGSSize = maxGS,
                                                            organism = .wp_org,
                                                            pvalueCutoff = 1,
                                                            pAdjustMethod = i,
                                                            verbose      = FALSE))
                    df <- gse_enrich@result
                    df$Gene_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                    df$Custom_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                    df$summary_LogFC <- unlist(lapply(lapply(df$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
                    df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                    df$summary_LogFC <- unlist(lapply(strsplit(df$Gene_ID,","),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                    df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                    df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                    write.table(df,file=paste0("WP_GSEA_",f,"_",i,"_fgsea.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    if(cluster_enrich=="yes"){
                      clusters <- findPathClusters(df)
                      p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                      ggsave(p, filename = paste0("WP_GSEA_",i,"_",geneset,"_fgsea_aPEAR.pdf"),width=15, height=15)
                      suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("WP_GSEA",i,"_",geneset,"_fgsea_aPEAR.html"),selfcontained = TRUE))
                      write.table(clusters$clusters,file=paste0("WP_GSEA_",i,"_",geneset,"_fgsea_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      write.table(clusters$similarity,file=paste0("WP_GSEA_",i,"_",geneset,"_fgsea_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    }
            }, error = function(e) {
                  .rgse_write_fail(e, paste0("WP_GSEA_",f,"_",i,"_fgsea"))
            })
            tryCatch({
                    gse_enrich <- c(); Sys.sleep(sample(1:5, size = 1))
                    if (is.na(.wp_org)) rgse_skip("WikiPathways has no gene sets for this organism"); set.seed(123); gse_enrich <- suppressMessages(gseWP(geneList= b,                                                            
                                                            minGSSize = minGS,
                                                            maxGSSize = maxGS,
                                                            organism = .wp_org,
                                                            pvalueCutoff = 1,
                                                            pAdjustMethod = i,
                                                            verbose      = FALSE,
                                                            nPerm = 100))
                    df <- gse_enrich@result
                    df$Gene_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                    df$Custom_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                    df$summary_LogFC <- unlist(lapply(lapply(df$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
                    df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                    df$summary_LogFC <- unlist(lapply(strsplit(df$Gene_ID,","),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                    df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                    df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                    write.table(df,file=paste0("WP_GSEA_",f,"_",i,"_DOSE.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    if(cluster_enrich=="yes"){
                      clusters <- findPathClusters(df)
                      p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                      ggsave(p, filename = paste0("WP_GSEA_",i,"_",geneset,"_DOSE_aPEAR.pdf"),width=15, height=15)
                      suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("WP_GSEA",i,"_",geneset,"_DOSE_aPEAR.html"),selfcontained = TRUE))
                      write.table(clusters$clusters,file=paste0("WP_GSEA_",i,"_",geneset,"_DOSE_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      write.table(clusters$similarity,file=paste0("WP_GSEA_",i,"_",geneset,"_DOSE_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    }
            }, error = function(e) {
                  .rgse_write_fail(e, paste0("WP_GSEA_",f,"_",i,"_DOSE"))
            })
          }       
        
        ###### 13. Gene set enrichment analyses of Reactome:
          while(dev.cur() > 1) dev.off()
          if(identical(geneset, .rgse_gsea_unit)){
                  print(paste0("Processing ",file,"_",name_internal,"... Gene set enrichment analyses of Reactome"))
                  f <- "readlist_fc_backg"
                  b <- sort(unlist(genes_of_interest[f]),decreasing=T); names(b) <- convert_ids(gsub(paste0(f,"."),"",names(b)),mode); b <- b[!is.na(names(b)) & nzchar(names(b)) & !duplicated(names(b))]
                  b <- b[names(b) %in% entrez_ids_keys$SYMBOL]; names(b) <- entrez_ids_keys$ENTREZID[match(names(b),entrez_ids_keys$SYMBOL)]
                  tryCatch({
                    gse_enrich <- c()
                    set.seed(123); gse_enrich <- suppressMessages(gsePathway(geneList=b,                                                         
                                                         minGSSize = minGS,
                                                         maxGSSize = maxGS,
                                                         organism = organism_cp_react,
                                                         pvalueCutoff = 1,
                                                         pAdjustMethod = i,
                                                         verbose      = FALSE))
                    df <- gse_enrich@result
                    df$Gene_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                    df$Custom_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                    df$summary_LogFC <- unlist(lapply(lapply(df$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
                    df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                    df$summary_LogFC <- unlist(lapply(strsplit(df$Gene_ID,","),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                    df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                    df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                    write.table(df,file=paste0("REACT_GSEA_",f,"_",i,"_fgsea.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    if(cluster_enrich=="yes"){
                      clusters <- findPathClusters(df)
                      p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                      ggsave(p, filename = paste0("REACT_GSEA_",i,"_",geneset,"_fgsea_aPEAR.pdf"),width=15, height=15)
                      suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("REACT_GSEA",i,"_",geneset,"_fgsea_aPEAR.html"),selfcontained = TRUE))
                      write.table(clusters$clusters,file=paste0("REACT_GSEA_",i,"_",geneset,"_fgsea_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      write.table(clusters$similarity,file=paste0("REACT_GSEA_",i,"_",geneset,"_fgsea_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    }
                  }, error = function(e) {
                    .rgse_write_fail(e, paste0("REACT_GSEA_",f,"_",i,"_fgsea"))
                  })
                  if (all_analyses == "yes") tryCatch({
                    gse_enrich <- c()
                    set.seed(123); gse_enrich <- suppressMessages(gsePathway(geneList=b,
                                                         minGSSize = minGS,
                                                         maxGSSize = maxGS,
                                                         organism = organism_cp_react,
                                                         pvalueCutoff = 1,
                                                         pAdjustMethod = i,
                                                         verbose      = FALSE,
                                                         nPerm = 100))
                    df <- gse_enrich@result
                    df$Gene_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$SYMBOL[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                    df$Custom_ID <- unlist(lapply(strsplit(df$core_enrichment,"/"),function(x){paste(unique(entrez_ids_keys$Custom_ID[entrez_ids_keys$ENTREZID %in% x]),collapse=",")}))
                    df$summary_LogFC <- unlist(lapply(lapply(df$Gene_ID, function(x){a$logFC_sense[a$Gene_ID %in% unlist(strsplit(x,","))]}),function(y){paste(y,collapse=",")}))
                    df$summary_LogFC_2 <- unlist(lapply(strsplit(df$summary_LogFC,",",),function(x){paste(names(table(x)),table(x),sep="_",collapse=",")}))
                    df$summary_LogFC <- unlist(lapply(strsplit(df$Gene_ID,","),function(x){paste(x[order(x)],a$logFC_sense[a$Gene_ID %in% x[order(x)]],sep="_",collapse="/")}))
                    df$summary_POS <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_POS","",grep("_POS",x,val=T)))),collapse=",")}))
                    df$summary_NEG <- unlist(lapply(strsplit(df$summary_LogFC,"/"),function(x){paste(sort(unique(gsub("_NEG","",grep("_NEG",x,val=T)))),collapse=",")}))
                    write.table(df,file=paste0("REACT_GSEA_",f,"_",i,"_DOSE.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    if(cluster_enrich=="yes"){
                      clusters <- findPathClusters(df)
                      p <- plotPathClusters(enrichment = df, sim = clusters$similarity, clusters = clusters$clusters, repelLabels = TRUE, drawEllipses = TRUE)
                      ggsave(p, filename = paste0("REACT_GSEA_",i,"_",geneset,"_DOSE_aPEAR.pdf"),width=15, height=15)
                      suppressWarnings(htmlwidgets::saveWidget(widget = plotly::ggplotly(p),file = paste0("REACT_GSEA",i,"_",geneset,"_DOSE_aPEAR.html"),selfcontained = TRUE))
                      write.table(clusters$clusters,file=paste0("REACT_GSEA_",i,"_",geneset,"_DOSE_aPEAR_clusters.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                      write.table(clusters$similarity,file=paste0("REACT_GSEA_",i,"_",geneset,"_DOSE_aPEAR_similarity.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    }
                  }, error = function(e) {
                    .rgse_write_fail(e, paste0("REACT_GSEA_",f,"_",i,"_DOSE"))
                  })
          }        
        
                   
        ###### 14. Over-representation analyses for human databases (DO, NCG and DGN):
          while(dev.cur() > 1) dev.off()
          if(organism_cp=="Homo sapiens" && all_analyses == "yes"){
                  print(paste0("Processing ",file,"_",name_internal,"... Over-representation analyses for human databases (DO, NCG and DGN)"))
                  if (ora_unit) {
                  tryCatch({
                    ego <- c()
                    ego <- enrichDO(gene          = entrez_ids,
                                    ont           = "DO",
                                    universe = universe_2,
                                    minGSSize = minGS,
                                    maxGSSize = maxGS,
                                    pAdjustMethod = i,
                                    pvalueCutoff  = 1,
                                    qvalueCutoff  = 1,
                                    readable      = TRUE)
                    # head(ego)
                    write.table(rgse_sort_gene_cells(ego),file=paste0("DO_overrepresentation_test_",i,"_",geneset,"_DO.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                  }, error = function(e) {
                    .rgse_write_fail(e, paste0("DO_overrepresentation_test_",i,"_",geneset,"_DO"))
                  })
                  tryCatch({
                    ego <- c()
                    ego <- enrichDO(gene          = entrez_ids,
                                    ont           = "DOLite",
                                    universe = universe_2,
                                    minGSSize = minGS,
                                    maxGSSize = maxGS,
                                    pAdjustMethod = i,
                                    pvalueCutoff  = 1,
                                    qvalueCutoff  = 1,
                                    readable      = TRUE)
                    # head(ego)
                    write.table(rgse_sort_gene_cells(ego),file=paste0("DO_overrepresentation_test_",i,"_",geneset,"_DOLite.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                  }, error = function(e) {
                    .rgse_write_fail(e, paste0("DO_overrepresentation_test_",i,"_",geneset,"_DOLite"))
                  })
                  tryCatch({
                      ego <- c()  
                      ego <- enrichNCG(gene          = entrez_ids,
                                       pAdjustMethod = i,
                                       universe = universe_2,
                                       minGSSize = minGS,
                                       maxGSSize = maxGS,
                                       pvalueCutoff  = 1,
                                       qvalueCutoff  = 1,
                                       readable      = TRUE)
                      # head(ego)
                      write.table(rgse_sort_gene_cells(ego),file=paste0("NGC_overrepresentation_test_",i,"_",geneset,".txt"),col.names = T,row.names = F,quote = F,sep="\t")
                  }, error = function(e) {
                    .rgse_write_fail(e, paste0("NGC_overrepresentation_test_",i,"_",geneset,""))
                  })
                  tryCatch({
                      ego <- c()  
                      ego <- enrichDGN(gene          = entrez_ids,
                                       pAdjustMethod = i,
                                       universe = universe_2,
                                       minGSSize = minGS,
                                       maxGSSize = maxGS,
                                       pvalueCutoff  = 1,
                                       qvalueCutoff  = 1,
                                       readable      = TRUE)
                      # head(ego)
                      write.table(rgse_sort_gene_cells(ego),file=paste0("DGN_overrepresentation_test_",i,"_",geneset,".txt"),col.names = T,row.names = F,quote = F,sep="\t")
                  }, error = function(e) {
                    .rgse_write_fail(e, paste0("DGN_overrepresentation_test_",i,"_",geneset,""))
                  })
                  }
                       
                
                  if(identical(geneset, .rgse_gsea_unit)){
                    f <- "readlist_fc_backg"
                    b <- sort(unlist(genes_of_interest[f]),decreasing=T); names(b) <- convert_ids(gsub(paste0(f,"."),"",names(b)),mode); b <- b[!is.na(names(b)) & nzchar(names(b)) & !duplicated(names(b))]
                    b <- b[names(b) %in% entrez_ids_keys$SYMBOL]; names(b) <- entrez_ids_keys$ENTREZID[match(names(b),entrez_ids_keys$SYMBOL)]
                    tryCatch({
                          gse_enrich <- c()
                          set.seed(123); gse_enrich <- suppressMessages(gseDO(geneList= b,
                                                                    minGSSize = minGS,
                                                                    maxGSSize = maxGS,
                                                                    pvalueCutoff = 1,
                                                                    pAdjustMethod = i,
                                                                    verbose      = FALSE))
                          write.table(gse_enrich@result,file=paste0("DO_GSEA_",f,"_",i,"_fgsea.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    }, error = function(e) {
                      .rgse_write_fail(e, paste0("DO_GSEA_",f,"_",i,"_fgsea"))
                    })
                    tryCatch({
                          gse_enrich <- c()  
                          set.seed(123); gse_enrich <- suppressMessages(gseDO(geneList= b,
                                                                    minGSSize = minGS,
                                                                    maxGSSize = maxGS,
                                                                    pvalueCutoff = 1,
                                                                    pAdjustMethod = i,
                                                                    verbose      = FALSE,
                                                                    nPerm = 100))
                          write.table(gse_enrich@result,file=paste0("DO_GSEA_",f,"_",i,"_DOSE.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    }, error = function(e) {
                      .rgse_write_fail(e, paste0("DO_GSEA_",f,"_",i,"_DOSE"))
                    })
                    
                    tryCatch({
                          gse_enrich <- c()  
                          set.seed(123); gse_enrich <- suppressMessages(gseNCG(geneList= b,
                                                               minGSSize = minGS,
                                                               maxGSSize = maxGS,
                                                               pvalueCutoff = 1,
                                                               pAdjustMethod = i,
                                                               verbose      = FALSE))
                          write.table(gse_enrich@result,file=paste0("NCG_GSEA_",f,"_",i,"_fgsea.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    }, error = function(e) {
                      .rgse_write_fail(e, paste0("NCG_GSEA_",f,"_",i,"_fgsea"))
                    })
                    tryCatch({
                          gse_enrich <- c()  
                          set.seed(123); gse_enrich <- suppressMessages(gseNCG(geneList= b,
                                                               minGSSize = minGS,
                                                               maxGSSize = maxGS,
                                                               pvalueCutoff = 1,
                                                               pAdjustMethod = i,
                                                               verbose      = FALSE,
                                                               nPerm = 100))
                          write.table(gse_enrich@result,file=paste0("NCG_GSEA_",f,"_",i,"_DOSE.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    }, error = function(e) {
                      .rgse_write_fail(e, paste0("NCG_GSEA_",f,"_",i,"_DOSE"))
                    })
                    
                    tryCatch({
                          gse_enrich <- c()  
                          set.seed(123); gse_enrich <- suppressMessages(gseDGN(geneList= b,
                                                                minGSSize = minGS,
                                                                maxGSSize = maxGS,
                                                                pvalueCutoff = 1,
                                                                pAdjustMethod = i,
                                                                verbose      = FALSE))
                          write.table(gse_enrich@result,file=paste0("DGN_GSEA_",f,"_",i,"_fgsea.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    }, error = function(e) {
                      .rgse_write_fail(e, paste0("DGN_GSEA_",f,"_",i,"_fgsea"))
                    })
                    tryCatch({
                          gse_enrich <- c()  
                          set.seed(123); gse_enrich <- suppressMessages(gseDGN(geneList= b,
                                                                minGSSize = minGS,
                                                                maxGSSize = maxGS,
                                                                pvalueCutoff = 1,
                                                                pAdjustMethod = i,
                                                                verbose      = FALSE,
                                                                nPerm = 100))
                          write.table(gse_enrich@result,file=paste0("DGN_GSEA_",f,"_",i,"_DOSE.txt"),col.names = T,row.names = F,quote = F,sep="\t")
                    }, error = function(e) {
                      .rgse_write_fail(e, paste0("DGN_GSEA_",f,"_",i,"_DOSE"))
                    })
                  }
          }
        }
    }
    cores_2 <- max(1, as.integer(cores))
    .rgse_units <- grep("_backg",grep("readlist_",names(genes_of_interest),invert=T,val=T),invert=T,val=T)
    if (all_analyses == "yes" || gsea_default == "yes") .rgse_units <- c(.rgse_units, "ranked")
    .rgse_gsea_unit <- "ranked"
    .rgse_inner_cores <- max(1, floor(cores_2 / max(1, length(.rgse_units))))
    .react_graphite <- if (is.na(.org_info$graphite) || !any(.rgse_units != "ranked")) character(0) else tryCatch(names(graphite::pathways(.org_info$graphite, "reactome")), error = function(e) character(0))
    .react_claims <- file.path(tempdir(), "rgse_reactome_drawn", basename)
    unlink(.react_claims, recursive = TRUE)
    unlink(c(list.files(path2, pattern = "^plots_not_drawn\\.txt$", recursive = TRUE, full.names = TRUE), file.path(path2, "reactome_paths_snapshots", "not_in_graphite.txt")))
    mclapply(
      mc.cores = min(cores_2, max(1, length(.rgse_units))),
      mc.preschedule = FALSE,
      X = c(intersect("ranked", .rgse_units), setdiff(.rgse_units, "ranked")),
      FUN = process_file_within
    )
    for (.pnd in list.files(path2, pattern = "^plots_not_drawn\\.txt$", recursive = TRUE, full.names = TRUE)) writeLines(sort(readLines(.pnd, warn = FALSE, encoding = "UTF-8"), method = "radix"), .pnd, useBytes = TRUE)
    .nig <- file.path(path2, "reactome_paths_snapshots", "not_in_graphite.txt")
    if (file.exists(.nig)) writeLines(c(if (is.na(.org_info$graphite)) paste0("Skipped: graphite has no Reactome pathways for ", organism_cp, ", so no pathway snapshots are drawn") else "Skipped: pathways absent from graphite's Reactome set for this organism, no snapshot drawn:", sort(unique(readLines(.nig, warn = FALSE, encoding = "UTF-8")), method = "radix")), .nig, useBytes = TRUE)
    bundle_cp_objects(basename)

    print(paste0("Processing ",file,"... Tidying up..."))
    ### Remove empty files and tar everything:
    system(paste0("find ", path2, " -type f -exec awk 'NR>1{exit 1}' {} \\; -exec rm -f {} \\;"))      
    print(paste0("DONE with ",file, "_Current date: ",date()))
  }

### Parallel processing:
print("List of files:");cat(files, sep = "\n")
print(paste0("Processing... Many figures are going to be showed, but please double check the parameters used (default) and the possibilities within https://yulab-smu.top/biomedical-knowledge-mining-book/enrichplot.html. it is likely that some of the plots should be redo manually to optimize them..."))
print(paste0("Processing... Remember that to visualize particular pathways of interest in KEGG, the functions pathway() and browseKEGG can be used, https://yulab-smu.top/biomedical-knowledge-mining-book/clusterprofiler-kegg.html#visualize-enriched-kegg-pathways"))
print(paste0("Processing... Here all the pathways that may be of interest in KEGG (i..e pval < 0.05) are shown for all alternatives"))
print(paste0("Processing... Remember that to visualize particular pathways of interest in Reactome, the function viewPathway() can be used, https://yulab-smu.top/biomedical-knowledge-mining-book/reactomepa.html#pathway-visualization"))
print(paste0("Processing... Here all the pathways that may be of interest in Reactome (i..e pval < 0.05) are shown, but without coloring because it would change for each case... please redo if required adding the parameter 'foldChange=' in the function"))

cores_3 <- max(1, round(as.numeric(cores)/6))
mclapply(
    mc.cores = cores_3,
    X = files,
    FUN = process_file
)

# Tidying...
#setwd(path)
#print("Tidying...")
#removeEmptyDirs <- function(directory) {
  # List all directories
  #dirs <- list.dirs(directory, recursive = TRUE)
  #dirs <- dirs[grep("funct",dirs)]
  
  # Check each directory
  #for (fold in dirs) {
    # If the directory is empty
    #if (length(dir(fold)) < 3 && fold!=path) {
      # Remove the directory
      #invisible(unlink(fold, recursive = TRUE))
      #print(paste0("Removing ",fold))
    #}
  #}
#}
#removeEmptyDirs(path)

#save.image(file.path(path,"funct_enrich_clusterProfiler_globalenvir.RData"))
print("ALL DONE clusterProfiler")
print(paste0("Current date: ",date()))
