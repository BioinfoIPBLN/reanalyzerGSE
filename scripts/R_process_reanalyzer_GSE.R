#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
path <- args[1]
input_dir <- args[2]
output_dir <- args[3]
genes <- args[4] # If not provided, "none"
filter_option <- args[5] # For now, bin or standard
organism <- args[6]

targets_file <- args[7] # if not provided, "no"
diff_soft <- args[8] # if not provided, "edgeR"
batch_format <- args[9] # if not provided, "fact"
covariab <- args[10] # if not provided, "none"
covariab_format <- args[11] # if not provided, "num"
cdseq_exec <- args[12] # if not provided, "no"
restrict_comparisons <- args[13] # if not provided, "no"
full_analyses <- args[14] # if not provided, "yes"
venn_volcano <- args[15] # if not provided, "none"
pattern_to_remove <- args[16] # if not provided, "no"
annotation_file <- args[17] # GTF/GFF path
fc_seq_key <- args[18] # featureCounts seqid, e.g. "gene_name"
fc_feat_type <- args[19] # featureCounts feature type, e.g. "exon"
sc_count_matrix <- args[20] # sc/snRNA count matrix path, or "none"
sc_phenotype <- args[21] # sc phenotype file path, or "none"
bulk_expression_matrix <- args[22] # bulk expression matrix path, or "none"

.rgse_scripts_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.rgse_scripts_dir, "R_qs_helpers.R"))
source(file.path(.rgse_scripts_dir, "R_gene_id_helpers.R"))
source(file.path(.rgse_scripts_dir, "R_de_helpers.R"))
de_settings <- rgse_de_settings()
covs_all <- rgse_parse_covariates(covariab, covariab_format)

PSEUDOCOUNT <- 1
PSEUDO_TAG  <- paste0("log2_", PSEUDOCOUNT)
expr_col    <- paste0("Expr_RPKM_", PSEUDO_TAG)

###### Load read counts, format, filter, start differential expression analyses, get normalized counts, save...:
  cat("\nProcessing counts and getting figures...\n")
  cat(paste0(input_dir,". Current date: ",date()))
  
  # Check for available readcount directories
  rc_dirs <- list.files(input_dir, pattern = "_readcount_results$", full.names = TRUE, include.dirs = TRUE)
  kallisto_dir <- paste0(input_dir, "/kallisto_results")
  gene_counts <- NULL
  if (dir.exists(kallisto_dir)) {
      cat(paste0("\nFound Kallisto results at: ", kallisto_dir, "\n"))
      files <- list.files(kallisto_dir, pattern = "abundance.tsv", recursive = TRUE, full.names = TRUE)
      if (length(files) == 0) stop("No abundance.tsv files found in kallisto_results")
      
      cat(paste0("Loading ", length(files), " Kallisto abundance files...\n"))
      
      # Load counts
      # 1=target_id, 4=est_counts
      a <- lapply(files, function(x) {
          dt <- data.table::fread(x, select = c(1,4))
          # Sample name is the directory name
          colnames(dt) <- c("Geneid", basename(dirname(x))) 
          return(dt)
      })
      
      # Load lengths from first file (1=target_id, 2=length) - assuming constant across samples
      b <- data.table::fread(files[1], select = c(1,2))
      colnames(b) <- c("Geneid", "Length")
      
      gene_counts <- Reduce(function(x,y) merge(x,y,by="Geneid", all=TRUE), a)
      gene_counts <- merge(gene_counts, b, by="Geneid", all.x=TRUE)
      
      # Replace NA with 0 for counts
      gene_counts[is.na(gene_counts)] <- 0
      
      # Ensure Length is not 0 (Kallisto length should be fine, but just in case)
      gene_counts$Length[gene_counts$Length == 0] <- 1
      
      gene_counts <- as.data.frame(gene_counts)
      
      cat("\nKallisto reads loaded (Transcript level)...\n")
      
  } else if (length(rc_dirs) > 0) {
    rc_dir <- rc_dirs[1]
    if (length(rc_dirs) > 1) {
      cat(paste0("\nWarning: Multiple readcount directories found. Using: ", rc_dir, "\n"))
    }
    
    tab_files <- list.files(rc_dir, pattern = "\\.tab$", full.names = TRUE)
    if (length(tab_files) == 0) {
      stop(paste0("No .tab count files found in readcount directory: ", rc_dir, ". Please check that featureCounts / alignment completed successfully."))
    }
    
    cat(paste0("\nReading counts from: ", rc_dir, " (", length(tab_files), " count files)\n"))

    a <- lapply(tab_files, function(x) { data.table::fread(x)[, c(1, 7)] })
    b <- as.data.frame(unique(data.table::rbindlist(lapply(tab_files, function(x) { data.table::fread(x)[, c(1, 6)] }))))
    cat("\nReads loaded...\n")
    b$Length[is.na(b$Length)] <- 0
    gene_counts <- Reduce(merge, a)
    colnames(gene_counts)[2:dim(gene_counts)[2]] <- gsub(".*_results/|_readcount\\.tab$|_hisat2_readcount\\.tab$|_star_readcount\\.tab$", "", colnames(gene_counts)[2:dim(gene_counts)[2]])
    gene_counts <- as.data.frame(merge(gene_counts, b))
  } else {
    stop(paste0("No readcount results directory found in ", input_dir))
  }
  

  rownames(gene_counts) <- gene_counts$Geneid
  gene_counts <- gene_counts[,-1]
  gene_counts$Gene_ID <- canonicalise_gene_ids(rownames(gene_counts))
  colnames(gene_counts) <- basename(colnames(gene_counts))

  # Clean sample column names: remove _STAR.*, _hisat2.*, .fastq.gz. These are per-sample
  # artifacts, so no mate suffix is stripped: a trailing _1/_2 here is part of the sample name.
  sample_cols <- setdiff(colnames(gene_counts), c("Geneid", "Gene_ID", "Length"))
  clean_cols <- rgse_resolve_collisions(rgse_sample_id(sample_cols), sample_cols, "count column names")
  colnames(gene_counts)[match(sample_cols, colnames(gene_counts))] <- clean_cols
  # Reorder so gene_counts columns follow the order of GSMXXXXXXX, or alfanumeric if GSM not present in the colnames:
  if (length(grep("_GSM[0-9]",colnames(gene_counts)))==0){
    # order() and not mixedorder(): samples_info.txt (and the design files pasted alongside
    # it) are built from `ls` of the reads folder, so plain collation is the contract here.
    smp <- grep("Length|Gene_ID",colnames(gene_counts),invert=T); meta <- grep("Length|Gene_ID",colnames(gene_counts))
    gene_counts <- gene_counts[,c(smp[order(colnames(gene_counts)[smp])],meta)]
  } else {
    idx <- colnames(gene_counts)[unlist(lapply(strsplit(colnames(gene_counts),"_|__"),function(x){any(startsWith(x,"GSM"))}))]
    gene_counts <- gene_counts[,c(idx[gtools::mixedorder(unlist(lapply(strsplit(idx[unlist(lapply(strsplit(idx,"_|__"),function(x){any(startsWith(x,"GSM"))}))],"_+"),function(x){grep("^GSM",x,val=T)})))],"Gene_ID","Length")]
  }
  # This is crucial, also double checking reordering based on SRR* if present in the names:
  if (length(grep("_SRR[0-9]",colnames(gene_counts)))!=0){
    idx <- colnames(gene_counts)[unlist(lapply(strsplit(colnames(gene_counts),"_|__"),function(x){any(startsWith(x,"SRR"))}))]
    gene_counts <- gene_counts[,c(idx[gtools::mixedorder(unlist(lapply(strsplit(idx[unlist(lapply(strsplit(idx,"_|__"),function(x){any(startsWith(x,"SRR"))}))],"_+"),function(x){grep("^SRR",x,val=T)})))],"Gene_ID","Length")]
  }
  dir.create(output_dir,showWarnings=F)
  write.table(gene_counts[,c(grep("Gene_ID",colnames(gene_counts)),grep("Length",colnames(gene_counts)),grep("Gene_ID|Length",colnames(gene_counts),invert=T))],
              file=file.path(output_dir,"Raw_counts_genes.txt"),quote = F,row.names = F, col.names = T,sep = "\t")
 
  # CDSeq preliminary deconvolution:
  if (cdseq_exec=="CDSeq"){
    suppressMessages(library(CDSeq,quiet = T,warn.conflicts = F))
    read_length <- data.table::fread(list.files(dirname(input_dir),pattern="*.ini",full.names=T)[1],fill=T)
    read_length <- as.numeric(gsub("read_length=","",grep("read_length",read_length$V1,val=T))) + 1 # in the miARma.ini the read_length is -1, so here +1 to restore
    gene_length_arg <- as.vector(gene_counts[,c("Length")]-read_length+1); gene_length_arg[gene_length_arg <= 1] <- 2
    result_cdseq <- CDSeq(bulk_data =  as.matrix(gene_counts[,grep("Gene_ID|Length",colnames(gene_counts),invert=T)]), 
                          cell_type_number = 2:30,
                          gene_length = gene_length_arg,
                          dilution_factor = 10,
                          mcmc_iterations = 1000,
                          verbose = T)
    qs2::qs_save(result_cdseq,paste0(output_dir,"/result_cdseq.qs2"))
    print(paste0("Number of cell types estimated by CDSeq: ",result_cdseq$estT))
    print("Estimated proportions for the number of cell types estimated by CDSeq: ")
    result_cdseq$estProp; cat("\n\n")
  }

  # BisqueRNA reference-based deconvolution:
  if (cdseq_exec=="BisqueRNA"){
    cat("\n\nRunning BisqueRNA reference-based deconvolution...\n")
    tryCatch({
      suppressMessages(library(Biobase, quiet = T, warn.conflicts = F))
      suppressMessages(library(BisqueRNA, quiet = T, warn.conflicts = F))

      # Read user-provided bulk expression matrix
      cat(paste0("Reading bulk expression matrix: ", bulk_expression_matrix, "\n"))
      bulk_raw <- read.table(bulk_expression_matrix, head = T, sep = "\t", check.names = F)
      dup_genes_bulk <- unique(bulk_raw[,1][duplicated(bulk_raw[,1])])
      bulk_raw <- bulk_raw[!(bulk_raw[,1] %in% dup_genes_bulk), ]
      bulk_mat <- as.matrix(bulk_raw[, -1])
      rownames(bulk_mat) <- bulk_raw[, 1]
      bulk.eset <- Biobase::ExpressionSet(assayData = bulk_mat)
      cat(paste0("Bulk matrix: ", nrow(bulk_mat), " genes x ", ncol(bulk_mat), " samples\n"))

      # Read user-provided sc/snRNA count matrix
      cat(paste0("Reading sc/snRNA count matrix: ", sc_count_matrix, "\n"))
      sc_raw <- read.table(sc_count_matrix, head = T, sep = "\t", check.names = F)
      dup_genes_sc <- unique(sc_raw[,1][duplicated(sc_raw[,1])])
      sc_raw <- sc_raw[!(sc_raw[,1] %in% dup_genes_sc), ]
      sc.counts.matrix <- as.matrix(sc_raw[, -1])
      rownames(sc.counts.matrix) <- sc_raw[, 1]
      cat(paste0("sc matrix: ", nrow(sc.counts.matrix), " genes x ", ncol(sc.counts.matrix), " cells\n"))

      # Read user-provided sc phenotype
      cat(paste0("Reading sc phenotype: ", sc_phenotype, "\n"))
      sc_pheno_raw <- read.table(sc_phenotype, head = T, sep = "\t", check.names = F, stringsAsFactors = F)
      if (!all(c("SubjectName", "cellType") %in% colnames(sc_pheno_raw))) {
        stop("sc phenotype file must have 'SubjectName' and 'cellType' columns")
      }
      # Use first column as row names if it's not SubjectName/cellType
      if (!colnames(sc_pheno_raw)[1] %in% c("SubjectName", "cellType")) {
        rownames(sc_pheno_raw) <- sc_pheno_raw[, 1]
        sc_pheno_raw <- sc_pheno_raw[, c("SubjectName", "cellType")]
      } else {
        # Row names must be cell IDs matching sc count matrix columns
        rownames(sc_pheno_raw) <- colnames(sc.counts.matrix)
      }

      sc.meta <- data.frame(labelDescription = c("SubjectName", "cellType"),
                            row.names = c("SubjectName", "cellType"))
      sc.pdata <- new("AnnotatedDataFrame", data = sc_pheno_raw, varMetadata = sc.meta)
      sc.eset <- Biobase::ExpressionSet(assayData = sc.counts.matrix, phenoData = sc.pdata)

      # Run BisqueRNA
      cat("Running BisqueRNA::ReferenceBasedDecomposition...\n")
      res_bisque <- BisqueRNA::ReferenceBasedDecomposition(bulk.eset, sc.eset, markers = NULL, use.overlap = FALSE)

      # Save results
      dir.create(paste0(output_dir, "/deconvolution"), showWarnings = FALSE)
      write.table(res_bisque$bulk.props,
                  file = paste0(output_dir, "/deconvolution/BisqueRNA_results.txt"),
                  sep = "\t", quote = FALSE)
      qs2::qs_save(res_bisque, paste0(output_dir, "/deconvolution/BisqueRNA_results.qs2"))
      cat("BisqueRNA results saved.\n")

      # Stacked barplot
      suppressMessages(library(ggplot2, quiet = T, warn.conflicts = F))
      suppressMessages(library(RColorBrewer, quiet = T, warn.conflicts = F))
      suppressMessages(library(tidyr, quiet = T, warn.conflicts = F))
      suppressMessages(library(dplyr, quiet = T, warn.conflicts = F))

      props <- as.data.frame(res_bisque$bulk.props)
      props$CellType <- rownames(props)
      data_long <- tidyr::pivot_longer(props, cols = -CellType, names_to = "Sample", values_to = "Fraction")
      color_palette <- colorRampPalette(brewer.pal(12, "Paired"))(length(unique(data_long$CellType)))
      data_long <- data_long %>%
        mutate(label_text = if_else(Fraction > 0.02, paste0(round(Fraction * 100), "%"), ""))

      p <- ggplot(data_long, aes(x = Sample, y = Fraction, fill = CellType)) +
        geom_bar(stat = "identity", position = "stack") +
        scale_fill_manual(values = color_palette) +
        labs(title = "BisqueRNA Deconvolution: Cell Type Composition",
             x = "Sample", y = "Fraction", fill = "Cell Type") +
        geom_text(aes(label = label_text),
                  position = position_stack(vjust = 0.5), color = "black", size = 2) +
        theme_classic() +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8),
              plot.title = element_text(hjust = 0.5, face = "bold"))

      ggsave(paste0(output_dir, "/deconvolution/BisqueRNA_barplot.pdf"), p,
             device = cairo_pdf, width = 297, height = 210, units = "mm")
      cat("BisqueRNA barplot saved.\n")
    }, error = function(e) {
      cat(paste0("\nERROR in BisqueRNA deconvolution: ", e$message, "\n"))
    })
  }

  # Deal with phenotypic data/samples info:
  tryCatch({
    pheno <- read.table(paste0(path,"/reads_study_info/samples_info.txt"),head=F)
  }, error = function(e) {
    print("The sample information at /reads_study_info/samples_info.txt could not be read. Did you input corresponding groups for all samples? Did you use any uncommon naming of the samples? Please double check, exiting...")
    stop(e)
  })
           
  if(dim(pheno)[2]>2){
    pheno <- pheno[,2:3]
  }
  colnames(pheno) <- c("sample","condition")
  pheno <- pheno[gtools::mixedorder(pheno$sample),]
  # Ensure reordering based on GSM* or SRR* if present in the names of pheno:
  if (length(grep("GSM[0-9]",pheno$sample))!=0){
    idx <- pheno$sample[unlist(lapply(strsplit(pheno$sample,"_+"),function(x){any(startsWith(x,"GSM"))}))]
    pheno <- pheno[match(idx[gtools::mixedorder(unlist(lapply(strsplit(idx[unlist(lapply(strsplit(idx,"_|__"),function(x){any(startsWith(x,"GSM"))}))],"_+"),function(x){grep("^GSM",x,val=T)})))],pheno$sample),]
  }
  if (length(grep("SRR[0-9]",pheno$sample))!=0){
    idx <- pheno$sample[unlist(lapply(strsplit(pheno$sample,"_+"),function(x){any(startsWith(x,"SRR"))}))]
    pheno <- pheno[match(idx[gtools::mixedorder(unlist(lapply(strsplit(idx[unlist(lapply(strsplit(idx,"_|__"),function(x){any(startsWith(x,"SRR"))}))],"_+"),function(x){grep("^SRR",x,val=T)})))],pheno$sample),]
  } else {
    # If there are not SRR nor GSM in the names (and then likely this has not been a download from database but local analyses with raw_data), ordering is also required... (not required mixed order and so, so the printed lists are in the same order)
    pheno <- pheno[order(pheno$sample),]
    # Should be redundant because done above, but make suer to order also gene_counts if this has not been a download from database but local analyses with raw_data (and then not SRR or GSM in sample name):
    gene_counts <- gene_counts[,c(order(colnames(gene_counts)[grep("Gene_ID|Length",colnames(gene_counts),invert=T)]),grep("Gene_ID|Length",colnames(gene_counts)))]
  }

  # design_possible_full_*.txt is written row-aligned to samples_info.txt and is later consumed
  # positionally against the count columns, so both must be in the same order. `ls` (which builds
  # samples_info.txt) and R's order() can collate differently, which would silently assign the
  # wrong group to every sample, so realign by name whenever the two can be matched one-to-one:
  si <- tryCatch(read.table(paste0(path,"/reads_study_info/samples_info.txt"),head=F,stringsAsFactors=F),
                 error=function(e) NULL)
  if (!is.null(si)){
    smp <- grep("Gene_ID|Length",colnames(gene_counts),invert=T); meta <- grep("Gene_ID|Length",colnames(gene_counts))
    cn <- colnames(gene_counts)[smp]
    # The reads are named after column 1 for local runs and after column 2 for GEO/SRA downloads:
    si_id <- NULL
    for (k in intersect(c("V1","V2"),colnames(si))){
      cand <- rgse_sample_id(as.character(si[[k]]))
      if (length(cand)==length(cn) && !anyDuplicated(cand) && all(cand %in% cn)){ si_id <- cand; break }
    }
    if (is.null(si_id)){
      cat("\nNote: samples_info.txt entries could not be matched one-to-one to the count column names, so the column order set above is kept.\n")
    } else if (!identical(si_id,cn)){
      cat("\nRealigning count columns to the samples_info.txt row order that the design files follow:\n  counts:       ",
          paste(cn,collapse=", "),"\n  samples_info: ",paste(si_id,collapse=", "),"\n",sep="")
      gene_counts <- gene_counts[,c(smp[match(si_id,cn)],meta)]
      ph <- as.character(pheno$sample)
      ph_id <- si_id[match(ph, as.character(si[[if (ncol(si) > 2) "V2" else "V1"]]))]
      if (!anyNA(ph_id) && setequal(ph_id,si_id) && !anyDuplicated(ph)){
        pheno <- pheno[match(si_id,ph_id),]
      } else {
        stop("Could not realign the phenotypic data to samples_info.txt: the sample names in 'pheno' (",
             paste(ph,collapse=", "),") do not match the count columns (",
             paste(si_id,collapse=", "),"). Refusing to continue with a possibly wrong group assignment.")
      }
    }
  }

  layout <- read.table(list.files(pattern = "library_layout_info.txt", recursive = TRUE, full.names=T, path=path)[1])$V1
  # Make sure that in the case of paired studies I'm taking the correct groups:
  if (file.exists(paste0(path,"/reads_study_info/library_layout_info.txt")) & (dim(pheno)[1] > dim(gene_counts)[2]-2) & layout=="PAIRED"){
    pheno$sample <- gsub("_SRR.*","",pheno$sample)
    pheno <- unique(pheno)
    print("Readjusting pheno in this paired study...")
  }
  # Also fix the designs if required:
  for (z in list.files(pattern = "design_possible_full", recursive = TRUE, full.names=T, path=paste0(path,"/reads_study_info"))){
    if (file.exists(paste0(path,"/reads_study_info/library_layout_info.txt")) & (as.numeric(system(paste0("cat ",z," | wc -l"),intern=T)) > dim(gene_counts)[2]-2) & layout=="PAIRED"){
        tmp_condition <- read.table(z,head=F,blank.lines.skip=FALSE)$V1
        x=1:length(tmp_condition)
        tmp_condition <- tmp_condition[x%%2==1]
        write.table(tmp_condition,
              file=z,quote = F,row.names = F, col.names = F,sep = "\n")
        print("Fixing designs in this paired study...")
    }
  }

###### Batch effect correction/count adjustment if requested:
  # First check if covariable has been provided, and then that will be used with limma's removeBatchEffect() to perform an adjustment. 
  # If batch has also been provided, then it will be overwritten immediately below, as ComBat_seq is the preferred method
  batch_vector_file <- paste0(path,"/reads_study_info/batch_vector.txt")
  batch_bio_file <- paste0(path,"/reads_study_info/batch_biological_variables.txt")
  if (covariab != "none" || file.exists(batch_vector_file)){
    count_matrix <- as.matrix(gene_counts[,grep("Gene_ID|Length",colnames(gene_counts),invert=T)])
    adjust_inputs <- list(condition = pheno$condition, covs = NULL, batch = NULL, biological = NULL, batch_format = batch_format)
    if (file.exists(batch_vector_file)){
      batch <- data.table::fread(batch_vector_file,head=F,sep="*")$V1
      batch <- unlist(strsplit(batch,","))
      adjust_inputs$batch <- batch
      write.table(batch,file=batch_vector_file,quote = F,row.names = F, col.names = F,sep = "\n")
      if (!file.exists(batch_bio_file)){
        print("BATCH DONE_1")
      } else {
        biological_cov <- data.table::fread(batch_bio_file,head=F,sep="*")$V1
        if (stringr::str_count(biological_cov," ") == 0){
          group <- unlist(strsplit(biological_cov,","))
          adjust_inputs$biological <- group
          write.table(group,file=batch_bio_file,quote = F,row.names = F, col.names = F,sep = "\n"); print("BATCH DONE_2")
        } else {
          covar_mat <- matrix(rep(1,stringr::str_count(gsub(" .*","",biological_cov),",")+1))
          for (i in 1:(stringr::str_count(biological_cov," ") + 1)){
            covar_mat <- cbind(covar_mat,as.numeric(unlist(strsplit(strsplit(biological_cov," ")[[1]][i],","))))
          }
          covar_mat <- covar_mat[,-1]
          adjust_inputs$biological <- covar_mat
          write.table(covar_mat,file=batch_bio_file,quote = F,row.names = F, col.names = F,sep = "\t"); print("BATCH DONE_3")
        }
      }
    } else {
      adjust_inputs$covs <- covs_all
      cat("\nProcessing counts (log2-CPM, prior.count=2) with limma::removeBatchEffect...\nApplied the covariates and group:\n"); print(data.frame(group=pheno$condition,covs_all,check.names=FALSE))
    }
    adjusted_counts <- rgse_adjust_counts(count_matrix, adjust_inputs)
    write.table(adjusted_counts,
                file=paste0(output_dir,"/counts_adjusted.txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  }

###### Get edgeR object and normalized counts:
  suppressMessages(library(edgeR,quiet = T,warn.conflicts = F))  
  if (diff_soft == "DESeq2"){ suppressMessages(library(DESeq2,quiet = T,warn.conflicts = F)) }
  edgeR_object <- DGEList(counts=gene_counts[,grep("Gene_ID|Length",colnames(gene_counts),invert=T)],
                   group=pheno$condition,
                   genes=gene_counts[,c(grep("Gene_ID",colnames(gene_counts)),grep("Length",colnames(gene_counts)))])

  # Guard: detect and exclude samples with zero library size (e.g. from bam_custom_filter removing all reads)
  zero_lib <- edgeR_object$samples$lib.size == 0
  if (any(zero_lib)) {
    zero_names <- rownames(edgeR_object$samples)[zero_lib]
    cat("\n\n*** WARNING: The following sample(s) have ZERO library size (no mapped/counted reads) and will be excluded from the analysis:\n")
    cat(paste0("  - ", zero_names, collapse = "\n"), "\n")
    cat("This is often caused by:\n  1. bam_custom_filter removing all alignments for that sample\n  2. All reads mapping to contigs not in the annotation\n  3. Severe quality filtering\nPlease review the featureCounts log for details.\n\n")
    
    if (all(zero_lib)) {
      stop("ALL samples have zero library size. Cannot proceed with any analysis. Please check your BAM files and annotation.")
    }
    
    # Remove zero-library samples from all objects
    keep_samples <- !zero_lib
    edgeR_object <- edgeR_object[, keep_samples]
    gene_counts <- gene_counts[, c(which(keep_samples), grep("Gene_ID|Length", colnames(gene_counts)))]
    pheno <- pheno[keep_samples, , drop = FALSE]
    
    cat(sprintf("Continuing with %d sample(s): %s\n", sum(keep_samples), paste(rownames(edgeR_object$samples), collapse = ", ")))
  }

  cat("\n\nPlease note that counts have been normalized and figures have been performed using the groups and samples:\n"); print(pheno$condition)
  cat("\n\nPlease note the following samples/colnames:\n"); print(grep("Gene_ID|Length",colnames(gene_counts),invert=T,val=T))

###### Filter counts:
  filter <- function(filter="standard",data,min_group=3){
    if(startsWith(filter, "standard")){
      if(grepl(",", filter)){
        min_group <- as.numeric(strsplit(filter, ",")[[1]][2])
      }
      print(paste0("Applying standard filtering with min_group=", min_group, "..."))
      keep <- rowSums(cpm(data)>1) >= min_group
      data <- data[keep,]
      data$samples$lib.size <- colSums(data$counts)
    }
    else if(filter == "bin"){
      print("Applying bin filtering...")
      keep <- rowSums(data$counts)>0
      data <- data[keep,]
      data$samples$lib.size <- colSums(data$counts)
    }
    else if(filter == "filterbyexpr"){
      print("Applying filterByExpr by edgeR together with the grouping...")
      keep <- filterByExpr(data,group=data$samples$group)
      data <- data[keep,]
    }
    else if(grepl("^[0-9]+(\\.[0-9]+)?$", filter)){
      threshold <- as.numeric(filter)
      cat(paste0("Applying absolute threshold filtering (raw count sum >= ", threshold, " in any group)...\n"))
      group <- data$samples$group
      keep <- apply(data$counts, 1, function(row) {
        any(tapply(row, group, sum) >= threshold)
      })
      data <- data[keep, ]
      data$samples$lib.size <- colSums(data$counts)
    }
    else{
      stop("At the moment only bin/standard/filterByExpr or a numeric threshold are supported")
    }
    return(data)
  }
  cat(paste0("Chosen filter is ",filter_option,"\n"))
  cat(paste0("Number of genes before filter: ", nrow(edgeR_object)),"\n")
  edgeR_object_prefilter <- edgeR_object
  edgeR_object <- filter(filter=filter_option,edgeR_object) # Make sure of use bin to capture Cort and the lower expressed genes
  cat(paste0("Number of genes after filter: ", nrow(edgeR_object)),"\n")
  # edgeR_object_norm <- calcNormFactors(edgeR_object)
  edgeR_object_norm <- normLibSizes(edgeR_object)

  covs_global <- covs_all
  if (exists("keep_samples")) covs_global <- rgse_subset_covariates(covs_global, keep_samples)
  if(is.null(covs_global)){
    edgeR_object_norm <- estimateDisp(edgeR_object_norm, robust=TRUE)
    if (is.na(edgeR_object_norm$common.dispersion)){
      edgeR_object_norm$common.dispersion <- 0.4 ^ 2
      cat("\nEstimating Dispersion... Errors or warnings? Likely because no replicates, addressing providing a fixed value for dispersion, but do not trust comparative analyses because it's likely not accurate. Please consult the vignette for further information...\n")
    }
  } else {
    cd_global <- rgse_covariate_design(edgeR_object$samples$group, covs_global, "all samples")
    design <- cd_global$design
    if (length(cd_global$notes)) cat(paste0("\nCovariables, all samples: ", cd_global$notes, "\n"))
    if(filter_option == "filterbyexpr"){
      print("Applying filterByExpr by edgeR together with the covariables in the model...Overwriting previous application...")
      edgeR_object <- edgeR_object_prefilter
      keep <- filterByExpr(edgeR_object,design)
      edgeR_object <- edgeR_object[keep,,keep.lib.sizes=FALSE]
      edgeR_object_norm <- normLibSizes(edgeR_object)
    }
    rownames(design) <- colnames(edgeR_object_norm)
    edgeR_object_norm <- estimateDisp(edgeR_object_norm, design, robust=TRUE)
  }

  gene_counts_rpkm <- as.data.frame(rpkm(edgeR_object_norm,normalized.lib.sizes=TRUE))
  colnames(gene_counts_rpkm) <- rownames(edgeR_object_norm$samples)
  gene_counts_rpkm$Gene_ID <- canonicalise_gene_ids(rownames(gene_counts_rpkm))

  # Function for saving tpms later:
  rpkm_to_tpm <- function(rpkm) {
    col_sums <- colSums(rpkm, na.rm = TRUE)
    col_sums[!is.finite(col_sums) | col_sums == 0] <- NA_real_
    tpm <- sweep(as.matrix(rpkm), 2, col_sums, "/") * 1e6
    tpm[is.na(tpm)] <- 0
    return(as.data.frame(tpm, check.names = FALSE))
  }

###### Reorder so gene_counts columns follow the alfanumeric order, easier for the users in the written tables, although for the figures the script needs GSMXXXX-ordered:
  gene_counts_rpkm_to_write <- gene_counts_rpkm[,c(grep("Gene_ID",colnames(gene_counts_rpkm)),grep("Gene_ID",colnames(gene_counts_rpkm),invert=T))]
  gene_counts_rpkm_to_write <- gene_counts_rpkm_to_write[,c("Gene_ID",sort(colnames(gene_counts_rpkm_to_write)[-1]))]
  write.table(gene_counts_rpkm_to_write,
              file=paste0(output_dir,"/RPKM_counts_genes.txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  tpm_counts <- rpkm_to_tpm(gene_counts_rpkm_to_write[,grep("Gene_ID",colnames(gene_counts_rpkm_to_write),invert=T)]); rownames(tpm_counts) <- gene_counts_rpkm_to_write$Gene_ID
  tpm_counts_to_write <- data.frame(Gene_ID = rownames(tpm_counts), tpm_counts, check.names = FALSE)
  write.table(tpm_counts_to_write,
              file=paste0(output_dir,"/TPM_counts_genes.txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  tpm_counts_log_to_write <- data.frame(Gene_ID = rownames(tpm_counts), log2(tpm_counts+PSEUDOCOUNT), check.names = FALSE)
  write.table(tpm_counts_log_to_write,
              file=paste0(output_dir,"/TPM_counts_genes_",PSEUDO_TAG,".txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  
  # CPM calculation and writing (mirroring the RPKM pattern to avoid case-mismatch issues)
  cpm_counts <- as.data.frame(cpm(edgeR_object_norm, normalized.lib.sizes=TRUE))
  colnames(cpm_counts) <- rownames(edgeR_object_norm$samples)
  rownames(cpm_counts) <- canonicalise_gene_ids(rownames(cpm_counts))
  # Reorder rows and columns to match RPKM/TPM ordering
  cpm_counts <- cpm_counts[gene_counts_rpkm_to_write$Gene_ID,]
  cpm_counts <- cpm_counts[,sort(colnames(cpm_counts))]
  cpm_counts_to_write <- data.frame(Gene_ID = rownames(cpm_counts), cpm_counts, check.names = FALSE)
  write.table(cpm_counts_to_write,
              file=paste0(output_dir,"/CPM_counts_genes.txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  cpm_counts_log_to_write <- data.frame(Gene_ID = rownames(cpm_counts), log2(cpm_counts+PSEUDOCOUNT), check.names = FALSE)
  write.table(cpm_counts_log_to_write,
              file=paste0(output_dir,"/CPM_counts_genes_",PSEUDO_TAG,".txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  # High/medium/low categ for TPM:
  tpm_counts_categ <- tpm_counts
  for (col in colnames(tpm_counts_categ)){
    a <- Hmisc::cut2(tpm_counts_categ[,col],g=3); b <- as.character(a)
    b[b==levels(a)[1]] <- "Low"; b[b==levels(a)[2]] <- "Medium"; b[b==levels(a)[3]] <- "High"
    tpm_counts_categ[,paste0(col,"_categ")] <- b
    a <- Hmisc::cut2(tpm_counts_categ[,col],g=5); b <- as.character(a)
    b[b==levels(a)[1]] <- "Very_Low"; b[b==levels(a)[2]] <- "Low"; b[b==levels(a)[3]] <- "Medium"; b[b==levels(a)[4]] <- "High"; b[b==levels(a)[5]] <- "Very_High"
    tpm_counts_categ[,paste0(col,"_categ_2")] <- b
  }
  tpm_counts_categ_to_write <- data.frame(Gene_ID = rownames(tpm_counts_categ), tpm_counts_categ, check.names = FALSE)
  write.table(tpm_counts_categ_to_write,
              file=paste0(output_dir,"/TPM_counts_genes_categ.txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  tpm_counts_log <- log2(tpm_counts+PSEUDOCOUNT)
  tpm_counts_log_categ <- tpm_counts_log
  for (col in colnames(tpm_counts_log_categ)){
    a <- Hmisc::cut2(tpm_counts_log_categ[,col],g=3); b <- as.character(a)
    b[b==levels(a)[1]] <- "Low"; b[b==levels(a)[2]] <- "Medium"; b[b==levels(a)[3]] <- "High"
    tpm_counts_log_categ[,paste0(col,"_categ")] <- b
    a <- Hmisc::cut2(tpm_counts_log_categ[,col],g=5); b <- as.character(a)
    b[b==levels(a)[1]] <- "Very_Low"; b[b==levels(a)[2]] <- "Low"; b[b==levels(a)[3]] <- "Medium"; b[b==levels(a)[4]] <- "High"; b[b==levels(a)[5]] <- "Very_High"
    tpm_counts_log_categ[,paste0(col,"_categ_2")] <- b
  }
  tpm_counts_log_categ_to_write <- data.frame(Gene_ID = rownames(tpm_counts_log_categ), tpm_counts_log_categ, check.names = FALSE)
  write.table(tpm_counts_log_categ_to_write,
              file=paste0(output_dir,"/TPM_counts_genes_",PSEUDO_TAG,"_categ.txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  
  # High/medium/low categ for CPM:
  cpm_counts_categ <- cpm_counts
  for (col in colnames(cpm_counts)){
    a <- Hmisc::cut2(cpm_counts_categ[,col],g=3); b <- as.character(a)
    b[b==levels(a)[1]] <- "Low"; b[b==levels(a)[2]] <- "Medium"; b[b==levels(a)[3]] <- "High"
    cpm_counts_categ[,paste0(col,"_categ")] <- b
    a <- Hmisc::cut2(cpm_counts_categ[,col],g=5); b <- as.character(a)
    b[b==levels(a)[1]] <- "Very_Low"; b[b==levels(a)[2]] <- "Low"; b[b==levels(a)[3]] <- "Medium"; b[b==levels(a)[4]] <- "High"; b[b==levels(a)[5]] <- "Very_High"
    cpm_counts_categ[,paste0(col,"_categ_2")] <- b
  }
  cpm_counts_categ_to_write <- data.frame(Gene_ID = rownames(cpm_counts_categ), cpm_counts_categ, check.names = FALSE)
  write.table(cpm_counts_categ_to_write,
              file=paste0(output_dir,"/CPM_counts_genes_categ.txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  cpm_counts_log <- log2(cpm_counts+PSEUDOCOUNT)
  cpm_counts_log_categ <- cpm_counts_log
  for (col in colnames(cpm_counts_log)){
    a <- Hmisc::cut2(cpm_counts_log_categ[,col],g=3); b <- as.character(a)
    b[b==levels(a)[1]] <- "Low"; b[b==levels(a)[2]] <- "Medium"; b[b==levels(a)[3]] <- "High"
    cpm_counts_log_categ[,paste0(col,"_categ")] <- b
    a <- Hmisc::cut2(cpm_counts_log_categ[,col],g=5); b <- as.character(a)
    b[b==levels(a)[1]] <- "Very_Low"; b[b==levels(a)[2]] <- "Low"; b[b==levels(a)[3]] <- "Medium"; b[b==levels(a)[4]] <- "High"; b[b==levels(a)[5]] <- "Very_High"
    cpm_counts_log_categ[,paste0(col,"_categ_2")] <- b
  }
  cpm_counts_log_categ_to_write <- data.frame(Gene_ID = rownames(cpm_counts_log_categ), cpm_counts_log_categ, check.names = FALSE)
  write.table(cpm_counts_log_categ_to_write,
              file=paste0(output_dir,"/CPM_counts_genes_",PSEUDO_TAG,"_categ.txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  # High/medium/low categ:
  gene_counts_rpkm_to_write_categ <- gene_counts_rpkm_to_write
  for (col in colnames(gene_counts_rpkm_to_write_categ[,-1])){
    a <- Hmisc::cut2(gene_counts_rpkm_to_write_categ[,col],g=3); b <- as.character(a)
    b[b==levels(a)[1]] <- "Low"; b[b==levels(a)[2]] <- "Medium"; b[b==levels(a)[3]] <- "High"
    gene_counts_rpkm_to_write_categ[,paste0(col,"_categ")] <- b
    a <- Hmisc::cut2(gene_counts_rpkm_to_write_categ[,col],g=5); b <- as.character(a)
    b[b==levels(a)[1]] <- "Very_Low"; b[b==levels(a)[2]] <- "Low"; b[b==levels(a)[3]] <- "Medium"; b[b==levels(a)[4]] <- "High"; b[b==levels(a)[5]] <- "Very_High"
    gene_counts_rpkm_to_write_categ[,paste0(col,"_categ_2")] <- b
  }
  write.table(gene_counts_rpkm_to_write_categ,
              file=paste0(output_dir,"/RPKM_counts_genes_categ.txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  gene_counts_rpkm_log <- log2(gene_counts_rpkm_to_write[,-1]+PSEUDOCOUNT)
  gene_counts_rpkm_log$Gene_ID <- gene_counts_rpkm_to_write$Gene_ID
  gene_counts_rpkm_log <- gene_counts_rpkm_log[,c(length(colnames(gene_counts_rpkm_log)),grep("Gene_ID",colnames(gene_counts_rpkm_log),invert=T))]
  write.table(gene_counts_rpkm_log,
              file=paste0(output_dir,"/RPKM_counts_genes_",PSEUDO_TAG,".txt"),quote = F,row.names = F, col.names = T,sep = "\t")
  gene_counts_rpkm_log_categ <- gene_counts_rpkm_log
  for (col in colnames(gene_counts_rpkm_log_categ[,-1])){
    a <- Hmisc::cut2(gene_counts_rpkm_log_categ[,col],g=3); b <- as.character(a)
    b[b==levels(a)[1]] <- "Low"; b[b==levels(a)[2]] <- "Medium"; b[b==levels(a)[3]] <- "High"
    gene_counts_rpkm_log_categ[,paste0(col,"_categ")] <- b
    a <- Hmisc::cut2(gene_counts_rpkm_log_categ[,col],g=5); b <- as.character(a)
    b[b==levels(a)[1]] <- "Very_Low"; b[b==levels(a)[2]] <- "Low"; b[b==levels(a)[3]] <- "Medium"; b[b==levels(a)[4]] <- "High"; b[b==levels(a)[5]] <- "Very_High"
    gene_counts_rpkm_log_categ[,paste0(col,"_categ_2")] <- b
  }
  write.table(gene_counts_rpkm_log_categ,
              file=paste0(output_dir,"/RPKM_counts_genes_",PSEUDO_TAG,"_categ.txt"),quote = F,row.names = F, col.names = T,sep = "\t")

  
###### Similar to above, obtain RPKM counts but from the adjusted counts instead of the raw counts (ComBat-Seq, edgeR...)
  if (exists("adjusted_counts")){
    edgeR_object_adjusted <- DGEList(counts=adjusted_counts,
                                   group=pheno$condition,
                                   genes=gene_counts[,c(grep("Gene_ID",colnames(gene_counts)),grep("Length",colnames(gene_counts)))])
    cat(paste0("Counts adjustment... Number of genes before filter: ", nrow(edgeR_object_adjusted)),"\n")
    edgeR_object_prefilter_adjusted <- edgeR_object_adjusted
    edgeR_object_adjusted <- filter(filter=filter_option,edgeR_object_adjusted) # Make sure of use bin to capture Cort and the lower expressed genes
    cat(paste0("Counts adjustment... Number of genes after filter: ", nrow(edgeR_object_adjusted)),"\n")
    #edgeR_object_norm_adjusted <- calcNormFactors(edgeR_object_adjusted)
    #edgeR_object_norm_adjusted <- estimateCommonDisp(edgeR_object_norm_adjusted, robust=TRUE)
    edgeR_object_norm_adjusted <- normLibSizes(edgeR_object_adjusted)
    edgeR_object_norm_adjusted <- estimateDisp(edgeR_object_norm_adjusted, robust=TRUE)
    if (is.na(edgeR_object_norm_adjusted$common.dispersion)){
      edgeR_object_norm_adjusted$common.dispersion <- 0.4 ^ 2
      # https://www.bioconductor.org/packages/devel/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf
      cat("Estimating Dispersion... Errors or warnings? Likely because no replicates, addressing providing a fixed value for dispersion, but do not trust comparative analyses because it's likely not accurate...")
    }
    #edgeR_object_norm_adjusted <- estimateTagwiseDisp(edgeR_object_norm_adjusted)
    gene_counts_rpkm_adjusted <- as.data.frame(rpkm(edgeR_object_norm_adjusted,normalized.lib.sizes=TRUE))
    colnames(gene_counts_rpkm_adjusted) <- rownames(edgeR_object_norm_adjusted$samples)
    gene_counts_rpkm_adjusted$Gene_ID <- canonicalise_gene_ids(rownames(gene_counts_rpkm_adjusted))

    gene_counts_rpkm_adjusted_to_write <- gene_counts_rpkm_adjusted[,c(grep("Gene_ID",colnames(gene_counts_rpkm_adjusted)),grep("Gene_ID",colnames(gene_counts_rpkm_adjusted),invert=T))]
    gene_counts_rpkm_adjusted_to_write <- gene_counts_rpkm_adjusted_to_write[,c("Gene_ID",sort(colnames(gene_counts_rpkm_adjusted_to_write)[-1]))]
    write.table(gene_counts_rpkm_adjusted_to_write,
          file=paste0(output_dir,"/RPKM_counts_adjusted_genes.txt"),quote = F,row.names = F, col.names = T,sep = "\t")
    gene_counts_rpkm_adjusted_log <- log2(gene_counts_rpkm_adjusted_to_write[,grep("Gene_ID",colnames(gene_counts_rpkm_adjusted_to_write),invert=T)] + PSEUDOCOUNT)
    gene_counts_rpkm_adjusted_log <- cbind(gene_counts_rpkm_adjusted_to_write$Gene_ID,gene_counts_rpkm_adjusted_log)
    colnames(gene_counts_rpkm_adjusted_log)[1] <- "Gene_ID"
    write.table(gene_counts_rpkm_adjusted_log,
          file=paste0(output_dir,"/RPKM_counts_adjusted_genes_",PSEUDO_TAG,".txt"),quote = F,row.names = F, col.names = T,sep = "\t")
    tpm_counts <- rpkm_to_tpm(gene_counts_rpkm_adjusted_to_write[,grep("Gene_ID",colnames(gene_counts_rpkm_adjusted_to_write),invert=T)]); rownames(tpm_counts) <- gene_counts_rpkm_adjusted_to_write$Gene_ID
    write.table(tpm_counts,
                file=paste0(output_dir,"/TPM_counts_adjusted_genes.txt"),quote = F,row.names = T, col.names = NA,sep = "\t")
    write.table(log2(tpm_counts+PSEUDOCOUNT),
                file=paste0(output_dir,"/TPM_counts_adjusted_genes_",PSEUDO_TAG,".txt"),quote = F,row.names = T, col.names = NA,sep = "\t")
    
    # CPM calculation and writing for adjusted counts
    cpm_counts_adjusted <- as.data.frame(cpm(edgeR_object_norm_adjusted, normalized.lib.sizes=TRUE))
    colnames(cpm_counts_adjusted) <- rownames(edgeR_object_norm_adjusted$samples)
    rownames(cpm_counts_adjusted) <- canonicalise_gene_ids(rownames(cpm_counts_adjusted))
    cpm_counts_adjusted <- cpm_counts_adjusted[gene_counts_rpkm_adjusted_to_write$Gene_ID,]
    cpm_counts_adjusted <- cpm_counts_adjusted[,sort(colnames(cpm_counts_adjusted))]
    write.table(cpm_counts_adjusted,
                file=paste0(output_dir,"/CPM_counts_adjusted_genes.txt"),quote = F,row.names = T, col.names = NA,sep = "\t")
    write.table(log2(cpm_counts_adjusted+PSEUDOCOUNT),
                file=paste0(output_dir,"/CPM_counts_adjusted_genes_",PSEUDO_TAG,".txt"),quote = F,row.names = T, col.names = NA,sep = "\t")
  }
  cat(paste0("\nCounts written. Current date: ",date(),"\n"))

###### Figure of the expr of certain genes of interest:
  ## Introduce in the violin plot statistics, loop through the different designs to get different coloring and grouping... etc
  dir.create(paste0(output_dir,""),showWarnings = FALSE)
  dir.create(paste0(output_dir,"/QC_and_others"),showWarnings = FALSE)
  dir.create(paste0(output_dir,"/violin"),showWarnings = FALSE)
  write.table(c(paste0("PLEASE NOTE:","This folder contains barplots and violin plots for the expression of the genes of interest: ",genes," required. In the filenames the statistical tests attempted are shown. If any of the violin plots do not display the expected statistics based on the title, it's because the test wasn't possible due to the data distribution or similar reasons, and therefore it's not the most suitable. Please rerun if needed providing genes of interest or use external Shiny apps or genome browsers")),
        file=paste0(output_dir,"/violin/readme.txt"),quote = F,row.names = F, col.names = F,sep = "\n")
  if (!exists("adjusted_counts")){
    gene_counts_rpkm_to_plot <- gene_counts_rpkm
  } else {
    gene_counts_rpkm_to_plot <- gene_counts_rpkm_adjusted
  }

  plot_design_files <- rgse_design_files(paste0(path,"/reads_study_info"), verbose = FALSE)
  for (i in unlist(strsplit(genes,","))){
    for (z in plot_design_files){
      if (length(unique(read.table(z,head=F,blank.lines.skip=T)$V1)) == 1){
        next
      }
      system(paste0("sed -i -e 's/[^a-zA-Z0-9]/_/g' -e '/^$/s//_/' ",z))
      cat("\n\nPerforming figures for "); print(i); cat("\n\nDesign:"); print(z); print(read.table(z)$V1) # Deal with the designs, also dealing with special characters
      if (i %in% gene_counts_rpkm_to_plot$Gene_ID){
        plot_samples <- grep("Gene_ID", colnames(gene_counts_rpkm_to_plot), invert = TRUE, value = TRUE)
        cond_all <- read.table(z, head = F, blank.lines.skip = FALSE)$V1
        if (length(cond_all) != length(plot_samples) && exists("keep_samples") && length(cond_all) == length(keep_samples)) cond_all <- cond_all[keep_samples]
        if (length(cond_all) != length(plot_samples)) {
          cat(paste0("\nSkipping the plots of ", i, " for ", basename(z), ": ", length(cond_all), " conditions for ", length(plot_samples), " samples\n"))
          next
        }
        names(cond_all) <- plot_samples
      ### If the user has requested to analyze only some of the samples/column based on the GSMXXXXX, filter and restrict here.
      if (file.exists(paste0(path,"/reads_study_info/gsm_manual_filter.txt"))){
          gsm_manual_filter <- data.table::fread(paste0(path,"/reads_study_info/gsm_manual_filter.txt"),head=F,sep="*")$V1
          idxs_gsm_manual <- which(vapply(strsplit(plot_samples, "_"), function(x) any(x %in% unlist(strsplit(gsm_manual_filter, ","))), logical(1)))
          plot_samples <- plot_samples[idxs_gsm_manual]
        if (length(unique(cond_all[plot_samples])) == 1){
          next
        }
      }
        plot_samples <- plot_samples[gtools::mixedorder(plot_samples)]
        a <- gene_counts_rpkm_to_plot[gene_counts_rpkm_to_plot$Gene_ID == i, plot_samples, drop = FALSE]
        df <- data.frame(sample = plot_samples,
                         expr_RPKM = as.numeric(unlist(a[1, ])),
                         condition = unname(cond_all[plot_samples]))
      print("Please double check that the order betwen the columns is correct and association between conditions and samples in the rows is correct:"); print(df)
        df[[expr_col]] <- round(log2(df$expr_RPKM + PSEUDOCOUNT),2)
        lab_title <- tryCatch({
                  tmp_lab_title <- data.table::fread(list.files(pattern = "series_matrix.txt.gz$", recursive = TRUE, full.names=T, path=path)[1],fill=T)
                  lab_title <- paste(tmp_lab_title$V2[grep("Series_geo_accession",tmp_lab_title$V1)],tmp_lab_title$V2[grep("Series_title",tmp_lab_title$V1)],sep=": ")
                 }, error=function(e){
                  lab_title <- read.table(list.files(pattern = "study_title.txt$", recursive = TRUE, full.names=T, path=path)[1])$V1
                 })
        print(paste0("Title of the project is ", lab_title))
        # Shorten the x-axis labels, dropping only whole "_"-delimited tokens: the previous
        # unanchored pattern also ate the "_t" inside names such as YP0_1_treated.
        df$sample <- gsub("_(t|Rep|seq|KO|WT)(?=_|$)","",as.character(df$sample),perl=TRUE)
        suppressMessages(library(ggpubr,quiet = T,warn.conflicts = F))
        suppressMessages(library(plotly,quiet = T,warn.conflicts = F))
        suppressMessages(library(dplyr,quiet = T,warn.conflicts = F))
        p <- ggbarplot(df, x = "sample", y = expr_col, color = "condition",
          add = "mean_se", label=T,lab.vjust = 4,
          position = ggplot2::position_dodge()) +
          theme_classic() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=9)) +
        labs(x="",color="Condition", title=paste0(lab_title,"// GENE SHOWN: ", i))
        ggsave(p, filename = paste0(output_dir,"/violin/",i,"_barplot_",gsub(".txt","",basename(z)),".pdf"),width=15, height=15)
        suppressWarnings(htmlwidgets::saveWidget(widget = ggplotly(p),file = paste0(output_dir,"/violin/",i,"_barplot_",gsub(".txt","",basename(z)),".html"),selfcontained = TRUE))

        df2 <- reshape2::melt(df)
        df2 <- unique(df2[df2$variable==expr_col,c("condition","value","sample")])        
        df2 <- df2 %>%
          add_count(condition, name = "condition_n")
          df2$sample2 <- as.numeric(1:dim(df2)[1])
        list_combinations <- strsplit(unique(unlist(lapply(strsplit(apply(expand.grid(unique(df2$condition), unique(df2$condition)),1,function(x){paste(x,collapse="*****")}),"*****",fixed=T),function(x){if (x[1] != x[2]){paste(sort(x),collapse="*****")}}))),"*****",fixed=T) # Used ***** only to make sure is a separator that's not going to be used in the conditions name
        df2$i <- 1
        labs_total <- aggregate(i~condition,df2,sum)
        labs_total$value <- NA
        labs_total$i <- paste0("Total points: ",labs_total$i)
        p <- ggplot(df2, aes(x=condition, y=value,color=condition,label = sample2)) +
        geom_violin(trim=T) +
        geom_boxplot(width=0.1) +
        geom_jitter(shape=16, position=position_jitter(0.2,seed = 1)) +
        ggrepel::geom_label_repel(position = position_jitter(0.2,seed = 1)) +
        geom_point(data = dplyr::filter(df2, condition_n == 1)) +
        geom_text(data=labs_total,aes(x=condition,y= max(df2$value) + 0.1,label=i)) +
        theme_classic() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=9)) +
        labs(x="",y=expr_col,color="Condition", title=paste0(lab_title,"// GENE SHOWN: ", i))
        ggsave(p, filename = paste0(output_dir,"/violin/",i,"_violin_",gsub(".txt","",basename(z)),".pdf"),width=15, height=15)
        suppressWarnings(htmlwidgets::saveWidget(widget = ggplotly(p),file = paste0(output_dir,"/violin/",i,"_violin_",gsub(".txt","",basename(z)),".html"),selfcontained = TRUE))
        write.table(paste0("Samples_numbering:\n",paste0("Number_",1:length(df2$sample),": ",df2$sample,collapse="\n")),
                    file=paste0(output_dir,"/violin/label_samples.txt"),quote = F,row.names = F, col.names = F,sep = "\n")

        p <- ggplot(df2, aes(x=condition, y=value,color=condition,label = sample2)) +
        geom_violin(trim=T) +
        # geom_signif(comparisons = list(unique(df2$condition)),
        #             map_signif_level=T, color="black",linetype="dashed",text=2.5) +
        stat_compare_means(method = "t.test", comparisons = list_combinations) + # Add pairwise comparisons p-value
        # stat_compare_means(method = "t.test", label.y = 10) + # Add global p-value
        geom_boxplot(width=0.1) +
        geom_jitter(shape=16, position=position_jitter(0.2,seed = 1)) +
        ggrepel::geom_label_repel(position = position_jitter(0.2,seed = 1)) +
        geom_point(data = dplyr::filter(df2, condition_n == 1)) +
        theme_classic() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=9)) +
        labs(x="",y=expr_col,color="Condition", title=paste0(lab_title,"// GENE SHOWN: ", i))
        ggsave(p, filename = paste0(output_dir,"/violin/",i,"_violin_ttest_",gsub(".txt","",basename(z)),".pdf"),width=15, height=15)
        suppressWarnings(htmlwidgets::saveWidget(widget = ggplotly(p),file = paste0(output_dir,"/violin/",i,"_violin_ttest_",gsub(".txt","",basename(z)),".html"),selfcontained = TRUE))
        p <- ggplot(df2, aes(x=condition, y=value,color=condition,label = sample2)) +
        geom_violin(trim=T) +
        # geom_signif(comparisons = list(unique(df2$condition)),
        #             map_signif_level=T, color="black",linetype="dashed",text=2.5) +
        stat_compare_means(method = "wilcox.test",comparisons = list_combinations) + # Add pairwise comparisons p-value
        # stat_compare_means(method = "wilcox.test",label.y = 10) + # Add global p-value
        geom_boxplot(width=0.1) +
        geom_jitter(shape=16, position=position_jitter(0.2,seed = 1)) +
        ggrepel::geom_label_repel(position = position_jitter(0.2,seed = 1)) +
        geom_point(data = dplyr::filter(df2, condition_n == 1)) +
        theme_classic() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=9)) +
        labs(x="",y=expr_col,color="Condition", title=paste0(lab_title,"// GENE SHOWN: ", i))
        ggsave(p, filename = paste0(output_dir,"/violin/",i,"_violin_wilcoxtest_",gsub(".txt","",basename(z)),".pdf"),width=15, height=15)
        suppressWarnings(htmlwidgets::saveWidget(widget = ggplotly(p),file = paste0(output_dir,"/violin/",i,"_violin_wilcoxtest_",gsub(".txt","",basename(z)),".html"),selfcontained = TRUE))
        p <- ggplot(df2, aes(x=condition, y=value,color=condition,label = sample2)) +
        geom_violin(trim=T) +
        # geom_signif(comparisons = list(unique(df2$condition)),
        #             map_signif_level=T, color="black",linetype="dashed",text=2.5) +
        stat_compare_means(method = "kruskal.test",comparisons = list_combinations) + # Add pairwise comparisons p-value
        # stat_compare_means(method = "kruskal.test",label.y = 10) + # Add global p-value
        geom_boxplot(width=0.1) +
        geom_jitter(shape=16, position=position_jitter(0.2,seed = 1)) +
        ggrepel::geom_label_repel(position = position_jitter(0.2,seed = 1)) +
        geom_point(data = dplyr::filter(df2, condition_n == 1)) +
        theme_classic() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=9)) +
        labs(x="",y=expr_col,color="Condition", title=paste0(lab_title,"// GENE SHOWN: ", i))
        ggsave(p, filename = paste0(output_dir,"/violin/",i,"_violin_kruskaltest_",gsub(".txt","",basename(z)),".pdf"),width=15, height=15)
        suppressWarnings(htmlwidgets::saveWidget(widget = ggplotly(p),file = paste0(output_dir,"/violin/",i,"_violin_kruskaltest_",gsub(".txt","",basename(z)),".html"),selfcontained = TRUE))
        p <- ggplot(df2, aes(x=condition, y=value,color=condition,label = sample2)) +
        geom_violin(trim=T) +
        # geom_signif(comparisons = list(unique(df2$condition)),
        #             map_signif_level=T, color="black",linetype="dashed",text=2.5) +
        stat_compare_means(method = "anova",comparisons = list_combinations) + # Add pairwise comparisons p-value
        # stat_compare_means(method = "anova",label.y = 10) + # Add global p-value
        geom_boxplot(width=0.1) +
        geom_jitter(shape=16, position=position_jitter(0.2,seed = 1)) +
        ggrepel::geom_label_repel(position = position_jitter(0.2,seed = 1)) +
        geom_point(data = dplyr::filter(df2, condition_n == 1)) +
        theme_classic() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=9)) +
        labs(x="",y=expr_col,color="Condition", title=paste0(lab_title,"// GENE SHOWN: ", i))
        ggsave(p, filename = paste0(output_dir,"/violin/",i,"_violin_anova_",gsub(".txt","",basename(z)),".pdf"),width=15, height=15)
        suppressWarnings(htmlwidgets::saveWidget(widget = ggplotly(p),file = paste0(output_dir,"/violin/",i,"_violin_anova_",gsub(".txt","",basename(z)),".html"),selfcontained = TRUE))  
  }
  }
  }

  cat("\n\nGene ids provided to perform plots:");print(genes);print(paste0("Current date: ",date()))


###### Attempt of Differential Gene Expression Analyses... modified from Bioinfo Unit to use here:
  suppressMessages(library(edgeR,quiet = T,warn.conflicts = F))
  suppressMessages(library(ggplot2,quiet = T,warn.conflicts = F))
  suppressMessages(library(plotly,quiet = T,warn.conflicts = F))
  suppressMessages(library(ggrepel,quiet = T,warn.conflicts = F))
  Volcano<-function(data,file,main){
    options(ggrepel.max.overlaps = Inf)
    data<-data$table
    data$Gene<-rownames(data)
    data$threshold<-"nDEG"
    data[data$FDR <= 0.05,"threshold"]<-"DEG"
    #
    #data[data$FDR==0,"adj.P.Val"]<-1e-318
    #
    data$FDR[data$FDR==0] <- 1e-318

    ##Los 10 con mejor FC
    colnames(data)[grep("logFC",colnames(data))] <- "logFC"
    real_DE<-data[data$FDR<=0.05,]
    selected_FC<-head(real_DE[order(abs(real_DE$logFC),decreasing = T),], 20)
    if(nrow(real_DE) > 0) {
      max_value=max(abs(real_DE$logFC), na.rm=TRUE)
    } else {
      max_value=max(abs(data$logFC), na.rm=TRUE)
    }
    p <- ggplot(data=data, aes(x=logFC, y=-log10(FDR), colour=threshold)) + coord_cartesian(xlim = c(-max_value, max_value )) +
      geom_point(alpha=0.4, size=1.75) +
      xlab("log2 fold change") + ylab("-log10 adj.P.Val") +
      geom_text_repel(data=selected_FC, aes(label=Gene),colour="black",size=3) + ggtitle(main) + theme(plot.title = element_text(hjust = 0.5)) #adding text for the top1 20 genes  
    ggsave(p, filename = file,width=15, height=15)
    suppressWarnings(htmlwidgets::saveWidget(widget = ggplotly(p),file = gsub("pdf","html",file),selfcontained = TRUE))

    # EnhancedVolcano version
    tryCatch({
      suppressMessages(library(EnhancedVolcano, quiet = TRUE, warn.conflicts = FALSE))
      enhanced_file <- gsub("\\.pdf$", "_enhanced.pdf", file)
      suppressWarnings({
        ev <- EnhancedVolcano(data,
          lab = data$Gene,
          x = 'logFC',
          y = 'FDR',
          title = main,
          subtitle = 'EnhancedVolcano',
          pCutoff = 0.05,
          FCcutoff = 1,
          pointSize = 2.0,
          labSize = 3.0)
      })
      ggsave(ev, filename = enhanced_file, width = 12, height = 10)
    }, error = function(e) {
      warning(paste0("EnhancedVolcano plot could not be generated: ", e$message))
    })
  }

  ## Create targets:
    x <- edgeR_object
    if (targets_file!="no"){
        print(paste0("Reading targets in ",targets_file))
        targets <- read.table(file = targets_file,header = F,stringsAsFactors=F)      
    } else {
        print("Reading targets in /reads_study_info/samples_info.txt")
        targets <- read.table(file = paste0(path,"/reads_study_info/samples_info.txt"),header = F,stringsAsFactors=F)        
    }
    if (ncol(targets) < 3) stop("samples_info.txt has ", ncol(targets), " columns, so the per-sample condition (third column) is missing and no experimental design reached the differential expression step. Check reads_study_info/design_possible_full*.txt, or provide the design with -D (local) or -d yes (GEO).")
    colnames(targets) <- c("Filename","Name","Type")
    # Kept verbatim: Filename is only used for the GSM/SRR reordering below (unaffected by any
    # token trimming) before being overwritten by Name, and the trimming that used to happen here
    # was unanchored, so it truncated any sample name containing "_t", "_seq", "_KO" or "_WT".
    targets$Filename <- as.character(targets$Filename)
    # Again, reorder based on GSM/SRR, if any:
    if (length(grep("_GSM[0-9]",targets$Filename))!=0){
      idx <- targets$Filename[unlist(lapply(strsplit(targets$Filename,"_+"),function(x){any(startsWith(x,"GSM"))}))]
      targets <- targets[match(idx[gtools::mixedorder(unlist(lapply(strsplit(idx[unlist(lapply(strsplit(idx,"_|__"),function(x){any(startsWith(x,"GSM"))}))],"_+"),function(x){grep("^GSM",x,val=T)})))],targets$Filename),]
    }
    if (length(grep("SRR[0-9]",targets$Filename))!=0){
      idx <- targets$Filename[unlist(lapply(strsplit(targets$Filename,"_+"),function(x){any(startsWith(x,"SRR"))}))]
      targets <- targets[match(idx[gtools::mixedorder(unlist(lapply(strsplit(idx[unlist(lapply(strsplit(idx,"_|__"),function(x){any(startsWith(x,"SRR"))}))],"_+"),function(x){grep("^SRR",x,val=T)})))],targets$Filename),]
    }    
    bakktarget <- targets
    targets$Name <- gsub("_SRR.*","",targets$Name); targets$Filename <- targets$Name; targets <- unique(targets); targets$Name <- 1:length(targets$Name)

    ### Checking that the automatic ordering, which may be quite messy, has worked...
    cat("\n\n\nPLEASE double check that all the following is showing the correct order after automatically extracting and ordering data from the counts, pheno/targets data... This is CRUCIAL and an incorrect automatic ordering could INVALIDATE ALL RESULTS. If anything does not look like it should, please ask for support...\n")
    cat("The names containing numbers can be used to interpret the plots...\n")
    print(colnames(gene_counts)[grep("Gene_ID|Length",colnames(gene_counts),invert=T)])
    cat("\n\n"); print(pheno, row.names=F)
    cat("\n\n"); print(bakktarget, row.names=F)
    cat("\n\n"); print(targets, row.names=F)
    cat("\n\n\n")

    if (exists("gsm_manual_filter")){
        idxs_gsm_manual_3 <- which(unlist(lapply(strsplit(targets$Name,"_"),function(x){any(x %in% unlist(strsplit(gsm_manual_filter,",")))})))    
        targets <- targets[idxs_gsm_manual_3,]
    }

    write.table(as.data.frame(targets),file=paste0(output_dir,"/QC_and_others/targets_info_file.txt"),quote = F,row.names = F, col.names = T,sep = "\t")

  ## Proceed with DGE analyses:
    print("Attempting differential gene expression analyses between the conditions:")
    dir.create(paste0(output_dir,"/DGE"),showWarnings=F)
    files_designs <- rgse_design_files(paste0(path,"/reads_study_info"))
    seen_design_keys <- character(0)
    designs_analysed <- character(0); designs_one_group <- character(0); comps_requested <- character(0); comps_run <- character(0)
    fixed_bcv_spec <- rgse_fixed_bcv_spec()
    fixed_bcv_seen <- character(0)
    write_de_method <- function(comp_id, contrast, method, samples_txt, bcv) {
      f <- paste0(output_dir, "/DGE/de_methods.txt")
      if (!file.exists(f)) writeLines("Comparison\tContrast\tMethod\tFilter\tSamples\tBCV", f)
      write(paste(comp_id, contrast, method, filter_option, samples_txt, rgse_bcv_txt(bcv), sep = "\t"), file = f, append = TRUE)
    }
    batch_vector_file <- paste0(path,"/reads_study_info/batch_vector.txt")
    for (n in 1:length(files_designs)){
      z <- files_designs[n]
      
      if (length(unique(read.table(z,head=F,blank.lines.skip=T)$V1)) == 1){
         next
      }
      if (exists("gsm_manual_filter")){
        if (length(unique(read.table(z,head=F,blank.lines.skip=FALSE)$V1[idxs_gsm_manual])) == 1){
          next
        } else {
          condition <- read.table(z,head=F,blank.lines.skip=FALSE)$V1[idxs_gsm_manual]
        }
      } else {
        condition <- read.table(z,head=F,blank.lines.skip=FALSE)$V1
      }
      if (exists("keep_samples")) {
        condition <- condition[keep_samples]
      }
      de_count_cols <- grep("Gene_ID|Length", colnames(gene_counts), invert = TRUE, value = TRUE)
      de_keep <- rep(TRUE, length(de_count_cols))
      if (pattern_to_remove != "none") {
        de_keep <- !grepl(pattern_to_remove, de_count_cols)
        if (any(!de_keep)) cat(paste0("\nExcluded from the differential expression analyses (still used for the batch correction and the adjusted counts): ", paste(de_count_cols[!de_keep], collapse = ", "), "\n"))
        condition <- condition[de_keep]
      }
      if (length(unique(condition)) < 2) {
        cat(paste0("\nDesign ", basename(z), " skipped: the samples left for the differential expression analyses are all in one group (", paste(unique(condition), collapse = ", "), ")\n"))
        designs_one_group <- c(designs_one_group, basename(z))
        next
      }
      if (restrict_comparisons == "no" && rgse_design_key(condition) %in% seen_design_keys) {
        cat(paste0("\nDesign ", basename(z), " groups the analysed samples exactly like an earlier design, so it is not analysed again\n"))
        next
      }
      seen_design_keys <- c(seen_design_keys, rgse_design_key(condition))

      covs_de <- covs_all
      if (exists("keep_samples")) covs_de <- rgse_subset_covariates(covs_de, keep_samples)
      covs_de <- rgse_subset_covariates(covs_de, de_keep)
      if (is.null(covs_de) && file.exists(batch_vector_file)) {
        batch_all <- unlist(strsplit(data.table::fread(batch_vector_file, head=F, sep="*")$V1, ","))
        batch_de <- batch_all
        if (exists("keep_samples") && length(batch_de) == length(keep_samples)) batch_de <- batch_de[keep_samples]
        if (length(batch_de) == length(de_keep)) batch_de <- batch_de[de_keep]
        if (length(batch_de) == length(condition) && length(unique(batch_de)) > 1) {
          batch_design <- model.matrix(~0 + factor(condition) + factor(batch_de))
          if (qr(batch_design)$rank == ncol(batch_design)) {
            covs_de <- data.frame(Batch = factor(batch_de))
            cat(paste0("\nNo covariable given: the batch vector (", paste(unique(batch_de), collapse = ", "), ") is used as a factor covariate of the differential expression model for ", basename(z), "\n"))
          } else {
            cat(paste0("\nThe batch vector is confounded with the condition in ", basename(z), ", so it is not used in the differential expression model\n"))
          }
        }
      }

      edgeR_object_tmp <- DGEList(counts=gene_counts[,de_count_cols[de_keep]],
                               		group=condition,
                               		genes=gene_counts[,c(grep("Gene_ID",colnames(gene_counts)),grep("Length",colnames(gene_counts)))])
      edgeR_object_tmp <- filter(filter=filter_option,edgeR_object_tmp)
      edgeR_object_norm_temp <- normLibSizes(edgeR_object_tmp)
      cd_de <- rgse_covariate_design(edgeR_object_tmp$samples$group, covs_de, basename(z))
      if (length(cd_de$notes)) cat(paste0("\nCovariables, ", basename(z), ": ", cd_de$notes, "\n"))
      covs_de <- cd_de$covs
      design <- cd_de$design
      rownames(design) <- colnames(edgeR_object_norm_temp)
      if(is.null(covs_de)){
          edgeR_object_norm_temp <- estimateDisp(edgeR_object_norm_temp, robust=TRUE)
          if (is.na(edgeR_object_norm_temp$common.dispersion)){
            edgeR_object_norm_temp$common.dispersion <- 0.4 ^ 2
            cat("\nEstimating Dispersion... Errors or warnings? Likely because no replicates, addressing providing a fixed value for dispersion, but do not trust comparative analyses because it's likely not accurate. Please consult the vignette for further information...\n")
          }
      } else {
          cat(paste0("\nCovariables in the differential expression model for ", basename(z), ":\n")); print(data.frame(sample=colnames(edgeR_object_norm_temp), condition=condition, covs_de, check.names=FALSE), row.names=FALSE)
          edgeR_object_norm_temp <- estimateDisp(edgeR_object_norm_temp, design, robust=TRUE)
      }

      edgeR_object_norm_temp_to_process <- edgeR_object_norm_temp

      # Process each combination
      list_combinations <- strsplit(unique(unlist(lapply(strsplit(apply(expand.grid(unique(condition), unique(condition)),1,function(x){paste(x,collapse="*****")}),"*****",fixed=T),function(x){if (x[1] != x[2]){paste(sort(x),collapse="*****")}}))),"*****",fixed=T)
      list_combinations <- lapply(list_combinations,function(x){if (sum(!startsWith(x,"__"))==2){paste0("__",x)} else {x}})
      cat("\nThese are the combinations that will be analyzed in differential gene expression analyses, if you want to restrict or change these, please use the argument -Dec or -pR\n")
      if (restrict_comparisons!="no"){
        cat("You have manually provided a list of explicit comparisons. Reading the comma-separated list with the ordered comparisons that you want to perform...\n")
        cat("Separator detected: 'vs' or '//' between the two conditions in each comparison.\n")
        cat("The ORDER matters: the FIRST element is the numerator, so positive log2FC = higher expression in the first element.\n")
        # Support both 'vs' and '//' as separators
        individual_comparisons <- unlist(strsplit(restrict_comparisons, ","))
        list_combinations <- lapply(individual_comparisons, function(x) {
          if (grepl("//", x, fixed = TRUE)) {
            paste0("__",unlist(strsplit(x, "//", fixed = TRUE)))
          } else if (grepl("vs", x, fixed = TRUE)) {
            paste0("__",unlist(strsplit(x, "vs", fixed = TRUE)))
          } else {
            warning(paste0("Could not parse comparison: '", x, "'. Expected format: 'AvsB' or 'A//B'. Skipping..."))
            return(NULL)
          }
        })
        list_combinations <- list_combinations[!sapply(list_combinations, is.null)]
        cat("These are the explicit comparisons requested:\n")
        for (j in seq_along(list_combinations)) {
          cat(gsub("__","",paste0("  Comparison ", j, ": ", list_combinations[[j]][1],
                     " vs ", list_combinations[[j]][2],
                     "  (positive log2FC = higher in ", list_combinations[[j]][1],
                     ")\n")))
        }
      }
      if (pattern_to_remove!="none"){
        list_combinations <- list_combinations[grep(pattern_to_remove,list_combinations,invert=T)]
      }
      if (restrict_comparisons != "no" && length(list_combinations) > 0) {
        design_levels <- unique(as.character(condition))
        if (!any(startsWith(design_levels, "__"))) design_levels <- paste0("__", design_levels)
        comp_txt <- vapply(list_combinations, function(x) paste(sub("^__", "", x), collapse = " vs "), character(1))
        in_design <- vapply(list_combinations, function(x) all(x %in% design_levels), logical(1))
        to_run <- in_design & !(comp_txt %in% comps_run)
        comps_requested <- unique(c(comps_requested, comp_txt))
        if (!any(in_design)) {
          cat(paste0("\nDesign ", basename(z), " skipped: its groups (", paste(sub("^__", "", design_levels), collapse = ", "), ") do not include both conditions of any requested comparison\n"))
          next
        }
        if (!any(to_run)) {
          cat(paste0("\nDesign ", basename(z), " skipped: the requested comparisons it includes were already run with an earlier design\n"))
          next
        }
        if (any(!in_design)) cat(paste0("\nNot compared with design ", basename(z), ", whose groups are ", paste(sub("^__", "", design_levels), collapse = ", "), ": ", paste(comp_txt[!in_design], collapse = ", "), "\n"))
        comps_run <- unique(c(comps_run, comp_txt[to_run]))
        list_combinations <- list_combinations[to_run]
      }
      if (length(list_combinations) == 0) {
        cat(paste0("\nDesign ", basename(z), " skipped: no comparison to run with it\n"))
        next
      }
      designs_analysed <- c(designs_analysed, basename(z))
      existing <- length(list.files(path=paste0(output_dir,"/DGE/"),pattern="^DGE_analysis_comp[0-9]+\\.qs2$"))
      print(list_combinations)
    for (i in 1:length(list_combinations)){
      # print(i)    
      # This if should be updated and probably moved above if the filter is to be used properly
      if (exists("gsm_manual_filter")){
        idxs_gsm_manual_2 <- which(unlist(lapply(strsplit(colnames(gene_counts),"_"),function(x){any(x %in% unlist(strsplit(gsm_manual_filter,",")))})))
        idxs_gsm_manual_2_2 <- which(unlist(lapply(strsplit(pheno$sample,"_"),function(x){any(x %in% unlist(strsplit(gsm_manual_filter,",")))})))

        edgeR_object <- DGEList(counts=gene_counts[,idxs_gsm_manual_2],
                         group=pheno[idxs_gsm_manual_2_2,"condition"]$condition,
                         genes=gene_counts[,c(grep("Gene_ID",colnames(gene_counts)),grep("Length",colnames(gene_counts)))])
        edgeR_object_prefilter <- edgeR_object
        edgeR_object <- filter(filter=filter_option,edgeR_object) # Make sure of use bin to capture Cort and the lower expressed genes
        #edgeR_object_norm <- calcNormFactors(edgeR_object)
        #edgeR_object_norm <- estimateCommonDisp(edgeR_object_norm, robust=TRUE)
        edgeR_object_norm <- normLibSizes(edgeR_object)
        edgeR_object_norm <- estimateDisp(edgeR_object_norm, robust=TRUE)
        if (is.na(edgeR_object_norm$common.dispersion)){
          edgeR_object_norm$common.dispersion <- 0.4 ^ 2
          # https://www.bioconductor.org/packages/devel/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf
          cat("Estimating Dispersion... Errors or warnings? Likely because no replicates, addressing providing a fixed value for dispersion, but do not trust comparative analyses because it's likely not accurate...")
        }
        #edgeR_object_norm <- estimateTagwiseDisp(edgeR_object_norm)
        gene_counts_rpkm <- as.data.frame(rpkm(edgeR_object_norm,normalized.lib.sizes=TRUE))
        colnames(gene_counts_rpkm) <- rownames(edgeR_object_norm$samples)
        gene_counts_rpkm$Gene_ID <- canonicalise_gene_ids(rownames(gene_counts_rpkm))
      } 
      
      if(sum(!startsWith(as.character(edgeR_object_norm$samples$group),"__")) == length(as.character(edgeR_object_norm$samples$group))){
        edgeR_object_norm$samples$group <- as.factor(paste0("__",edgeR_object_norm$samples$group))
      }
      if(sum(!startsWith(as.character(edgeR_object_norm_temp_to_process$samples$group),"__")) == length(as.character(edgeR_object_norm_temp_to_process$samples$group))){
        edgeR_object_norm_temp_to_process$samples$group <- as.factor(paste0("__",edgeR_object_norm_temp_to_process$samples$group))
      }
      
      write.table(paste0("\nComparison number ",i+existing,": ",list_combinations[[i]]),
              file=paste0(output_dir,"/DGE/list_comp.txt"),quote = F,row.names = F, col.names = F,sep = "\n", append=T)

      # Perform DGE:
      if (full_analyses!="no"){
        cond1 <- list_combinations[[i]][1]
        cond2 <- list_combinations[[i]][2]
        group_counts <- table(as.character(edgeR_object_norm_temp_to_process$samples$group))
        pair_key <- rgse_pair_key(list_combinations[[i]])
        fixed_bcv_seen <- c(fixed_bcv_seen, pair_key)
        fixed_bcv <- rgse_fixed_bcv_for(fixed_bcv_spec, list_combinations[[i]])
        contrast_txt <- paste(sub("^__","",list_combinations[[i]]), collapse=" vs ")
        samples_txt <- paste0(group_counts[cond1], " vs ", group_counts[cond2])
        if ((group_counts[cond1] == 1 || group_counts[cond2] == 1) && !is.na(fixed_bcv)) {
          de_res <- rgse_fixed_bcv_test(edgeR_object_norm_temp_to_process, list_combinations[[i]], fixed_bcv)
          de_method <- de_res$method
          dge_results <- list(table = de_res$table)
          manual_table <- de_res$table
          cat(paste0("\n", contrast_txt, " (positive log2FC = higher in ", sub("^__","",cond1), "): ", de_method, "\n",
                     "  genes tested: ", nrow(manual_table), " | FDR<=0.05: ", sum(manual_table$FDR <= 0.05, na.rm=TRUE),
                     " (up: ", sum(manual_table$FDR <= 0.05 & manual_table$logFC > 0, na.rm=TRUE), ", down: ", sum(manual_table$FDR <= 0.05 & manual_table$logFC < 0, na.rm=TRUE), ")\n"))
          write_de_method(paste0("comp", i+existing), contrast_txt, de_method, samples_txt, fixed_bcv)
          colnames(dge_results$table)[3] <- paste0("logFC",paste(sub("__","",list_combinations[[i]]),collapse = "__VS__"))
          if (venn_volcano!="no"){
            myLabel1=gsub("^_","",gsub("_+","_",gsub("[^[:alnum:]_]+", "_", paste(list_combinations[[i]], collapse = '_vs_'))))
            Volcano(dge_results,paste(output_dir,"/DGE/Volcano_plot_",myLabel1,".pdf", sep=""),myLabel1)
          }
        } else if (group_counts[cond1] == 1 || group_counts[cond2] == 1) {
          cat(paste0("\nSkipping standard statistical testing for ", cond1, " vs ", cond2, " because at least one condition has only 1 replicate. Computing manual logFC instead (set -bcv/-fixed_bcv to test it at a fixed dispersion).\n"))
          write_de_method(paste0("comp", i+existing), contrast_txt, "log2 fold change only, as a condition has a single sample (no -bcv/-fixed_bcv value for it)", samples_txt, NA)
          norm_counts_cpm <- cpm(edgeR_object_norm_temp_to_process, log=TRUE)
          samples_cond1 <- rownames(edgeR_object_norm_temp_to_process$samples)[edgeR_object_norm_temp_to_process$samples$group == cond1]
          samples_cond2 <- rownames(edgeR_object_norm_temp_to_process$samples)[edgeR_object_norm_temp_to_process$samples$group == cond2]
          
          mean1 <- rowMeans(norm_counts_cpm[, samples_cond1, drop=FALSE])
          mean2 <- rowMeans(norm_counts_cpm[, samples_cond2, drop=FALSE])
          
          manual_table <- data.frame(
            Gene_ID = edgeR_object_norm_temp_to_process$genes$Gene_ID,
            Length = edgeR_object_norm_temp_to_process$genes$Length,
            logFC = mean1 - mean2,
            logCPM = edgeR::aveLogCPM(edgeR_object_norm_temp_to_process),
            PValue = NA,
            FDR = NA
          )
          rownames(manual_table) <- manual_table$Gene_ID
          dge_results <- list(table = manual_table)
          colnames(dge_results$table)[3] <- paste0("logFC",paste(sub("__","",list_combinations[[i]]),collapse = "__VS__"))
        } else {
          de_res <- rgse_de_test(edgeR_object_norm_temp_to_process, list_combinations[[i]], covs_de, diff_soft, de_settings)
          dge_results <- list(table = de_res$table)
          dge_results$table$Replicate_outlier <- unname(rgse_replicate_outliers(edgeR_object_norm_temp_to_process, list_combinations[[i]],
                                                                                rgse_sample_id(colnames(edgeR_object_norm_temp_to_process)))[rownames(dge_results$table)])
          de_method <- de_res$method
          if (length(de_res$notes)) cat(paste0("Covariables, comparison ", i+existing, ": ", de_res$notes, "\n"))
          tab <- dge_results$table
          cat(paste0("\n", paste(sub("^__","",list_combinations[[i]]), collapse=" vs "), " (positive log2FC = higher in ", sub("^__","",cond1), "): ", de_method, "\n",
                     "  genes tested: ", nrow(tab), " | FDR<=0.05: ", sum(tab$FDR <= 0.05, na.rm=TRUE),
                     " (up: ", sum(tab$FDR <= 0.05 & tab$logFC > 0, na.rm=TRUE), ", down: ", sum(tab$FDR <= 0.05 & tab$logFC < 0, na.rm=TRUE), ")\n"))
          top2 <- tab[!is.na(tab$FDR) & tab$FDR <= 0.05, intersect(c("Gene_ID","logFC","logCPM","PValue","FDR"), colnames(tab))]
          if (nrow(top2) > 0) print(head(top2[order(-abs(top2$logFC)), ], 20), row.names=FALSE)
          if (pair_key %in% names(fixed_bcv_spec$pairs)) cat(paste0("fixed_bcv entry ", fixed_bcv_spec$labels[[pair_key]], " not used: both conditions have replicates, so the dispersion is estimated from them.\n"))
          write_de_method(paste0("comp", i+existing), contrast_txt, de_method, samples_txt, de_res$bcv)
          colnames(dge_results$table)[3] <- paste0("logFC",paste(sub("__","",list_combinations[[i]]),collapse = "__VS__"))
          if (venn_volcano!="no"){
            myLabel1=gsub("^_","",gsub("_+","_",gsub("[^[:alnum:]_]+", "_", paste(list_combinations[[i]], collapse = '_vs_'))))
            Volcano(dge_results,paste(output_dir,"/DGE/Volcano_plot_",myLabel1,".pdf", sep=""),myLabel1)
          }
        }
        conflicts <- intersect(ls(envir = environment()), ls(envir = .GlobalEnv))
        suppressWarnings(list2env(as.list(environment()), envir = .GlobalEnv)); rgse_save_env(paste0(output_dir,"/DGE/DGE_analysis_comp",i+existing,".qs2"))
        write.table(dge_results$table,
                file=paste0(output_dir,"/DGE/DGE_analysis_comp",i+existing,".txt"),quote = F,row.names = F, col.names = T,sep = "\t")
      }
    }
    }
    fixed_bcv_unmatched <- setdiff(names(fixed_bcv_spec$pairs), fixed_bcv_seen)
    if (length(fixed_bcv_unmatched)) cat(paste0("\nWARNING: these fixed_bcv entries match none of the comparisons and were not used: ",
                                                 paste(fixed_bcv_spec$labels[fixed_bcv_unmatched], collapse = ", "), "\n"))
    comps_never <- setdiff(comps_requested, comps_run)
    if (length(comps_never) && length(designs_analysed)) cat(paste0("\nWARNING: these requested comparisons have their two conditions in none of the designs and were not run: ", paste(comps_never, collapse = ", "), "\n"))
    if (length(designs_analysed) == 0 && (length(designs_one_group) > 0 || length(comps_requested) > 0)) {
      stop("no design could be analysed in the differential expression. ",
           if (length(designs_one_group)) paste0("A single group is left, once the samples are removed, in ", paste(designs_one_group, collapse = ", "), ". ") else "",
           if (length(comps_requested)) paste0("No design has both conditions of ", paste(comps_requested, collapse = ", "), ". ") else "",
           "Check design_custom, pattern_to_remove and differential_expr_comparisons against reads_study_info/design_possible_full*.txt")
    }
  ## Custom model and named contrasts (design_formula / design_contrasts), on top of the pairwise comparisons:
    custom_formula <- Sys.getenv("RGSE_DESIGN_FORMULA", "")
    custom_contrasts <- Sys.getenv("RGSE_DESIGN_CONTRASTS", "")
    if (nzchar(custom_formula) && nzchar(custom_contrasts) && full_analyses != "no") {
      cat(paste0("\nCustom model ", custom_formula, " with the contrasts: ", custom_contrasts, "\n"))
      files_designs <- list.files(pattern = "design_possible_full", recursive = TRUE, full.names = TRUE, path = paste0(path, "/reads_study_info"))
      files_designs <- rgse_select_designs(files_designs[order(rgse_design_number(files_designs))], verbose = FALSE)
      de_count_cols <- grep("Gene_ID|Length", colnames(gene_counts), invert = TRUE, value = TRUE)
      de_keep <- rep(TRUE, length(de_count_cols))
      if (pattern_to_remove != "none") de_keep <- !grepl(pattern_to_remove, de_count_cols)
      meta <- data.frame(row.names = de_count_cols[de_keep])
      for (k in seq_along(files_designs)) {
        v <- read.table(files_designs[k], head = FALSE, blank.lines.skip = FALSE)$V1
        if (exists("gsm_manual_filter")) v <- v[idxs_gsm_manual]
        if (exists("keep_samples")) v <- v[keep_samples]
        v <- v[de_keep]
        if (length(v) != nrow(meta)) stop("the design file ", basename(files_designs[k]), " has ", length(v), " entries for ", nrow(meta), " samples")
        meta[[paste0("D", k)]] <- factor(sub("^__", "", as.character(v)))
      }
      covs_cm <- covs_all
      if (exists("keep_samples")) covs_cm <- rgse_subset_covariates(covs_cm, keep_samples)
      covs_cm <- rgse_subset_covariates(covs_cm, de_keep)
      if (!is.null(covs_cm)) meta <- cbind(meta, covs_cm)
      cat("\nSamples and variables of the custom model (D1, D2, ... are the designs in order; Cov1, Cov2, ... the covariables):\n"); print(meta)
      design_cm <- rgse_custom_design(meta, custom_formula)
      cat("\nCoefficients of the custom model (the names to use in design_contrasts):\n"); print(colnames(design_cm))
      cm_expr <- rgse_parse_contrasts(custom_contrasts)
      cm <- rgse_contrast_matrix(cm_expr, design_cm)
      cat("\nContrast matrix:\n"); print(cm)
      writeLines(c(paste0("formula: ", custom_formula), paste0("coefficients: ", paste(colnames(design_cm), collapse = ", ")),
                   paste0("contrast ", names(cm_expr), " = ", cm_expr)), paste0(output_dir, "/DGE/custom_model.txt"))
      y_cm <- DGEList(counts = gene_counts[, de_count_cols[de_keep]], group = meta[[1]],
                      genes = gene_counts[, c(grep("Gene_ID", colnames(gene_counts)), grep("Length", colnames(gene_counts)))])
      y_cm <- filter(filter = filter_option, y_cm)
      y_cm <- normLibSizes(y_cm)
      existing_comps <- as.integer(sub("^DGE_analysis_comp([0-9]+)\\.txt$", "\\1", list.files(paste0(output_dir, "/DGE/"), pattern = "^DGE_analysis_comp[0-9]+\\.txt$")))
      next_comp <- if (length(existing_comps)) max(existing_comps) + 1 else 1
      for (j in seq_len(ncol(cm))) {
        cname <- colnames(cm)[j]
        k <- next_comp + j - 1
        de_res <- tryCatch(rgse_de_test_contrast(y_cm, design_cm, cm[, j], diff_soft, de_settings, cname),
                           error = function(e) { cat(paste0("\nERROR: the contrast ", cname, " could not be tested: ", conditionMessage(e), "\n")); NULL })
        if (is.null(de_res)) next
        tab <- de_res$table
        colnames(tab)[3] <- paste0("logFC", cname)
        cat(paste0("\nComparison ", k, ", custom contrast ", cname, " = ", cm_expr[[j]], " (positive log2FC = higher in the positive side of the contrast): ", de_res$method, "\n",
                   "  genes tested: ", nrow(tab), " | FDR<=0.05: ", sum(tab$FDR <= 0.05, na.rm = TRUE),
                   " (up: ", sum(tab$FDR <= 0.05 & tab[[3]] > 0, na.rm = TRUE), ", down: ", sum(tab$FDR <= 0.05 & tab[[3]] < 0, na.rm = TRUE), ")\n"))
        write.table(paste0("\nComparison number ", k, ": __", cname), file = paste0(output_dir, "/DGE/list_comp.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\n", append = TRUE)
        write_de_method(paste0("comp", k), paste0(cname, " = ", cm_expr[[j]]), de_res$method, paste0(nrow(design_cm), " in the model"), de_res$bcv)
        if (venn_volcano != "no") {
          myLabel1 <- gsub("^_", "", gsub("_+", "_", gsub("[^[:alnum:]_]+", "_", cname)))
          Volcano(list(table = tab), paste(output_dir, "/DGE/Volcano_plot_", myLabel1, ".pdf", sep = ""), myLabel1)
        }
        write.table(tab, file = paste0(output_dir, "/DGE/DGE_analysis_comp", k, ".txt"), quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")
      }
    }
    print("Done")
    print(paste0("Differential gene expression analyses done. Current date: ",date()))
  
  ## Computing house-keeping/hallmark genes:
    if (full_analyses!="no"){
      cat("\nObtaining house-keeping genes...\n")
      suppressMessages(library(NormqPCR,quiet = T,warn.conflicts = F))
      suppressMessages(library(limma,quiet = T,warn.conflicts = F))
      setwd(paste0(output_dir,"/DGE"))
        tryCatch({
          RPKM <- gene_counts_rpkm_to_write[,-grep("Gene_ID",colnames(gene_counts_rpkm_to_write))]
          if (pattern_to_remove!="none"){
            RPKM <- RPKM[,grep(pattern_to_remove,colnames(RPKM),invert=T)]
          }
          a <- data.frame(Type=colnames(RPKM))
          a$Type <- sub("(.*)-.*", "\\1",sub("_Rep.*","",sub("(.*)_.*", "\\1",a$Type)))
          rownames(a) <- colnames(RPKM)
          print("Obtaining targets from colum names removing everything after the last underline or hyphen... This is the result, please double check as it may be the source of errors...")
          print(a)
          write.table(a,
                      file="temp_targets.txt",quote = F,row.names = T, col.names = T,sep = "\t")
    
          #sink("HK_genes.log")
          # Use the actual experimental design groups (targets$Type) from the pipeline
          # instead of re-deriving from column names (the regex heuristic fails for
          # samples like pea_pgm3_01_hisat2.bam → pea_pgm3_01 instead of PGM).
          # If pattern_to_remove filtered some columns, subset targets accordingly.
          hk_idx <- match(rgse_sample_id(colnames(RPKM)), rgse_sample_id(targets$Filename))
          if (anyNA(hk_idx)) {
            hk_idx <- if (pattern_to_remove != "none" && ncol(RPKM) < length(targets$Type)) grep(pattern_to_remove, targets$Filename, invert = TRUE) else seq_along(targets$Type)
          }
          target_hk <- data.frame(Type = targets$Type[hk_idx])
          rownames(target_hk) <- colnames(RPKM)
          write.table(target_hk,
                      file="temp_targets.txt",quote = F,row.names = T, col.names = T,sep = "\t")
          target <- readTargets("temp_targets.txt")
          # Pre-filter genes with zero within-group variance or NA values.
          # NormFinder/stabMeasureRho compute per-group variance; if a gene has
          # identical expression across all samples in ANY group, the within-group
          # variance is NA, causing "missing value where TRUE/FALSE needed".
          Class <- as.factor(target$Type)
          group_var_ok <- apply(RPKM, 1, function(row) {
            all(tapply(row, Class, function(x) {
              v <- var(x, na.rm = TRUE)
              !is.na(v) && v > 0
            }))
          })
          if (sum(!group_var_ok) > 0) {
            cat(paste0("Housekeeping: filtered out ", sum(!group_var_ok),
                       " genes with zero within-group variance from ", nrow(RPKM), " total\n"))
            writeLines(rownames(RPKM)[!group_var_ok], "HK_zero_variance_genes.txt")
          }
          RPKM <- RPKM[group_var_ok, , drop = FALSE]

          n_remaining <- nrow(RPKM)
          min_required <- 100  # largest hk_genes_number we request
          if (n_remaining < 3) {
            cat(paste0("WARNING: Only ", n_remaining, " genes remain after zero-variance filtering. ",
                       "Need at least 3 for NormFinder/Rho. Skipping housekeeping computation.\n"))
            writeLines(paste0("Skipped: only ", n_remaining, " genes with non-zero within-group variance (need >= 3)"),
                       "HK_error.txt")
          } else {
            matriz_obj<-new("qPCRBatch", exprs=as.matrix(RPKM))
            
            ### Get a number of HK genes: 10 by default
            hk_genes_number_input <- 10
            #max_number_degs <- max(unname(sapply(list.files(path=output_dir,pattern="DGE_analysis_comp*",recursive=T,full=T),function(x){length(unique(read.delim(x)$Gene_ID[read.delim(x)$FDR<0.05]))})))
            #for (hk_genes_number in c(hk_genes_number_input,100,max_number_degs)){
            for (hk_genes_number in c(hk_genes_number_input,100)){
              # Skip if we don't have enough genes for this tier
              if (hk_genes_number > n_remaining) {
                cat(paste0("Skipping HK tier ", hk_genes_number, ": only ", n_remaining, " genes available\n"))
                next
              }
              #1
              pData(matriz_obj)<-data.frame(Name=colnames(RPKM),Type=target$Type)
              Class <- as.factor(pData(matriz_obj)[,"Type"])
              HK_normPCR_normfinder <- selectHKs(matriz_obj,Symbols=featureNames(matriz_obj),method="NormFinder",group=Class,minNrHKs=hk_genes_number,trace=F)
              ranking_NormFinder <- data.frame(
                rank=c(1:hk_genes_number),
                Name=as.character(HK_normPCR_normfinder$ranking)[1:hk_genes_number],
                Rho=as.numeric(HK_normPCR_normfinder$rho)[1:hk_genes_number],
                AveExp=as.numeric(rowMeans(RPKM[as.character(HK_normPCR_normfinder$ranking)[1:hk_genes_number],])),
                MedianExp=as.numeric(rowMedians(as.matrix(RPKM[as.character(HK_normPCR_normfinder$ranking)[1:hk_genes_number],])))
              )
              #2
              matriz_rho <- stabMeasureRho(matriz_obj, group = Class)
              matriz_rho <- sort(matriz_rho)
              ranking_Rho <- data.frame(
                rank=c(1:hk_genes_number),
                Name=names(matriz_rho)[1:hk_genes_number],
                Rho=as.numeric(matriz_rho)[1:hk_genes_number],
                AveExp=as.numeric(rowMeans(RPKM[names(matriz_rho)[1:hk_genes_number],])),
                MedianExp=as.numeric(rowMedians(as.matrix(RPKM[names(matriz_rho)[1:hk_genes_number],])))
              )
              #3
              #print(paste0("Top ",hk_genes_number," hallmark/house-keeping genes according to NormFinder and Rho methods, respectively:"))
              #print(ranking_NormFinder)
              #print(ranking_Rho)          
              
              write.table(ranking_NormFinder,file=paste0("HK_genes_normfinder_",hk_genes_number,".txt"),row.names = F,sep="\t",quote = F)
              write.table(ranking_Rho,file=paste0("HK_genes_rho_",hk_genes_number,".txt"),row.names = F,sep="\t",quote = F)
        
              #print("Hallmark/house-keeping genes NormFinder and Rho methods combined:")
              hallmarks_comb <- intersect(ranking_NormFinder$Name,ranking_Rho$Name)
              #print(hallmarks_comb)
              write.table(hallmarks_comb,file=paste0("HK_genes_combined_",hk_genes_number,".txt"),row.names = F,sep="\t",quote = F,col.names=F)
              print(paste0("Computed ",hk_genes_number," HK genes!"))
            }
          }
          
          #sink()
  
          
        #Make barplots:
        #for (i in hallmarks_comb){
        #a <- RPKM[rownames(RPKM)==i,]
        #df <- data.frame(sample=names(a),
              #expr_RPKM=as.numeric(unname(a)))
        #suppressMessages(library(ggpubr,quiet = T,warn.conflicts = F))
        #p <- ggbarplot(df, x = "sample", y = "expr_RPKM",
          #add = "mean_se", label=T,lab.vjust = 4,
          #position = ggplot2::position_dodge()) +
          #theme_classic() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=9)) +
          #labs(x="", title=paste0("GENE SHOWN: ", i))
        #ggsave(p, filename = paste0("KOvsWT12m_hallmark_bars_",i,".pdf"),width=15, height=15)
        #}
        # qpdf::pdf_combine(input = list.files(pattern="KOvsWT12m_hallmark_bars_"),output="KOvsWT12m_hallmark_bars.pdf")
        # file.remove(list.files(pattern="KOvsWT12m_hallmark_bars_"))
        file.remove(list.files(pattern="temp_targets.txt"))
        }, error = function(e) {
            writeLines(as.character(e), paste0("HK_error.txt"))
        })
      }
    


###### Performing Venn diagrams for the DEGs:
if (venn_volcano!="no"){  
  Venn_funct <- function(files){
      list_of_tables <- lapply(files, read.delim)
      group <- sub("\\..*$", "",sub("DGE_limma_timecourse_|DGE_analysis_","",basename(files))); col.group <- as.factor(group)
      color = grDevices::colors()[grep('gr(a|e)y|white', grDevices::colors(), invert = TRUE)] # Get a list of non-gray or white colors
      contrast <- sapply(color,colorspace::contrast_ratio); contrast <- contrast[contrast>4] # Ensure a high contrast here and below (>4 on W3C standard)
      contrast2 <- unique(t(combn(unique(names(contrast)),2))[apply(t(combn(unique(names(contrast)),2)),1,function(x){colorspace::contrast_ratio(x[1],col2=x[2])}) > 4])
      levels(col.group) <- rgse_stable_sample(contrast2, nlevels(col.group)); col.group <- as.character(col.group)
      list_of_ids <- lapply(list_of_tables,function(y){y$Gene_ID[which(y$FDR<0.05)]})
      names(list_of_ids) <- group
      if (sum(lengths(list_of_ids) > 0) < 2 || length(unique(unlist(list_of_ids))) < 2) {
        cat(paste0("Venn diagrams skipped: fewer than two comparisons have DEGs at FDR < 0.05 (", paste(names(list_of_ids), lengths(list_of_ids), sep = "=", collapse = ", "), ")\n"))
        return(invisible(NULL))
      }
  
      if(length(list_of_ids) < 8){
        # A more complex Venn diagram with an independent file showing the intersect:
      tmp_file <- tempfile()
      sink(tmp_file)
      tryCatch({
        hey <- nVennR::plotVenn(list_of_ids,nCycles=14000,showPlot=F)
        nVennR::showSVG(nVennObj = hey, outFile=paste0(unique(dirname(files)),"/Venn_diagram_complete.svg"),opacity=0.2,borderWidth=0.5)
        hey <- nVennR::listVennRegions(hey);names(hey) <- gsub(".* \\(","(",names(hey));names(hey) <- gsub(", ","-",names(hey));names(hey) <- gsub("\\(|\\)","",names(hey))
        write.table(data.frame(Combination=names(hey),Shared_genes=unname(unlist(lapply(hey,function(x){paste(x,collapse=",")})))),file=paste0(unique(dirname(files)),"/Venn_diagram_complete.txt"),col.names = T,row.names = F,quote = F,sep="\t")
      }, error = function(e) message("nVennR could not draw the complete Venn diagram (", conditionMessage(e), "); the pairwise diagrams are still drawn"))
      sink(); unlink(tmp_file)
    } else {
      print(paste0("Too many conditions (",length(list_of_ids),"). We decided to only allow up to 7 conditions for the more complex Venn Diagram by nVennR. Otherwise, it would take too much time. You can check all the Venn Diagrams with up to 4 comparisons or perform the more complex one externally..."))
    }
  
    # A more typical Venn diagram. If more than 4 sets, all possible iterations
    if(length(list_of_ids)>=4){
      list_of_combinations <- combn(1:length(list_of_ids), 4, simplify = FALSE)
    } else {
      list_of_combinations <- list(unique_combn=1:length(list_of_ids))
    }
    
    for (i in 1:length(list_of_combinations)){
      write.table(paste0("Comparison number ",i,": ",paste0(names(list_of_ids[list_of_combinations[[i]]]),collapse=" // ")),file=paste0(unique(dirname(files)),"/list_combn.txt"),col.names = F,row.names = F,quote = F,sep="\n",append=T)
      list_of_ids[list_of_combinations[[i]]]
      tmp_file <- tempfile();sink(tmp_file)
      suppressMessages(futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger"))
        VennDiagram::venn.diagram(
              x = list_of_ids[list_of_combinations[[i]]],
              category.names = names(list_of_ids)[list_of_combinations[[i]]],
              filename = paste0(unique(dirname(files)),"/Venn_diagram_combn_",i,".png"),
              output=TRUE,
              disable.logging=T,
              
              # Output features
              imagetype="png" ,
              height = 480 , 
              width = 480 , 
              resolution = 300,
              compression = "lzw",
              
              # Circles
              lwd = 2,
              lty = 'blank',
              fill = col.group[list_of_combinations[[i]]],
              
              # Numbers
              cex = .2,
              fontface = "bold",
              fontfamily = "sans",
              
              # Set names
              cat.cex = 0.2,
              cat.fontface = "bold",
              cat.default.pos = "outer",
              cat.fontfamily = "sans")
      sink(); unlink(tmp_file)
    }
  }
  
  if (full_analyses!="no"){
    if(length(list.files(path=paste0(output_dir,"/DGE"),full.names=T,pattern="^DGE_analysis_comp\\d+\\.txt$"))>1){
      print("Attempting to perform Venn diagrams for DGE analyses...")
      Venn_funct(list.files(path=paste0(output_dir,"/DGE"),full.names=T,pattern="^DGE_analysis_comp\\d+\\.txt$"))
    }
    
    try(system("tar cf venn_diagrams.tar Venn_diagram* 2>/dev/null; rm Venn_diagram* 2>/dev/null"))
  }
}
###### Merge DGE + expression categories + GTF annotation:
cat("\n\nGenerating merged expression/DGE + GTF annotation tables...\n")
tryCatch({
  # 1. Parse GTF/GFF to extract V9 attributes (for gene-level annotation)
  #    This is optional — in Kallisto mode with no GTF, gtf_attrs will be NULL
  #    and the merge continues without genomic coordinates.
  gtf_attrs <- NULL
  if (!is.na(annotation_file) && annotation_file != "" && file.exists(annotation_file)) {
  tryCatch({
  gtf_raw <- data.table::fread(annotation_file, header = FALSE, sep = "\t",
                                quote = "", comment.char = "#", fill = TRUE)
  # For annotation we only need one row per gene, so prefer "gene" feature type
  # which has ~62k rows instead of fc_feat_type "exon" which can have millions
  gtf_filtered <- gtf_raw[gtf_raw$V3 == "gene", ]
  if (nrow(gtf_filtered) == 0) {
    cat("No 'gene' feature type found in annotation, falling back to '", fc_feat_type, "'\n")
    gtf_filtered <- gtf_raw[gtf_raw$V3 == fc_feat_type, ]
  }
  cat(paste0("GTF lines used for annotation: ", nrow(gtf_filtered),
             " (feature type: '", gtf_filtered$V3[1], "')\n"))

  # Parse V9 key-value pairs; handle both GTF (key "value";) and GFF3 (key=value;) formats
  # Vectorized implementation for efficiency
  parse_v9 <- function(v9_strings) {
    is_gff3 <- !any(grepl('"', head(v9_strings, 100)))

    # 1. Discover all unique attribute keys from a sample of rows
    sample_size <- min(500, length(v9_strings))
    sample_lines <- v9_strings[seq_len(sample_size)]
    if (is_gff3) {
      sample_pairs <- unlist(strsplit(sample_lines, ";"))
      sample_pairs <- trimws(sample_pairs[nchar(trimws(sample_pairs)) > 0])
      all_keys <- unique(sub("=.*", "", sample_pairs))
    } else {
      sample_pairs <- unlist(strsplit(sample_lines, ";"))
      sample_pairs <- trimws(sample_pairs[nchar(trimws(sample_pairs)) > 0])
      all_keys <- unique(sub("\\s+.*", "", sample_pairs))
    }
    all_keys <- all_keys[nchar(all_keys) > 0]
    cat(paste0("  GTF attribute keys detected: ", paste(all_keys, collapse=", "), "\n"))

    # 2. For each key, extract its value from all rows using vectorized regex
    df <- data.frame(row.names = seq_along(v9_strings))
    for (key in all_keys) {
      if (is_gff3) {
        # GFF3: key=value; - extract value after key=
        pattern <- paste0(".*(?:^|;)\\s*", key, "=([^;]*).*")
        has_key <- grepl(paste0("(?:^|;)\\s*", key, "="), v9_strings, perl = TRUE)
        vals <- rep(NA_character_, length(v9_strings))
        vals[has_key] <- sub(pattern, "\\1", v9_strings[has_key], perl = TRUE)
      } else {
        # GTF: key "value"; - extract quoted value
        pattern <- paste0('.*(?:^|;)\\s*', key, '\\s+"([^"]*)".*')
        has_key <- grepl(paste0('(?:^|;)\\s*', key, '\\s+"'), v9_strings, perl = TRUE)
        vals <- rep(NA_character_, length(v9_strings))
        vals[has_key] <- sub(pattern, "\\1", v9_strings[has_key], perl = TRUE)
      }
      df[[paste0("gtf_", key)]] <- vals
    }
    return(df)
  }

  gtf_attrs <- parse_v9(gtf_filtered$V9)
  cat(paste0("  Parsed ", nrow(gtf_attrs), " rows x ", ncol(gtf_attrs), " attribute columns\n"))
  # Add genomic coordinates
  gtf_attrs$gtf_chr <- gtf_filtered$V1
  gtf_attrs$gtf_start <- gtf_filtered$V4
  gtf_attrs$gtf_end <- gtf_filtered$V5
  gtf_attrs$gtf_strand <- gtf_filtered$V7

  # Identify the merge key column in the gtf_attrs (matching fc_seq_key)
  gtf_key_col <- paste0("gtf_", fc_seq_key)
  if (!gtf_key_col %in% colnames(gtf_attrs)) {
    cat(paste0("WARNING: Key '", fc_seq_key, "' not found in GTF V9 attributes. Available: ",
              paste(colnames(gtf_attrs), collapse = ", "), "\n"))
    cat("Skipping GTF merge.\n")
    gtf_attrs <- NULL
  } else {
    # Deduplicate: keep unique per gene
    gtf_attrs[[gtf_key_col]] <- tolower(gtf_attrs[[gtf_key_col]])  # Normalize to lowercase for case-insensitive merge
    gtf_attrs <- gtf_attrs[!duplicated(gtf_attrs[[gtf_key_col]]), ]
    rownames(gtf_attrs) <- gtf_attrs[[gtf_key_col]]
    cat(paste0("Unique GTF entries for merge key '", fc_seq_key, "': ", nrow(gtf_attrs), "\n"))
  }
  }, error = function(e) {
    cat(paste0("\nWARNING: GTF/GFF annotation loading failed: ", e$message, "\n  Continuing without genomic coordinates.\n"))
    gtf_attrs <<- NULL
  })
  } else {
    cat("No GTF/GFF annotation file provided — skipping genomic coordinate annotation.\n")
  }

  # 2. Prepare expression categ tables (already in memory)
  # RPKM log2 categ - has Gene_ID as first column
  rpkm_categ <- gene_counts_rpkm_log_categ
  # TPM log2 categ - has Gene_ID as rownames
  tpm_categ <- tpm_counts_log_categ
  tpm_categ$Gene_ID <- rownames(tpm_categ)
  # CPM log2 categ - has Gene_ID as rownames
  cpm_categ <- cpm_counts_log_categ
  cpm_categ$Gene_ID <- rownames(cpm_categ)

  # 3. Helper function for merging
  merge_tables <- function(base_df, gene_id_col = "Gene_ID") {
    result <- base_df
    # Merge with GTF attributes (case-insensitive: lowercase merge key, preserve original Gene_ID)
    if (!is.null(gtf_attrs)) {
      result$.merge_key <- tolower(result[[gene_id_col]])
      gtf_tmp <- gtf_attrs
      gtf_tmp$.merge_key <- gtf_tmp[[gtf_key_col]]  # Already lowercased above
      result <- merge(result, gtf_tmp, by = ".merge_key", all.x = TRUE)
      result$.merge_key <- NULL
      # Remove the duplicate gtf key column if present
      if (gtf_key_col %in% colnames(result)) result[[gtf_key_col]] <- NULL
    }
    return(result)
  }

  # 3b. Helper to resolve GO IDs to human-readable descriptions using GO.db
  #     Adds a "GO_Description" column next to any column containing GO:XXXXXXX IDs
  has_go_db <- requireNamespace("GO.db", quietly = TRUE) && requireNamespace("AnnotationDbi", quietly = TRUE)
  if (has_go_db) {
    suppressMessages(library(GO.db, quietly = TRUE))
    suppressMessages(library(AnnotationDbi, quietly = TRUE))
    # Pre-build a lookup table of all GO terms for fast vectorized resolution
    go_all_terms <- tryCatch({
      gt <- AnnotationDbi::select(GO.db, keys = AnnotationDbi::keys(GO.db, "GOID"),
                                   columns = c("GOID", "TERM", "ONTOLOGY"), keytype = "GOID")
      setNames(paste0(gt$GOID, " ", gt$TERM, " [", gt$ONTOLOGY, "]"), gt$GOID)
    }, error = function(e) NULL)
    cat(paste0("GO.db loaded: ", length(go_all_terms), " GO terms available for annotation.\n"))
  } else {
    go_all_terms <- NULL
    cat("GO.db not available — GO term descriptions will not be added to merged tables.\n")
  }

  resolve_go_terms <- function(df) {
    if (is.null(go_all_terms)) return(df)
    # Find columns that contain GO:XXXXXXX patterns
    go_cols <- c()
    for (col in colnames(df)) {
      vals <- df[[col]][!is.na(df[[col]]) & df[[col]] != ""]
      if (length(vals) > 0 && any(grepl("^GO:\\d{7}", head(vals, 50)))) {
        go_cols <- c(go_cols, col)
      }
    }
    if (length(go_cols) == 0) return(df)

    for (col in go_cols) {
      desc_col <- paste0(col, "_Description")
      df[[desc_col]] <- sapply(df[[col]], function(x) {
        if (is.na(x) || x == "") return(NA_character_)
        ids <- trimws(unlist(strsplit(as.character(x), ",")))
        descs <- go_all_terms[ids]
        descs[is.na(descs)] <- ids[is.na(descs)]  # Keep original ID if not found
        paste(descs, collapse = " | ")
      }, USE.NAMES = FALSE)
      # Place description column right after the GO ID column
      col_idx <- which(colnames(df) == col)
      desc_idx <- which(colnames(df) == desc_col)
      if (length(col_idx) == 1 && length(desc_idx) == 1 && desc_idx != col_idx + 1) {
        new_order <- setdiff(seq_len(ncol(df)), desc_idx)
        new_order <- append(new_order, desc_idx, after = col_idx)
        df <- df[, new_order, drop = FALSE]
      }
    }
    return(df)
  }
  # 3c. Helper to merge GAF-derived GO terms into merged tables
  #     Looks for .automatically_extracted_GO_terms.txt in the DGE directory.
  #     Collapses multiple GO IDs per gene, merges case-insensitively, then resolves descriptions.
  gaf_go_file <- list.files(paste0(output_dir, "/DGE"),
                            pattern = "\\.automatically_extracted_GO_terms\\.txt$",
                            full.names = TRUE)
  gaf_go_collapsed <- NULL
  if (length(gaf_go_file) > 0) {
    gaf_go_file <- gaf_go_file[1]
    cat(paste0("Found GAF-derived GO terms file: ", basename(gaf_go_file), "\n"))
    tryCatch({
      gaf_raw <- data.table::fread(gaf_go_file, header = TRUE, fill = TRUE, stringsAsFactors = FALSE)
      if (ncol(gaf_raw) >= 2) {
        colnames(gaf_raw)[1:2] <- c("source_id", "GO_ID")
        gaf_raw$source_id <- toupper(trimws(gaf_raw$source_id))
        gaf_raw$GO_ID <- trimws(gaf_raw$GO_ID)
        gaf_raw <- gaf_raw[gaf_raw$GO_ID != "" & !is.na(gaf_raw$GO_ID), ]
        # Collapse multiple GO IDs per gene (flattening comma/semicolon/space separated lists)
        gaf_go_collapsed <- aggregate(GO_ID ~ source_id, data = gaf_raw,
                                      FUN = function(x) {
                                        terms <- trimws(unlist(strsplit(as.character(x), "[,; ]+")))
                                        terms <- terms[terms != ""]
                                        paste(unique(terms), collapse = ";")
                                      })
        colnames(gaf_go_collapsed) <- c(".merge_key_gaf", "GAF_GO_IDs")
        if (nrow(gaf_go_collapsed) == 0) {
          cat("  No valid gene-GO mappings after collapsing — skipping GAF GO merge.\n")
          gaf_go_collapsed <- NULL
        } else {
          cat(paste0("  Collapsed to ", nrow(gaf_go_collapsed), " gene-GO mappings from GAF.\n"))
        }
      }
    }, error = function(e) {
      cat(paste0("  WARNING: Could not read GAF GO terms file: ", e$message, "\n"))
    })
  }

  merge_gaf_go_terms <- function(df) {
    if (is.null(gaf_go_collapsed) || nrow(gaf_go_collapsed) == 0 || !"Gene_ID" %in% colnames(df)) return(df)
    df$.merge_key_gaf <- toupper(df$Gene_ID)
    df <- merge(df, gaf_go_collapsed, by = ".merge_key_gaf", all.x = TRUE)
    df$.merge_key_gaf <- NULL
    # Resolve descriptions if GO.db is available
    if (!is.null(go_all_terms)) {
      df$GAF_GO_Descriptions <- sapply(df$GAF_GO_IDs, function(x) {
        if (is.na(x) || x == "") return(NA_character_)
        ids <- trimws(unlist(strsplit(as.character(x), ";")))
        descs <- go_all_terms[ids]
        descs[is.na(descs)] <- ids[is.na(descs)]
        paste(descs, collapse = " | ")
      }, USE.NAMES = FALSE)
    }
    return(df)
  }

  # 3d. Helper to merge pre-extracted KEGG terms into merged tables
  kegg_file <- list.files(paste0(output_dir, "/DGE"),
                          pattern = "\\.automatically_extracted_KEGG_terms\\.txt$",
                          full.names = TRUE)
  kegg_collapsed <- NULL
  if (length(kegg_file) > 0) {
    kegg_file <- kegg_file[1]
    cat(paste0("Found KEGG terms file: ", basename(kegg_file), "\n"))
    tryCatch({
      kegg_raw <- data.table::fread(kegg_file, header = TRUE, fill = TRUE, stringsAsFactors = FALSE)
      if (ncol(kegg_raw) >= 2) {
        colnames(kegg_raw)[1:2] <- c("source_id", "KEGG_ID")
        kegg_raw$source_id <- toupper(trimws(kegg_raw$source_id))
        kegg_raw$KEGG_ID <- trimws(kegg_raw$KEGG_ID)
        kegg_raw <- kegg_raw[kegg_raw$KEGG_ID != "" & !is.na(kegg_raw$KEGG_ID), ]
        # Collapse multiple KEGG IDs per gene (flattening comma/semicolon/space separated lists)
        kegg_collapsed <- aggregate(KEGG_ID ~ source_id, data = kegg_raw,
                                     FUN = function(x) {
                                       terms <- trimws(unlist(strsplit(as.character(x), "[,; ]+")))
                                       terms <- terms[terms != ""]
                                       paste(unique(terms), collapse = ";")
                                     })
        colnames(kegg_collapsed) <- c(".merge_key_kegg", "KEGG_KO_IDs")
        if (nrow(kegg_collapsed) == 0) {
          cat("  No valid gene-KEGG mappings after collapsing — skipping KEGG merge.\n")
          kegg_collapsed <- NULL
        } else {
          cat(paste0("  Collapsed to ", nrow(kegg_collapsed), " gene-KEGG mappings.\n"))
        }
      }
    }, error = function(e) {
      cat(paste0("  WARNING: Could not read KEGG terms file: ", e$message, "\n"))
    })
  }

  merge_kegg_terms <- function(df) {
    if (is.null(kegg_collapsed) || nrow(kegg_collapsed) == 0 || !"Gene_ID" %in% colnames(df)) return(df)
    df$.merge_key_kegg <- toupper(df$Gene_ID)
    df <- merge(df, kegg_collapsed, by = ".merge_key_kegg", all.x = TRUE)
    df$.merge_key_kegg <- NULL
    return(df)
  }

  # 4. If DGE tables exist, merge each with expression + GTF
  dge_files <- list.files(path = paste0(output_dir, "/DGE"),
                          full.names = TRUE, pattern = "^DGE_analysis_comp\\d+\\.txt$")
  .rgse_design_samples <- tryCatch({
    si <- read.table(paste0(path, "/reads_study_info/samples_info.txt"), header = FALSE, stringsAsFactors = FALSE)
    as.character(si[[if (ncol(si) > 2) 2 else 1]])
  }, error = function(e) character(0))
  .rgse_design_sets <- lapply(rgse_design_files(paste0(path, "/reads_study_info"), verbose = FALSE),
                              function(z) tryCatch(as.character(read.table(z, header = FALSE, stringsAsFactors = FALSE)[[1]]), error = function(e) character(0)))
  .rgse_design_sets <- .rgse_design_sets[vapply(.rgse_design_sets, length, integer(1)) == length(.rgse_design_samples)]

  if (length(dge_files) > 0 && full_analyses != "no") {
    for (dge_file in dge_files) {
      dge <- read.delim(dge_file, stringsAsFactors = FALSE, check.names = FALSE)
      comp_name <- sub("\\.txt$", "", basename(dge_file))

      # Extract the two conditions from the logFC column name (logFCcond1__VS__cond2)
      # and subset expression tables to only include samples from those conditions
      logfc_col <- grep("^logFC", colnames(dge), value = TRUE)
      if (length(logfc_col) > 0) {
        comp_str <- sub("^logFC", "", logfc_col[1])
        comp_conditions <- unlist(strsplit(comp_str, "__VS__"))

        # Clean condition names (strip cond_ or leading/trailing underscores)
        clean_comp_conds <- gsub("^cond_?|^__?|_+$", "", comp_conditions)
        clean_pheno_conds <- gsub("^cond_?|^__?|_+$", "", pheno$condition)

        comp_samples <- character(0); matched_conds <- character(0)
        for (d in .rgse_design_sets) {
          cd <- gsub("^cond_?|^__?|_+$", "", d)
          if (all(clean_comp_conds %in% cd)) { comp_samples <- .rgse_design_samples[cd %in% clean_comp_conds]; matched_conds <- d[cd %in% clean_comp_conds]; break }
        }
        if (length(comp_samples) == 0) {
          comp_samples <- pheno$sample[clean_pheno_conds %in% clean_comp_conds]
          matched_conds <- pheno$condition[clean_pheno_conds %in% clean_comp_conds]
        }

        # Strip trailing condition from sample name if formatted as Sample_Condition
        comp_samples_stripped <- mapply(function(s, cond) {
          sub(paste0("_", gsub("([.|()\\^{}+$*?]|\\\\[|\\\\])", "\\\\\\1", cond), "$"), "", s)
        }, comp_samples, matched_conds, USE.NAMES = FALSE)

        # Build comp_roots: normalized pheno names + GSM/SRR accession prefixes
        # Pheno sample names (e.g. "GSM3030679_SRR6807520_condition") don't normalize
        # to the same root as expression column names (e.g. "GSM3030679_1.fastq.gz_STAR.bam"
        # -> "GSM3030679"), so we also extract the leading GSM/SRR accession.
        comp_roots <- unique(c(rgse_sample_id(comp_samples),
                               rgse_sample_id(comp_samples, mate_suffix = TRUE),
                               rgse_sample_id(comp_samples_stripped),
                               rgse_sample_id(comp_samples_stripped, mate_suffix = TRUE)))
        # Extract GSM/SRR accession prefixes (e.g. "GSM3030679" from "GSM3030679_SRR6807520_cond")
        gsm_ids <- unique(na.omit(stringr::str_extract(comp_samples, "GSM\\d+")))
        srr_ids <- unique(na.omit(stringr::str_extract(comp_samples, "SRR\\d+")))
        comp_roots <- unique(c(comp_roots, gsm_ids, srr_ids))
        comp_roots <- comp_roots[comp_roots != ""]

        if (length(comp_roots) == 0) {
            cat(paste0("  Warning: Conditions extracted from logFC (", paste(comp_conditions, collapse=", "), ") did not match any pheno conditions. Keeping all expression columns.\n"))
            rpkm_keep <- rep(TRUE, ncol(rpkm_categ))
            tpm_keep <- rep(TRUE, ncol(tpm_categ))
            cpm_keep <- rep(TRUE, ncol(cpm_categ))
        } else {
            rpkm_cols <- colnames(rpkm_categ)
            rpkm_keep <- rpkm_cols == "Gene_ID" | rgse_sample_id(rpkm_cols) %in% comp_roots | rgse_sample_id(rpkm_cols, mate_suffix = TRUE) %in% comp_roots

            tpm_cols <- colnames(tpm_categ)
            tpm_keep <- tpm_cols == "Gene_ID" | rgse_sample_id(tpm_cols) %in% comp_roots | rgse_sample_id(tpm_cols, mate_suffix = TRUE) %in% comp_roots

            cpm_cols <- colnames(cpm_categ)
            cpm_keep <- cpm_cols == "Gene_ID" | rgse_sample_id(cpm_cols) %in% comp_roots | rgse_sample_id(cpm_cols, mate_suffix = TRUE) %in% comp_roots
        }

        rpkm_categ_sub <- rpkm_categ[, rpkm_keep, drop = FALSE]
        tpm_categ_sub <- tpm_categ[, tpm_keep, drop = FALSE]
        cpm_categ_sub <- cpm_categ[, cpm_keep, drop = FALSE]
      } else {
        rpkm_categ_sub <- rpkm_categ
        tpm_categ_sub <- tpm_categ
        cpm_categ_sub <- cpm_categ
      }

      merged_rpkm <- merge(dge, rpkm_categ_sub, by = "Gene_ID", all.x = TRUE)
      merged_rpkm <- merge_tables(merged_rpkm)
      colnames(merged_rpkm) <- sub("gtf_","",colnames(merged_rpkm))
      merged_rpkm <- merge_gaf_go_terms(merged_rpkm)
      merged_rpkm <- merge_kegg_terms(merged_rpkm)
      merged_rpkm <- resolve_go_terms(merged_rpkm)
      write.table(merged_rpkm,
                  file = paste0(output_dir, "/DGE/", comp_name, "_merged_RPKM.txt"),
                  quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")

      merged_tpm <- merge(dge, tpm_categ_sub, by = "Gene_ID", all.x = TRUE)
      merged_tpm <- merge_tables(merged_tpm)
      colnames(merged_tpm) <- sub("gtf_","",colnames(merged_tpm))
      merged_tpm <- merge_gaf_go_terms(merged_tpm)
      merged_tpm <- merge_kegg_terms(merged_tpm)
      merged_tpm <- resolve_go_terms(merged_tpm)
      write.table(merged_tpm,
                  file = paste0(output_dir, "/DGE/", comp_name, "_merged_TPM.txt"),
                  quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")

      merged_cpm <- merge(dge, cpm_categ_sub, by = "Gene_ID", all.x = TRUE)
      merged_cpm <- merge_tables(merged_cpm)
      colnames(merged_cpm) <- sub("gtf_","",colnames(merged_cpm))
      merged_cpm <- merge_gaf_go_terms(merged_cpm)
      merged_cpm <- merge_kegg_terms(merged_cpm)
      merged_cpm <- resolve_go_terms(merged_cpm)
      write.table(merged_cpm,
                  file = paste0(output_dir, "/DGE/", comp_name, "_merged_CPM.txt"),
                  quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")
    }
    cat(paste0("Merged DGE+expression+GTF tables written for ", length(dge_files), " comparisons.\n"))
  } else {
    # No DGE: just write expression + GTF to main output dir
    merged_rpkm_all <- merge_tables(rpkm_categ)
    merged_rpkm_all <- merge_gaf_go_terms(merged_rpkm_all)
    merged_rpkm_all <- merge_kegg_terms(merged_rpkm_all)
    merged_rpkm_all <- resolve_go_terms(merged_rpkm_all)
    write.table(merged_rpkm_all,
                file = paste0(output_dir, "/expression_merged_RPKM.txt"),
                quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")

    merged_tpm_all <- merge_tables(tpm_categ)
    merged_tpm_all <- merge_gaf_go_terms(merged_tpm_all)
    merged_tpm_all <- merge_kegg_terms(merged_tpm_all)
    merged_tpm_all <- resolve_go_terms(merged_tpm_all)
    write.table(merged_tpm_all,
                file = paste0(output_dir, "/expression_merged_TPM.txt"),
                quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")

    merged_cpm_all <- merge_tables(cpm_categ)
    merged_cpm_all <- merge_gaf_go_terms(merged_cpm_all)
    merged_cpm_all <- merge_kegg_terms(merged_cpm_all)
    merged_cpm_all <- resolve_go_terms(merged_cpm_all)
    write.table(merged_cpm_all,
                file = paste0(output_dir, "/expression_merged_CPM.txt"),
                quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")
    cat("Merged expression+GTF tables written (no DGE requested).\n")
  }
}, error = function(e) {
  cat(paste0("\nWARNING: Merging expression/DGE + GTF failed: ", e$message, "\nContinuing...\n"))
})

conflicts <- intersect(ls(envir = environment()), ls(envir = .GlobalEnv))
cat("\nSaved R global environment in 'QC_and_others/globalenvir.qs2'")
suppressWarnings(list2env(as.list(environment()), envir = .GlobalEnv)); rgse_save_env(paste0(output_dir,"/QC_and_others/globalenvir.qs2"))

# print("ALL DONE")

# print(paste0("Current date: ",date()))
