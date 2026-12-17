rgse_qc_group_colours <- function(group, sample_cols) {
  col.group <- as.factor(group)
  color = grDevices::colors()[grep('gr(a|e)y|white', grDevices::colors(), invert = TRUE)]
  contrast <- sapply(color,colorspace::contrast_ratio); contrast <- contrast[contrast>4]
  contrast2 <- unique(t(combn(unique(names(contrast)),2))[apply(t(combn(unique(names(contrast)),2)),1,function(x){colorspace::contrast_ratio(x[1],col2=x[2])}) > 4])
  levels(col.group) <- rgse_stable_sample(contrast2, nlevels(col.group)); col.group <- as.character(col.group)
  names(col.group) <- rgse_resolve_collisions(rgse_sample_id(sample_cols), sample_cols, "count column names")
  col.group
}

rgse_qc_caption_in <- 1

rgse_qc_captions <- list(
  sample_table = "The samples in this PDF, with the number that labels them in several figures (Name), their sample name (Filename) and their condition (Type). Every comparison is built from this table, so check that each sample has the right condition.",
  density = "Log2 counts per million (log-CPM) of each sample, numbered as in the sample table, before (left) and after (right) removing lowly expressed genes, with the suggested cut-off, log2(10/M + 2/L), as a dotted line and the filter used in this run in red. After filtering, comparable samples should have overlapping curves, and the peak of near-zero values in the left panel should be gone.",
  boxplots = "Log-CPM of each sample before (left) and after (right) normalisation, coloured by condition and numbered as in the sample table. Normalisation should bring the medians into line, and a sample that stays offset may differ in RNA composition or quality.",
  libsize_numbers = "Reads counted on genes in each sample (library size), coloured by condition and numbered as in the sample table. Normalisation corrects for depth, but a library much smaller than the rest gives noisier estimates.",
  libsize_names = "Library sizes again, labelled with the sample names instead of numbers. The value above each bar is the number of reads counted on genes.",
  aln_total = "Reads of each sample in each category reported by the aligner, in millions: uniquely mapped, mapped to several loci or to too many loci, and unmapped because of mismatches, short alignments or other reasons. Most reads should map uniquely, and a large share unmapped as too short usually means adapters, low quality or contamination.",
  aln_prop = "The alignment categories as a percentage of each sample's reads, which makes samples of different depth comparable. A sample whose proportions differ from the rest of the experiment needs a look at its FastQC and MultiQC reports.",
  kallisto_total = "Reads of each sample that kallisto pseudoaligned to the transcriptome (blue) or did not (orange), in millions. A large unaligned share can come from contamination, rRNA, or a transcriptome that lacks some of the expressed genes.",
  kallisto_rate = "Percentage of each sample's reads that kallisto pseudoaligned. Rates should be similar across the experiment, and a sample well below the others needs a look at its FastQC report.",
  cor_spearman = "Spearman correlation between every pair of samples over all genes kept by the filter, ordered so that similar samples sit together, with names coloured by condition. Replicates should form blocks of high correlation, while a sample that correlates poorly with everything shows as a pale row and column.",
  cor_spearman_numbers = "Spearman correlations as numbers, with the samples in their original order. Spearman works on the ranks of the genes, so a few very highly expressed genes cannot dominate it.",
  cor_pearson = "Pearson correlation between every pair of samples over all genes kept by the filter, on counts per million (linear scale), ordered so that similar samples sit together. The most highly expressed genes weigh the most on this scale, which usually makes the values higher and closer together than with Spearman.",
  cor_pearson_numbers = "Pearson correlations as numbers, with the samples in their original order. A sample that stands out here but not in the Spearman values usually differs in a few very highly expressed genes.",
  mds_linear_numbers = "Multidimensional scaling of the normalised counts per million on a linear scale, with samples numbered as in the sample table and coloured by condition. The distance between two samples is the root-mean-square of their 500 largest differences, so the most highly expressed genes drive it.",
  mds_linear_names = "MDS of the normalised counts per million (linear scale), labelled with the sample names. Replicates should sit close together and conditions apart.",
  mds_log2_numbers = "Multidimensional scaling of the normalised log2-CPM, with samples numbered as in the sample table and each axis showing the share of variation it explains. The distance between two samples is the root-mean-square of their 500 largest log2 fold changes, and a sample far from its replicates is worth checking in the sample outlier summary.",
  mds_log2_names = "MDS of the normalised log2-CPM, labelled with the sample names. If samples group by batch, date or another factor instead of by condition, that factor may need to be in the design.",
  pca_numbers = "Principal component analysis of the normalised log2-CPM of all genes kept by the filter, with samples numbered as in the sample table, coloured by condition, and the share of variance of each component on the axes. Replicates should cluster together, and when the conditions separate along PC1 the design is the main source of variation.",
  pca_names = "The PCA labelled with the sample names. For a sample far from its replicates, see QC_and_others/sample_outliers.",
  heatmap = "Normalised log2-CPM of the 250 genes with the highest standard deviation across samples, scaled per gene (light yellow below the gene's mean, dark red above), with genes and samples clustered. Samples of one condition should cluster together, and blocks of genes that change together are the expression programmes that separate the samples.",
  dendro_linear = "Hierarchical clustering (complete linkage) of the samples from the Euclidean distance between their counts per million over all genes kept by the filter. The lower two samples join, the more similar they are, and on this linear scale the most highly expressed genes dominate the distances.",
  dendro_linear_gg = "The linear-scale tree with labels coloured by condition and the height axis cut at the second-highest join, which stretches the lower branches. Replicates of a condition should share a branch.",
  dendro_log2 = "Hierarchical clustering (complete linkage) of the samples from the Euclidean distance between their log2 counts per million over all genes kept by the filter. Genes weigh more evenly on the log scale, so this tree usually follows the conditions more closely than the linear one.",
  dendro_log2_gg = "The log2 tree with labels coloured by condition and the height axis cut at the second-highest join. A condition whose replicates fall in different branches may have a mislabelled or problematic sample.",
  top5 = "Share of each sample's counts taken by each gene: the boxes summarise all genes, and the coloured points are the 5 genes with the largest share, named per sample below the plot. When a few genes such as rRNA, mitochondrial or haemoglobin genes take a large share, fewer reads are left for the rest of the transcriptome.",
  top10 = "The 10 genes with the largest share of each sample's counts. A sample whose top genes differ from those of its replicates may have a technical problem.",
  top100_spearman = "Spearman correlation between samples over the 100 genes with the most variable normalised log2-CPM, ordered so that similar samples sit together, with names coloured by condition. Without the many stable genes, differences between conditions stand out more than in the all-gene plots.",
  top100_spearman_numbers = "Spearman correlations for the 100 most variable genes as numbers, in the original sample order. Replicates should correlate more with each other than with samples of other conditions.",
  top100_pearson = "Pearson correlation over the same 100 most variable genes, on the log2-CPM scale, ordered so that similar samples sit together. Blocks of high correlation should match the conditions.",
  top100_pearson_numbers = "Pearson correlations for the 100 most variable genes as numbers, in the original sample order. Low values between replicates flag a sample to check.",
  top100_ward = "Hierarchical clustering (Ward.D2) of the samples from 1 minus the Pearson correlation over the 100 most variable genes. Replicates of a condition should join each other before the conditions join.",
  top100_ward_gg = "The Ward.D2 tree with labels coloured by condition and the height axis cut at the second-highest join. If the samples group by batch or date, that factor may belong in the design.",
  scatter = "Mean normalised log2-CPM of every gene in one condition (horizontal axis) against another (vertical axis), with the identity line in red and the Pearson correlation r. Genes far from the line differ between the two conditions, while a whole cloud shifted off the line points to a normalisation problem.",
  genebody = "Average read coverage along the %s, from the 5' end (left) to the 3' end (right), for each BAM, using up to %s %s of at least 100 bp, each scaled to 100 bins and normalised to the same area. Flat curves are ideal, and coverage that rises towards the 3' end points to RNA degradation or a 3'-biased protocol.",
  bcv = "edgeR's biological coefficient of variation (BCV, the square root of the dispersion) of every gene against its average log-CPM, with the common value in red and the trend in blue, estimated from the conditions with replicates. The common BCV is the typical variation between replicates, about 0.1 for genetically identical model organisms and 0.4 or more for human samples, and much higher values point to heterogeneous replicates or hidden batch effects."
)

rgse_qc_open_pdf <- function(file) {
  pdf(file, paper = "A4", width = 7, height = 7 + rgse_qc_caption_in)
  par(omi = c(rgse_qc_caption_in, 0, 0, 0))
}

rgse_qc_caption <- function(text) {
  if (is.null(text) || !nzchar(text)) return(invisible(NULL))
  grid::grid.text(paste(strwrap(text, width = 125), collapse = "\n"),
                  x = grid::unit(0.3, "inches"), y = grid::unit(rgse_qc_caption_in / 2, "inches"),
                  just = c("left", "centre"), gp = grid::gpar(fontsize = 7, lineheight = 1.15))
  invisible(NULL)
}

rgse_qc_print <- function(p, caption = NULL) {
  if (is.null(caption)) {
    print(p)
    return(invisible(NULL))
  }
  grid::grid.newpage()
  print(p, vp = grid::viewport(y = 1, height = grid::unit(1, "npc") - grid::unit(rgse_qc_caption_in, "inches"), just = "top"))
  rgse_qc_caption(caption)
}

rgse_qc_numbered_caption <- function(caption, numbered) {
  if (is.null(caption) || !numbered) caption else sub("\\. ", ", with samples numbered as in the sample table. ", caption)
}

rgse_qc_mds_pages <- function(lcpm2_no_log, lcpm2, targets, col.group, captions = NULL) {
  par(mar = c(5, 4, 4, 2))
  z <- plotMDS(lcpm2_no_log, labels=targets$Name, col=col.group, gene.selection = "pairwise", plot=F)
  edge <- sd(z$x)
  plotMDS(lcpm2_no_log, labels=targets$Name, col=col.group, gene.selection = "pairwise",xlim=c(min(z$x)-edge,max(z$x) + edge))
  abline(h = 0, v = 0, col = "lightgray", lty = "dashed")
  title(main="MDS-PCoA Sample Names Norm")
  rgse_qc_caption(captions[[1]])

  z <- plotMDS(lcpm2_no_log, labels=targets$Filename, col=col.group, gene.selection = "pairwise", plot=F)
  edge <- sd(z$x)
  plotMDS(lcpm2_no_log, labels=targets$Filename, col=col.group, gene.selection = "pairwise",xlim=c(min(z$x)-edge,max(z$x) + edge))
  abline(h = 0, v = 0, col = "lightgray", lty = "dashed")
  title(main="MDS-PCoA Sample Names Norm")
  rgse_qc_caption(captions[[2]])

  z <- plotMDS(lcpm2, labels=targets$Name, col=col.group, gene.selection = "pairwise", plot=F)
  edge <- sd(z$x)
  plotMDS(lcpm2, labels=targets$Name, col=col.group, gene.selection = "pairwise",xlim=c(min(z$x)-edge,max(z$x) + edge))
  abline(h = 0, v = 0, col = "lightgray", lty = "dashed")
  title(main="MDS-PCoA Sample Names log2 Norm")
  rgse_qc_caption(captions[[3]])

  z <- plotMDS(lcpm2, labels=targets$Filename, col=col.group, gene.selection = "pairwise", plot=F)
  edge <- sd(z$x)
  plotMDS(lcpm2, labels=targets$Filename, col=col.group, gene.selection = "pairwise",xlim=c(min(z$x)-edge,max(z$x) + edge))
  abline(h = 0, v = 0, col = "lightgray", lty = "dashed")
  title(main="MDS-PCoA Sample Names log2 Norm")
  rgse_qc_caption(captions[[4]])
  z
}

rgse_qc_pca_pages <- function(lcpm2, targets, col.group, captions = NULL) {
  data_pca <- as.data.frame(t(lcpm2))
  rownames(data_pca) <- targets$Name
  data_pca.PC = prcomp(data_pca)
  data_pca$Type <- targets$Type
  data_pca$Filename <- targets$Filename
  data_pca$Name <- targets$Name
  rgse_qc_print(suppressWarnings(autoplot(data_pca.PC,label=T,data=data_pca,colour=col.group,label.size=3,label.repel=T) + theme_minimal() + ggtitle("PCA (log2-CPM)")), captions[[1]])

  rownames(data_pca) <- data_pca$Filename
  rgse_qc_print(suppressWarnings(autoplot(data_pca.PC,label=T,data=data_pca,colour=col.group,label.size=3,label.repel=T) + theme_minimal() + ggtitle("PCA (log2-CPM)")), captions[[2]])
  data_pca.PC
}

rgse_qc_leaf_labels <- function(ids, sample_numbers = NULL, max_chars = 25) {
  if (!is.null(sample_numbers) && length(sample_numbers) == length(ids) && any(nchar(ids) > max_chars)) as.character(sample_numbers) else ids
}

rgse_qc_dendrogram_plots <- function(hc, col.group, sample_numbers, main_base, main_gg, captions = NULL) {
  ids <- rgse_sample_id(hc$labels)
  cols <- unname(col.group[ids[hc$order]])
  cols[is.na(cols)] <- "black"
  hc$labels <- rgse_qc_leaf_labels(ids, sample_numbers)
  numbered <- !identical(hc$labels, ids)
  par(mfrow=c(1,1), mar=c(8, 4, 4, 2),col.main="royalblue4", col.lab="royalblue4", col.axis="royalblue4", bg="white", fg="royalblue4", font=2, cex.axis=0.6, cex.main=0.8)
  plot(hc, xlab="Sample Distance", main=main_base, cex=0.5)
  rgse_qc_caption(rgse_qc_numbered_caption(captions[[1]], numbered))
  suppressWarnings(rgse_qc_print(ggdendrogram(hc, rotate = FALSE, theme_dendro=F) + theme_minimal() + theme(axis.text.x = element_text(face="bold", color=cols)) +
    labs(title=main_gg, y="Height",x="Samples") + ggpubr::rotate_x_text() + ylim(c(min(hc$height),tail(sort(hc$height),2)[1])),
    rgse_qc_numbered_caption(captions[[2]], numbered)))
}

rgse_qc_dendrogram_pages <- function(x2, label, col.group, sample_numbers = NULL, captions = NULL) {
  pr.hc.c <- hclust(na.omit(dist(t(cpm(x2$counts,log=F)),method = "euclidean")))
  rgse_qc_dendrogram_plots(pr.hc.c, col.group, sample_numbers,
                           paste("Hierarchical Clustering of normalized counts all genes from samples of ", label, sep=""),
                           paste("Hierarchical Clustering of normalized counts from samples of ", label, sep=""),
                           captions[1:2])
  pr.hc.c <- hclust(na.omit(dist(t(cpm(x2$counts,log=T)),method = "euclidean")))
  rgse_qc_dendrogram_plots(pr.hc.c, col.group, sample_numbers,
                           paste("Hierarchical Clustering of log2 normalized counts all genes from samples of ", label, sep=""),
                           paste("Hierarchical Clustering of log2 normalized counts from samples of ", label, sep=""),
                           captions[3:4])
}
