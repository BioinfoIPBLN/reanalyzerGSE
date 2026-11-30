rgse_qc_group_colours <- function(group, sample_cols) {
  col.group <- as.factor(group)
  color = grDevices::colors()[grep('gr(a|e)y|white', grDevices::colors(), invert = TRUE)]
  contrast <- sapply(color,colorspace::contrast_ratio); contrast <- contrast[contrast>4]
  contrast2 <- unique(t(combn(unique(names(contrast)),2))[apply(t(combn(unique(names(contrast)),2)),1,function(x){colorspace::contrast_ratio(x[1],col2=x[2])}) > 4])
  levels(col.group) <- rgse_stable_sample(contrast2, nlevels(col.group)); col.group <- as.character(col.group)
  names(col.group) <- rgse_resolve_collisions(rgse_sample_id(sample_cols), sample_cols, "count column names")
  col.group
}

rgse_qc_mds_pages <- function(lcpm2_no_log, lcpm2, targets, col.group) {
  par(mar = c(5, 4, 4, 2))
  z <- plotMDS(lcpm2_no_log, labels=targets$Name, col=col.group, gene.selection = "pairwise", plot=F)
  edge <- sd(z$x)
  plotMDS(lcpm2_no_log, labels=targets$Name, col=col.group, gene.selection = "pairwise",xlim=c(min(z$x)-edge,max(z$x) + edge))
  abline(h = 0, v = 0, col = "lightgray", lty = "dashed")
  title(main="MDS-PCoA Sample Names Norm")

  z <- plotMDS(lcpm2_no_log, labels=targets$Filename, col=col.group, gene.selection = "pairwise", plot=F)
  edge <- sd(z$x)
  plotMDS(lcpm2_no_log, labels=targets$Filename, col=col.group, gene.selection = "pairwise",xlim=c(min(z$x)-edge,max(z$x) + edge))
  abline(h = 0, v = 0, col = "lightgray", lty = "dashed")
  title(main="MDS-PCoA Sample Names Norm")

  z <- plotMDS(lcpm2, labels=targets$Name, col=col.group, gene.selection = "pairwise", plot=F)
  edge <- sd(z$x)
  plotMDS(lcpm2, labels=targets$Name, col=col.group, gene.selection = "pairwise",xlim=c(min(z$x)-edge,max(z$x) + edge))
  abline(h = 0, v = 0, col = "lightgray", lty = "dashed")
  title(main="MDS-PCoA Sample Names log2 Norm")

  z <- plotMDS(lcpm2, labels=targets$Filename, col=col.group, gene.selection = "pairwise", plot=F)
  edge <- sd(z$x)
  plotMDS(lcpm2, labels=targets$Filename, col=col.group, gene.selection = "pairwise",xlim=c(min(z$x)-edge,max(z$x) + edge))
  abline(h = 0, v = 0, col = "lightgray", lty = "dashed")
  title(main="MDS-PCoA Sample Names log2 Norm")
  z
}

rgse_qc_pca_pages <- function(lcpm2, targets, col.group) {
  data_pca <- as.data.frame(t(lcpm2))
  rownames(data_pca) <- targets$Name
  data_pca.PC = prcomp(data_pca)
  data_pca$Type <- targets$Type
  data_pca$Filename <- targets$Filename
  data_pca$Name <- targets$Name
  print(suppressWarnings(autoplot(data_pca.PC,label=T,data=data_pca,colour=col.group,label.size=3,label.repel=T) + theme_minimal() + ggtitle("PCA (log2-CPM)")))

  rownames(data_pca) <- data_pca$Filename
  print(suppressWarnings(autoplot(data_pca.PC,label=T,data=data_pca,colour=col.group,label.size=3,label.repel=T) + theme_minimal() + ggtitle("PCA (log2-CPM)")))
  data_pca.PC
}

rgse_qc_dendrogram_pages <- function(x2, label, col.group) {
  leaf_colours <- function(hc) {
    cols <- unname(col.group[hc$labels[hc$order]])
    cols[is.na(cols)] <- "black"
    cols
  }
  par(mfrow=c(1,1), mar=c(8, 4, 4, 2),col.main="royalblue4", col.lab="royalblue4", col.axis="royalblue4", bg="white", fg="royalblue4", font=2, cex.axis=0.6, cex.main=0.8)
  pr.hc.c <- hclust(na.omit(dist(t(cpm(x2$counts,log=F)),method = "euclidean")))
  pr.hc.c$labels <- rgse_sample_id(pr.hc.c$labels)
  plot(pr.hc.c, xlab="Sample Distance",main=paste("Hierarchical Clustering of normalized counts all genes from samples of ", label, sep=""), cex=0.5)

  suppressWarnings(print(ggdendrogram(pr.hc.c, rotate = FALSE, theme_dendro=F) + theme_minimal() + theme(axis.text.x = element_text(face="bold", color=leaf_colours(pr.hc.c))) +
    labs(title=paste("Hierarchical Clustering of normalized counts from samples of ", label, sep=""), y="Height",x="Samples") + ggpubr::rotate_x_text() + ylim(c(min(pr.hc.c$height),tail(sort(pr.hc.c$height),2)[1]))))

  par(mfrow=c(1,1), mar=c(8, 4, 4, 2),col.main="royalblue4", col.lab="royalblue4", col.axis="royalblue4", bg="white", fg="royalblue4", font=2, cex.axis=0.6, cex.main=0.8)
  pr.hc.c <- hclust(na.omit(dist(t(cpm(x2$counts,log=T)),method = "euclidean")))
  pr.hc.c$labels <- rgse_sample_id(pr.hc.c$labels)
  plot(pr.hc.c, xlab="Sample Distance",main=paste("Hierarchical Clustering of log2 normalized counts all genes from samples of ", label, sep=""), cex=0.5)

  suppressWarnings(print(ggdendrogram(pr.hc.c, rotate = FALSE, theme_dendro=F) + theme_minimal() + theme(axis.text.x = element_text(face="bold", color=leaf_colours(pr.hc.c))) +
    labs(title=paste("Hierarchical Clustering of normalized counts from samples of ", label, sep=""), y="Height",x="Samples") + ggpubr::rotate_x_text() + ylim(c(min(pr.hc.c$height),tail(sort(pr.hc.c$height),2)[1]))))
}
