#written by Anna Heck, Oct 16 2025, Superbugs, DE in DESeq2
#libraries
library(edgeR)
library(readr)
library(variancePartition)
library(pheatmap)
library(DESeq2)
library(tidyverse)
library(dplyr)
library(RColorBrewer)
library("gridExtra")
library("apeglm")


#setwd
setwd("~/R_projects/Superbugs/")


#loading in data
load("~/R_projects/Superbugs/.RData")


#change the following two after making data folder
metaData<-as.data.frame(read.csv("data/design.csv", header = T))
countData<-as.data.frame(read.delim("data/RefSeq_Salmon_merged_gene_counts.tsv",sep = '\t', header = T))

#reformat metadata
metaData$Group <- as.factor(x = metaData$Group)
metaData$Group <- relevel(x = metaData$Group, ref = "WT")

#filter low count genes
count_Data<- column_to_rownames(countData, var = "gene_id")
countData<- column_to_rownames(countData, var = "gene_id")
counts<- countData[,-1]
for (i in colnames(counts)){counts[,i]<-as.integer(counts[,i])}

#filter low epxression
genesToKeep<-filterByExpr(y = counts, group = metaData$Group)
counts <- counts[genesToKeep,]
dim(countData)
dim(counts)


#normalization
dds <- DESeqDataSetFromMatrix(countData = counts, colData = metaData, design = ~ Group)
dds = DESeq(dds)

#Dispersion plot
plotDispEsts(dds)

#PCA
vsdCounts <- vst(dds, blind = FALSE)
pcaData <- plotPCA(vsdCounts, intgroup=c("Group"), returnData=TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
ggplot(pcaData, aes(PC1, PC2, color=Group)) + geom_point(size=3) + geom_text(label=rownames(pcaData), nudge_x = 0.25, nudge_y = 1.75, size = 3, , check_overlap = F) + xlab(paste0("PC1: ", percentVar[1], "% variance")) + ylab(paste0("PC2: ",percentVar[2], "% variance")) + coord_fixed() + theme_bw()

#calling results
C2_Res<-na.omit(results(dds, contrast = c("Group", "C2", "WT")))
C33_Res<-na.omit(results(dds, contrast = c("Group", "C33", "WT")))
C2_Res

#C2 filtering
sig.C2<- C2_Res[C2_Res$padj <= 0.05,]
lfc.C2<- sig.C2[abs(sig.C2$log2FoldChange) >=2,]

#C33 filtering
sig.C33<- C33_Res[C33_Res$padj <= 0.05,]
lfc.C33<- sig.C33[abs(sig.C33$log2FoldChange) >=2,]


#LFC shrinkage
C2.ape <- na.omit(lfcShrink(dds, coef = "Group_C2_vs_WT", type = "apeglm"))
C33.ape <-na.omit(lfcShrink(dds, coef = "Group_C33_vs_WT", type = "apeglm"))

#Volcano Plots
source("../../Downloads/NoLabfancy_volcano_plot.R")
do.call(grid.arrange, c(volcanoList, ncol = 2))

#heat maps
vsd.counts<- assay(vsdCounts)
C2.genes <- rownames(lfc.C2)
C33.genes <-rownames(lfc.C33)
annDF <- data.frame(Group = c("Wildtype","Wildtype","Wildtype","Wildtype","\u0394LpxA","\u0394LpxA","\u0394LpxA","\u0394LpxA","\u0394LpxC","\u0394LpxC","\u0394LpxC","\u0394LpxC"))
rownames(annDF) <- colnames(counts)
annColors <- list(Group = c("Wildtype" = "red","\u0394LpxA" = "green","\u0394LpxC" = "pink"))
HMList<- list()
HMList[["C2"]]<-pheatmap(as.data.frame(vsd.counts[C2.genes,]),
                         cluster_rows=T, cluster_cols=T,
                         scale="row",
                         cellwidth = 8,
                         show_rownames=F,
                         show_colnames = TRUE,
                         annotation_col = annDF,
                         cutree_cols = 3,
                         annotation_colors = annColors,
                         fontsize = 7,
                         color = colorRampPalette(c("navy","blue", "white","gold", "#926C15"))(100),
                         main = "C2 DEGs")$gtable
HMList[["C33"]]<-pheatmap(as.data.frame(vsd.counts[C33.genes,]),
                          cluster_rows=T, cluster_cols=T,
                          scale="row",
                          cellwidth = 8,
                          show_rownames=F,
                          annotation_col = annDF,
                          cutree_cols = 3,
                          annotation_colors = annColors,                          
                          show_colnames = TRUE,
                          fontsize = 7,
                          color = colorRampPalette(c("navy","blue", "white","gold", "#926C15"))(100),
                          main = "C33 DEGs")$gtable
