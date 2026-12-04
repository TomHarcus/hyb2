#!/usr/bin/env Rscript
library("DESeq2")
#parsing command line options
args <- commandArgs(trailingOnly = TRUE)
TABLE <- as.character(args[1])
NAMES <- as.character(args[2])
MIN <- as.numeric(args[3])
# optional: tab-separated "sample<TAB>library size" (reads for the focal RNA); when given,
# these set the size factors instead of DESeq2's median-of-ratios over contact cells
SIZES <- if (length(args) >= 4) as.character(args[4]) else NA
ALPHA <- 0.05   # significance level; also the cut-off hyb2 uses for significant cells

#read files
countData <- read.table( TABLE, header=TRUE, sep="\t", na.strings="NA", dec=".", strip.white=TRUE, comment.char="", row.names=1 )
colData <- read.table( NAMES, header=FALSE, sep="\t", na.strings="NA", dec=".", strip.white=TRUE, comment.char="", row.names=1 )

#ensure countData and colData contain the same IDs
countData2 <- as.data.frame(countData[,(which(colnames(countData)[]==rownames(colData)[1]))])
for (i in 2:nrow(colData)) {
  match_count <- countData[,(which(colnames(countData)[]==rownames(colData)[i]))]
  countData2 <- cbind(countData2,match_count)
}
rownames(countData2) <- rownames(countData)
colnames(countData2) <- rownames(colData)

#ensure data read as integers
for (i in 1:ncol(countData2)) {
  countData2[,i] <- as.integer(as.character(countData2[,i]))
}
countData2[is.na(countData2)] <- 0

#DESeq2
colnames(colData)<-c("conditions")
all(rownames(colData) %in% colnames(countData2))
all(rownames(colData) == colnames(countData2))
dds <- DESeqDataSetFromMatrix(countData = round(countData2), colData = colData, design = ~ conditions)
dds <- dds[ rowSums(counts(dds)) > MIN, ]
if (!is.na(SIZES)) {
  lib <- read.table(SIZES, header=FALSE, sep="\t", row.names=1, comment.char="")
  lib <- as.numeric(lib[colnames(dds), 1])
  if (any(is.na(lib)) || any(lib <= 0)) stop("library sizes missing or zero for some samples")
  sizeFactors(dds) <- lib / exp(mean(log(lib)))
}
dds<-DESeq(dds)
# Read the condition names from the input table rather than hardcoding
# 'condition_one'/'condition_two' -- the user chooses what to call them.
# log2FC is reported for the first condition relative to the second (order of
# first appearance in the table).
conds <- unique(colData[["conditions"]])
if (length(conds) != 2) {
  stop(sprintf("DESeq comparison needs exactly 2 conditions, found %d: %s",
               length(conds), paste(conds, collapse=", ")))
}
# alpha must match the significance cut-off: DESeq2's independent filtering removes
# low-count cells so as to maximise discoveries at this alpha (the legacy 0.01 with a
# 0.05 cut-off disabled the filtering whenever nothing passed 0.01)
res<-results(dds, contrast=c("conditions", conds[1], conds[2]), alpha=ALPHA)
write.table(file=paste0("DESeq_",(gsub(pattern="\\.table.txt$","",TABLE)),".txx"), res[order(res$padj),], sep="\t")
