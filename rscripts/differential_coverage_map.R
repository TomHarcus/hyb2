#!/usr/bin/env Rscript
# Differential contact map from DESeq_run.R output: every tested 10x10-nt cell coloured
# by -log10(adjusted p), capped at 2, red = enriched in the first condition, blue =
# enriched in the second (signed logpadj: positive = first condition).
# Usage: differential_coverage_map.R <map.txt: x y logpadj log2FoldChange padj> <out.pdf> [cond1] [cond2]
library(ggplot2)
library(data.table)
args <- commandArgs(trailingOnly = TRUE)
INPUT <- as.character(args[1])
OUTPUT <- as.character(args[2])
COND1 <- if (length(args) >= 3) as.character(args[3]) else "condition 1"
COND2 <- if (length(args) >= 4) as.character(args[4]) else "condition 2"
CAP <- 2

data <- data.table::fread(INPUT, header=TRUE, sep="\t")
data$count2 <- pmax(pmin(data$logpadj, CAP), -CAP)
lim <- if (nrow(data) > 0) max(max(data$x), max(data$y)) + 10 else 10

dcm <- ggplot(data, aes(x, y)) +
  geom_tile(aes(fill=count2), show.legend=TRUE, na.rm=TRUE) +
  guides(fill = guide_colourbar(barwidth = 0.5, barheight = 10, ticks.colour = "black",
                                title = "-log10 adjusted p", title.position = "right",
                                title.theme = element_text(angle = 270, size = 9.5), title.vjust = 0, title.hjust = 0.5,
                                label.position = "left", label.theme = element_text(angle = 270, size = 9), label.vjust = 0, label.hjust = 0.5)) +
  scale_fill_gradientn(colours=c("blue", "white", "red"), limits=c(-CAP, CAP), breaks=c(-CAP, 0, CAP), labels=c(CAP, 0, CAP)) +
  theme_bw() + theme(aspect.ratio = 1) +
  labs(title = paste0("red: enriched in ", COND1), subtitle = paste0("blue: enriched in ", COND2), x="Arm 1 (nt)", y="Arm 2 (nt)") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, lim)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, lim)) +
  theme(plot.title=element_text(size=10, color="red"), plot.subtitle=element_text(size=10, color="blue")) +
  theme(text=element_text(size=9.5), axis.text=element_text(size=9)) +
  theme(panel.grid.minor = element_blank(), axis.text.y = element_text(angle = 90, vjust = 0, hjust = 0.5)) +
  theme(plot.margin = unit(c(0.1, 0, 0, 0), "cm"))
ggsave(filename = OUTPUT, plot = dcm, units = "cm", height = 17, width = 18)
