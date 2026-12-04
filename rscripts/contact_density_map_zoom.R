#!/usr/bin/env Rscript
# only ggplot2 and data.table: the datasets are drawn side by side with facet_wrap
# (dplyr was loaded but unused; gridExtra was used only to arrange the panels)
library(ggplot2)
library(data.table)

# Input command line arguments
args <- commandArgs(trailingOnly = TRUE)

# Parse numeric limits from the first four arguments
x1 <- as.integer(args[1])
x2 <- as.integer(args[2])
y1 <- as.integer(args[3])
y2 <- as.integer(args[4])
LIMIT <- as.numeric(args[5])

# Remaining arguments are the directories for .forTable.txt files
input_dirs <- args[6:length(args)]  # Capture all remaining arguments

# List files for reading
input <- unlist(lapply(input_dirs, function(dir) {
  for_table_files <- list.files(pattern = '\\.forTable.txt$')
  intersect(for_table_files, list.files(pattern = paste0(args[6:length(args)], collapse = "|")))
}))

# Convert to .contact.txt file names
input <- gsub(pattern = "\\.forTable.txt$", ".contact.txt", input)

# Check if input files exist
if (length(input) == 0) {
  stop("No input files found.")
}

# Read data
data <- lapply(input, function(file) {
  df <- data.table::fread(file, header = TRUE, sep = "\t")
  colnames(df) <- c("x", "y", "count")
  df$ID <- gsub(pattern = "\\.contact.txt$", "", file)
  return(df)
})

# Combine data
all_data <- do.call(rbind.data.frame, data)

# Calculate upper limit for setting contrast
all_data <- na.omit(all_data)  # Remove NAs if any
quant <- quantile(all_data$count, probs = LIMIT)

# One panel per dataset, side by side, sharing the colour scale (upper limit = quantile LIMIT)
all_data$ID <- factor(all_data$ID, levels = unique(all_data$ID))
n_panels <- length(levels(all_data$ID))
com <- ggplot(all_data, aes(x, y)) +
  geom_tile(aes(fill = pmin(count, quant)), show.legend = TRUE, na.rm=TRUE) +
  facet_wrap(~ID, nrow = 1) +
  scale_fill_gradient(name = "chimeras", na.value = "#ffffff", low = "#ffffff", high = "#000000", limits = c(0, ceiling(quant))) +
  theme_bw() + theme(aspect.ratio = 1) +
  labs(x = "3'-5' chimera (nt)", y = "5'-3' chimera (nt)") +
  scale_x_continuous(expand = c(0, 0), limits = c(x1, x2), breaks = c(x1 + 25, x2 - 45), labels = c(x1, x2)) +
  scale_y_continuous(expand = c(0, 0), limits = c(y1, y2), breaks = c(y1 + 25, y2 - 45), labels = c(y1, y2)) +
  theme(panel.grid = element_blank(), axis.title = element_blank()) +
  theme(axis.text = element_text(size = 7)) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5)) +
  theme(strip.background = element_blank(), strip.text = element_text(size = 8))

# Readable filename: the x- and y-coordinate ranges of the zoomed region, with
# separators (was paste0(x1,x2,y1,y2) -> a cryptic run-together like 1260-70230).
ggsave(filename = paste0("contact_zoom_x", x1, "-", x2, "_y", y1, "-", y2, ".pdf"),
       plot = com, units = "cm", height = 8, width = (n_panels * 8))

