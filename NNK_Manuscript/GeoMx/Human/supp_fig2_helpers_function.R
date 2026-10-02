# Helper functions for analysis and plotting

suppressMessages({
    library(limma)
    library(lme4)
    library(lmerTest)
    library(dplyr)
    library(stringr)
    library(readxl)
    library(pheatmap)
    library(openxlsx)
    library(ggplot2)
    library(repr)
    library(RColorBrewer)
    library(ggrepel)
    library(multcomp)
    library(data.table)
    library(ggpubr)
})


#' Plot volcano plot with custom thresholds
plot_volcano <- function(de, 
                         title,
                         log2fc.threshold = 1, 
                         pval.threshold = 0.01, 
                         output.fn = NULL, 
                         width = 9, 
                         height = 7,
                         label_size = 5,
                         axis_text_size = 14,
                         axis_title_size = 16,
                         title_size = 18) {
  options(repr.plot.width = width, repr.plot.height = height)

  de$diffexpressed <- "NO"
  de$diffexpressed[de$log2FC >  log2fc.threshold & de$p.adj < pval.threshold] <- "UP"
  de$diffexpressed[de$log2FC < -log2fc.threshold & de$p.adj < pval.threshold] <- "DOWN"

  de$diffexpressed <- factor(de$diffexpressed, levels = c("DOWN", "NO", "UP"))

  de$delabel <- NA
  de$delabel[de$diffexpressed != "NO"] <- de$Gene[de$diffexpressed != "NO"]

  p1 <- suppressMessages(
    ggplot(de, aes(x = log2FC, y = -log10(p.adj), color = diffexpressed, label = delabel)) +
      geom_point() +
      theme_minimal() +
      geom_text_repel(size = label_size, max.overlaps = 20) +
      scale_color_manual(values = c(DOWN = "blue", NO = "black", UP = "red")) +
      geom_vline(xintercept = c(-log2fc.threshold, log2fc.threshold), col = "red") +
      geom_hline(yintercept = -log10(pval.threshold), col = "red") +
      labs(
        title = title,
        x = expression(log[2]~Fold~Change),
        y = expression(-log[10]~(p.adj))
      ) +
      theme(
        plot.title = element_text(size = title_size, face = "bold", hjust = 0.5),
        axis.title.x = element_text(size = axis_title_size, face = "bold"),
        axis.title.y = element_text(size = axis_title_size, face = "bold"),
        axis.text.x = element_text(size = axis_text_size),
        axis.text.y = element_text(size = axis_text_size),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 14)
      )
  )

  if (!is.null(output.fn)) {
    ggsave(output.fn, plot = p1, width = width, height = height, units = "in")
  }

  return(p1)
}

#' Save plot as PDF and PNG
save_plot <- function(fig, pdf_filename, png_filename) {
  ggsave(pdf_filename, plot = fig, width = 11, height = 7, units = "in")
  ggsave(png_filename, plot = fig, width = 11, height = 7, units = "in", dpi = 300)
}
