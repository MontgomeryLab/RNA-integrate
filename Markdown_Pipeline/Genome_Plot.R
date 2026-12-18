# ============================================================
# Genome plot functions (used by DESeq2_Report.Rmd)
# ============================================================
# log2 fold change of each gene at its position along each chromosome, one plotly panel per chromosome.
# Everything a plot needs is passed in as arguments, so these functions can be used outside DESeq2_Report.
# Needs: plotly (plot_ly, add_bars, layout, subplot) and magrittr's %>%, loaded by the calling report.
#
# Gene coordinates come from a GTF. Only its "gene" rows are used, so a gene-rows-only GTF such as
# pasha_upload/annotation/WS279_gene_coordinates.gtf (1.9 MB, chr / start / end / strand / gene_id) gives the same
# plot as the full annotation GTF (150 MB for WS279).
#
#   gtf_genes   <- genome_read_gtf("WS279_gene_coordinates.gtf")
#   chromosomes <- genome_select_chromosomes("I,II,III,IV,V,X", gtf_genes)
#   coords      <- genome_match_coords(gene_ids, gtf_genes)
#   genome_plot(res, coords, chromosomes, genome_chr_lengths(gtf_genes), ...)


# ---- One value of a GTF attribute column (e.g. gene_id "WBGene00000001") ----
gtf_attr <- function(attrs, key) {
  out <- rep(NA_character_, length(attrs))
  hit <- grepl(paste0(key, ' "'), attrs, fixed = TRUE)
  out[hit] <- sub(paste0('.*', key, ' "([^"]+)".*'), "\\1", attrs[hit])
  out
}


# ---- Gene coordinates from a GTF, one row per gene ----
# Uses "gene" rows when the GTF has them; otherwise spans all rows of each gene
genome_read_gtf <- function(gtf_file) {

  if (!file.exists(gtf_file)) {
    stop("GTF file not found: ", gtf_file, call. = FALSE)
  }

  gtf_lines <- readLines(gtf_file)
  gtf_lines <- gtf_lines[!startsWith(gtf_lines, "#")]
  gtf_fields <- strsplit(gtf_lines, "\t", fixed = TRUE)
  rm(gtf_lines)

  gtf_type <- vapply(gtf_fields, `[`, "", 3)
  if (any(gtf_type == "gene")) {
    gtf_fields <- gtf_fields[gtf_type == "gene"]
  }

  gtf_df <- data.frame(
    gene_id = gtf_attr(vapply(gtf_fields, `[`, "", 9), "gene_id"),
    gene_name = gtf_attr(vapply(gtf_fields, `[`, "", 9), "gene_name"),
    chr = vapply(gtf_fields, `[`, "", 1),
    start = as.integer(vapply(gtf_fields, `[`, "", 4)),
    end = as.integer(vapply(gtf_fields, `[`, "", 5)),
    strand = vapply(gtf_fields, `[`, "", 7),
    stringsAsFactors = FALSE
  )
  rm(gtf_fields, gtf_type)

  # ---- One row per gene (start / end span all of its rows) ----
  gtf_df <- gtf_df[!is.na(gtf_df$gene_id), ]
  gene_start <- tapply(gtf_df$start, gtf_df$gene_id, min)
  gene_end <- tapply(gtf_df$end, gtf_df$gene_id, max)
  gtf_df <- gtf_df[!duplicated(gtf_df$gene_id), ]
  gtf_df$start <- as.integer(gene_start[gtf_df$gene_id])
  gtf_df$end <- as.integer(gene_end[gtf_df$gene_id])

  gtf_df
}


# ---- Chromosomes to plot ("I,II,III" -> c("I", "II", "III"); "" = all in the GTF) ----
genome_select_chromosomes <- function(chromosomes, gtf_genes) {

  chrs <- trimws(strsplit(chromosomes, ",")[[1]])
  chrs <- chrs[chrs != ""]
  if (length(chrs) == 0) {
    chrs <- unique(gtf_genes$chr)
  }
  if (!all(chrs %in% gtf_genes$chr)) {
    stop("genome_chromosomes not found in the GTF: ",
         paste(setdiff(chrs, gtf_genes$chr), collapse = ", "), call. = FALSE)
  }

  chrs
}


# ---- Chromosome lengths (end of the last gene on each) ----
genome_chr_lengths <- function(gtf_genes) {
  tapply(gtf_genes$end, gtf_genes$chr, max)
}


# ---- Match genes to coordinates (gene ID, then unique gene name) ----
# Returns one row per id (chr, start, end, strand), NA for ids not in the GTF
genome_match_coords <- function(ids, gtf_genes) {

  coord_row <- match(ids, gtf_genes$gene_id)
  unique_names <- gtf_genes$gene_name[!is.na(gtf_genes$gene_name) & !duplicated(gtf_genes$gene_name) &
                                      !duplicated(gtf_genes$gene_name, fromLast = TRUE)]
  by_name <- is.na(coord_row) & ids %in% unique_names
  coord_row[by_name] <- match(ids[by_name], gtf_genes$gene_name)

  coords <- gtf_genes[coord_row, c("chr", "start", "end", "strand")]
  rownames(coords) <- ids

  coords
}


# ---- Genome plot for one contrast ----
# res:          DESeq2 results (rownames = gene ids; log2FoldChange, padj)
# coords:       genome_match_coords() for those ids
# chromosomes:  genome_select_chromosomes(); chr_len: genome_chr_lengths()
# mean1, mean2: mean normalized count per gene in group1 / group2 (named by gene id)
# gene_names:   display name per gene id; gene_classes: class per gene id, or NULL
genome_plot <- function(res, coords, chromosomes, chr_len, mean1, mean2, group1, group2,
                        gene_names, gene_classes = NULL, p_value_threshold = 0.05, title = "") {

  # ---- Genes with coordinates on the selected chromosomes ----
  g <- data.frame(
    id = rownames(res),
    log2FoldChange = res$log2FoldChange,
    padj = res$padj,
    mean1 = mean1[rownames(res)],
    mean2 = mean2[rownames(res)],
    coords[rownames(res), ],
    stringsAsFactors = FALSE
  )
  g <- g[g$chr %in% chromosomes & !is.na(g$log2FoldChange), ]

  g$sig <- !is.na(g$padj) & g$padj < p_value_threshold
  g$mid <- (g$start + g$end) / 2

  # ---- Hover text ----
  fold_change <- ifelse(g$log2FoldChange >= 0, 2 ^ g$log2FoldChange, -1 / (2 ^ g$log2FoldChange))
  g$hover <- paste0(
    "<b>", gene_names[g$id], "</b>",
    ifelse(gene_names[g$id] != g$id, paste0("<br>", g$id), ""),
    if (!is.null(gene_classes)) paste0("<br>Class: ", gene_classes[g$id]) else "",
    "<br>Chr ", g$chr, ":", format(g$start, big.mark = ",", trim = TRUE),
    "-", format(g$end, big.mark = ",", trim = TRUE), " (", g$strand, ")",
    "<br>log2FC: ", round(g$log2FoldChange, 3),
    "<br>Fold change: ", round(fold_change, 3),
    "<br>padj: ", ifelse(is.na(g$padj), "NA", signif(g$padj, 3)),
    "<br>Mean ", group1, ": ", round(g$mean1, 1),
    "<br>Mean ", group2, ": ", round(g$mean2, 1)
  )

  # ---- One panel per chromosome ----
  panels <- lapply(chromosomes, function(chrom) {

    len <- unname(chr_len[chrom])
    chr_genes <- g[g$chr == chrom, ]
    chr_genes$w <- pmax(chr_genes$end - chr_genes$start, max(len * 0.002, 30000))
    sig_genes <- chr_genes[chr_genes$sig, ]
    ns_genes <- chr_genes[!chr_genes$sig, ]
    ticks <- seq(0, len, by = if (len > 2e7) 5e6 else 2e6)

    plot_ly(height = 280 * length(chromosomes), width = 1000) %>%
      # not significant genes behind, light grey
      add_bars(data = ns_genes, x = ~mid, y = ~log2FoldChange, width = ~w,
               marker = list(color = "#D3D3D3", opacity = 0.6, line = list(width = 0)),
               text = ~hover, hoverinfo = "text", textposition = "none", showlegend = FALSE) %>%
      add_bars(data = sig_genes, x = ~mid, y = ~log2FoldChange, width = ~w,
               marker = list(color = ifelse(sig_genes$log2FoldChange > 0, "#D6604D", "#4393C3"),
                             opacity = 0.85, line = list(width = 0)),
               text = ~hover, hoverinfo = "text", textposition = "none", showlegend = FALSE) %>%
      layout(
        xaxis = list(range = c(0, len * 1.01), tickvals = ticks, ticktext = paste0(ticks / 1e6, " Mb"),
                     zeroline = FALSE, showgrid = FALSE),
        yaxis = list(title = "log₂FC", zeroline = TRUE, zerolinecolor = "black", showgrid = FALSE),
        annotations = list(list(
          text = paste0("<b>Chr ", chrom, "</b>  —  padj < ", p_value_threshold, ": ", nrow(sig_genes),
                        " (", sum(sig_genes$log2FoldChange > 0), " up / ", sum(sig_genes$log2FoldChange < 0), " down)",
                        "  |  not significant: ", nrow(ns_genes)),
          xref = "paper", yref = "paper", x = 0, y = 1, xanchor = "left", yanchor = "bottom",
          showarrow = FALSE, font = list(size = 13)))
      )
  })

  subplot(panels, nrows = length(chromosomes), shareX = FALSE, titleY = TRUE, margin = c(0, 0, 0.035, 0.035)) %>%
    layout(
      bargap = 0, hovermode = "closest", barmode = "overlay",
      title = list(text = paste0("<b>", title, " ", group2, " vs ", group1, " Genome Plot</b>"),
                   x = 0, xanchor = "left"),
      margin = list(t = 90, l = 70, r = 30, b = 40)
    )
}
