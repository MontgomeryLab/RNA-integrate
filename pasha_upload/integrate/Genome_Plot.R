# ============================================================
# Genome plot functions (genome_plot: DESeq2_Report.Rmd and RNA_Integrate.Rmd; genome_plot_overlay: RNA_Integrate.Rmd)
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


# ============================================================
# Genome plot with sRNA overlay (used by RNA_Integrate.Rmd)
# ============================================================
# The mRNA bars of genome_plot(), plus one marker per sRNA -> target pair from the gene table. Each marker is
# placed at its TARGET gene's position, with the sRNA log2 fold change on the same y axis as the mRNA bars, so
# a regulating sRNA and its target can be read at the same locus (opposite signs = inverse change).
# genome_plot() itself is unchanged; this function calls it and adds the marker traces to each chromosome panel.
#
# In the integrative report, the Plot button next to the results-table search box filters this plot to the
# matching pairs (diamonds) and their target genes (bars); see the <script> at the end of RNA_Integrate.Rmd.
#
# srna_pairs: one row per sRNA -> target pair with columns
#             sRNA_ID, sRNA_Name, sRNA_Class, Target_ID, Target_Name,
#             srna_mean, srna_log2FoldChange, srna_padj
# Other arguments: as genome_plot() (mRNA results / coordinates / means for the same contrast)
genome_plot_overlay <- function(res, coords, chromosomes, chr_len, mean1, mean2, group1, group2,
                                gene_names, srna_pairs, gene_classes = NULL,
                                p_value_threshold = 0.05, title = "") {

  # ---- mRNA genome plot (bars) ----
  p <- genome_plot(res, coords, chromosomes, chr_len, mean1, mean2, group1, group2,
                   gene_names, gene_classes = gene_classes,
                   p_value_threshold = p_value_threshold, title = title)

  # ---- sRNA pairs placed at their target's coordinates ----
  s <- data.frame(
    srna_pairs,
    coords[match(srna_pairs$Target_ID, rownames(coords)), c("chr", "start", "end", "strand")],
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  s <- s[!is.na(s$chr) & s$chr %in% chromosomes & !is.na(s$srna_log2FoldChange), ]

  s$sig <- !is.na(s$srna_padj) & s$srna_padj < p_value_threshold
  s$mid <- (s$start + s$end) / 2

  # ---- Search key for the integrative report's Plot button ("sRNA|||mRNA", as in the cosmic / slope plots) ----
  # Empty for pairs that are not in the Integrative Results Tables (a missing sRNA or target statistic),
  # so a search shows only pairs listed in the table
  target_row <- match(s$Target_ID, rownames(res))
  in_table <- !is.na(s$srna_mean) & !is.na(s$srna_padj) &
    !is.na(res$log2FoldChange[target_row]) & !is.na(res$padj[target_row])
  s$key <- ifelse(in_table, paste(s$sRNA_Name, s$Target_Name, sep = "|||"), "")

  # ---- Hover text (paste0 needs at least one row) ----
  s$hover <- character(nrow(s))
  if (nrow(s) > 0) {
    srna_fold_change <- ifelse(s$srna_log2FoldChange >= 0, 2 ^ s$srna_log2FoldChange,
                               -1 / (2 ^ s$srna_log2FoldChange))
    s$hover <- paste0(
      "<b>", s$sRNA_Name, "</b> (sRNA)",
      ifelse(s$sRNA_Name != s$sRNA_ID, paste0("<br>", s$sRNA_ID), ""),
      "<br>Class: ", s$sRNA_Class,
      "<br>sRNA log2FC: ", round(s$srna_log2FoldChange, 3),
      "<br>sRNA fold change: ", round(srna_fold_change, 3),
      "<br>sRNA padj: ", ifelse(is.na(s$srna_padj), "NA", signif(s$srna_padj, 3)),
      "<br>sRNA mean: ", round(s$srna_mean, 1),
      "<br><br>Target: <b>", s$Target_Name, "</b>",
      ifelse(s$Target_Name != s$Target_ID, paste0(" (", s$Target_ID, ")"), ""),
      "<br>Chr ", s$chr, ":", format(s$start, big.mark = ",", trim = TRUE),
      "-", format(s$end, big.mark = ",", trim = TRUE), " (", s$strand, ")"
    )
  }

  # ---- Marker style: significant sRNAs orange, others white (both diamonds, drawn over the bars) ----
  srna_layers <- list(
    list(sig = TRUE, name = paste0("sRNA padj < ", p_value_threshold),
         marker = list(symbol = "diamond", size = 6, color = "#E08214", opacity = 0.8, line = list(color = "black", width = 0.8))),
    list(sig = FALSE, name = "sRNA not significant",
         marker = list(symbol = "diamond", size = 5, color = "white", opacity = 0.8, line = list(color = "#7F7F7F", width = 0.8)))
  )

  # ---- Add markers to each chromosome panel (subplot axes: x/y, x2/y2, ...) ----
  # Empty layers are skipped; each legend entry is shown once, on the first panel that has that layer
  legend_shown <- c(FALSE, FALSE)

  for (k in seq_along(chromosomes)) {

    axis_suffix <- if (k == 1) "" else as.character(k)
    chr_srna <- s[s$chr == chromosomes[k], ]

    for (l in seq_along(srna_layers)) {

      layer <- srna_layers[[l]]
      layer_srna <- chr_srna[chr_srna$sig == layer$sig, ]

      if (nrow(layer_srna) == 0) {
        next
      }

      p <- add_markers(
        p, data = layer_srna, x = ~mid, y = ~srna_log2FoldChange,
        xaxis = paste0("x", axis_suffix), yaxis = paste0("y", axis_suffix),
        marker = layer$marker, name = layer$name, legendgroup = layer$name,
        showlegend = !legend_shown[l], text = ~hover, hoverinfo = "text", customdata = ~key, inherit = FALSE
      )
      legend_shown[l] <- TRUE
    }
  }

  # ---- Keep x axes untitled (add_markers would label them "mid") ----
  untitled_axes <- setNames(rep(list(list(title = "")), length(chromosomes)),
                            paste0("xaxis", c("", seq_along(chromosomes)[-1])))
  p <- do.call(layout, c(list(p), untitled_axes))

  # ---- Title and legend (meta marks this plot for the integrative report's Plot button) ----
  p %>%
    layout(
      meta = "genome_srna_overlay",
      title = list(text = paste0("<b>", title, " ", group2, " vs ", group1,
                                 " Genome Plot (mRNA bars, sRNA at target loci)</b>"),
                   x = 0, xanchor = "left"),
      showlegend = TRUE,
      legend = list(orientation = "h", x = 1, xanchor = "right", y = 1, yanchor = "bottom")
    )
}
