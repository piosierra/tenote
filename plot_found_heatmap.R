#!/usr/bin/env Rscript
# plot_found_heatmap.R -- how much of a RepeatMasker annotation tenote finds,
# as a 2D grid of RM hit length x RM divergence.
#
# Usage:
#   Rscript plot_found_heatmap.R -t PREFIX.te.tsv -r genome.fa.out -o found.png [options]
#
# Each cell holds the RepeatMasker TE hits of that length and divergence
# (% divergence from the consensus, column 2 of the .out) and shows the
# percentage of them that tenote finds:
#   --metric bp     % of the cell's RM bases covered by a tenote TE (default)
#   --metric hits   % of the cell's RM hits covered >= 50% by a tenote TE
#   --same-family   count coverage only by a tenote hit of the same family
# Below the percentage: number of RM hits and Mb in the cell.  A margin row and
# column give the totals per length bin and per divergence bin.
# Simple_repeat / Low_complexity / Satellite lines of the .out are ignored
# (as in benchmark_vs_rm.R).  A table of the grid is written as <out>.tsv.
#
# A second plot, <out>_missed.png (or .pdf), shows where tenote's misses are:
# each box holds its share of everything tenote missed (RM bases not covered,
# or with --metric hits RM hits not found), so the boxes add up to 100%.
# Colour runs from 0 to the largest box; the row/column totals are drawn at
# the darkest colour.  The totals also give the miss rate of the whole row or
# column: what tenote missed of the RepeatMasker bases (or hits) in it.
#
# Options:
#   -t, --tenote FILE   tenote PREFIX.te.tsv
#   -r, --rm FILE       RepeatMasker .out (may be gzipped)
#   -o, --out FILE      .png or .pdf
#   --metric bp|hits    (default bp)
#   --same-family
#   --len-breaks LIST   comma-separated upper bounds of the length bins
#                       (default 50,100,200,500,1000,2000,5000)
#   --div-breaks LIST   upper bounds of the divergence bins, %
#                       (default 5,10,15,20,25,30,35)
#   --title TEXT

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
get_script_dir <- function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 0) getwd() else dirname(normalizePath(f))
}
source(file.path(get_script_dir(), "R", "bench.R"))
msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

parse_args <- function(a) {
  o <- list(metric = "bp", same_family = FALSE,
            len_breaks = "50,100,200,500,1000,2000,5000",
            div_breaks = "5,10,15,20,25,30,35", title = NULL)
  key <- c("-t" = "tenote", "--tenote" = "tenote", "-r" = "rm", "--rm" = "rm",
           "-o" = "out", "--out" = "out", "--metric" = "metric",
           "--len-breaks" = "len_breaks", "--div-breaks" = "div_breaks", "--title" = "title")
  i <- 1
  while (i <= length(a)) {
    if (a[i] %in% c("-h", "--help")) {
      l <- readLines(file.path(get_script_dir(), "plot_found_heatmap.R"))
      cat(sub("^# ?", "", l[2:(which(!grepl("^#", l))[1] - 1)]), sep = "\n"); quit(status = 0)
    }
    if (a[i] == "--same-family") { o$same_family <- TRUE; i <- i + 1; next }
    if (!a[i] %in% names(key)) stop("unknown option ", a[i])
    o[[key[[a[i]]]]] <- a[i + 1]; i <- i + 2
  }
  for (k in c("tenote", "rm", "out")) if (is.null(o[[k]])) stop("missing --", k, " (see --help)")
  if (!o$metric %in% c("bp", "hits")) stop("--metric must be bp or hits")
  o
}

bin_labels <- function(br, unit = "") {
  lo <- c(0, br); hi <- c(br, Inf)
  lab <- ifelse(is.finite(hi), paste0(lo + (unit == ""), "-", hi), paste0(">", lo))
  if (unit == "%") lab <- ifelse(is.finite(hi), paste0(lo, "-", hi), paste0(">", lo))
  lab
}

main <- function() {
  o <- parse_args(commandArgs(TRUE))
  rm_file <- o$rm
  if (grepl("\\.gz$", rm_file)) {
    tmp <- tempfile(fileext = ".out"); system2("gzip", c("-dc", shQuote(rm_file)), stdout = tmp)
    rm_file <- tmp
  }
  rm <- read_rm_out(rm_file)
  tool <- read_tool_out(o$tenote)
  msg(sprintf("RepeatMasker: %d TE hits (%.1f Mb); tenote: %d TE hits", nrow(rm),
              sum(as.numeric(rm$qe - rm$qs)) / 1e6, nrow(tool)))
  common <- intersect(unique(rm$chrom), unique(tool$chrom))
  if (length(common) == 0) stop("no sequence names in common between the two files")

  # bases of each RM hit covered by tenote (union of tenote hits, so no double counting)
  rm[, row := .I]
  cover <- function(t) {
    U <- union_iv(t)
    ov <- pair_overlap(rm, U[, .(chrom, qs, qe, te_name = "", te_class = "")])
    c <- numeric(nrow(rm)); s <- ov[, .(c = sum(ol)), by = a_row]; c[s$a_row] <- s$c
    c
  }
  if (o$same_family) {
    cov <- numeric(nrow(rm))
    fams <- intersect(unique(rm$te_name), unique(tool$te_name))
    tl <- split(tool, by = "te_name"); rl <- split(rm, by = "te_name")
    for (f in fams) {
      r <- rl[[f]]; U <- union_iv(tl[[f]])
      ov <- pair_overlap(r, U[, .(chrom, qs, qe, te_name = "", te_class = "")])
      s <- ov[, .(c = sum(ol)), by = a_row]
      cov[r$row[s$a_row]] <- s$c
    }
  } else cov <- cover(tool)
  rm[, len := qe - qs]
  rm[, covered := pmin(cov, len)]

  lb <- as.numeric(strsplit(o$len_breaks, ",")[[1]])
  db <- as.numeric(strsplit(o$div_breaks, ",")[[1]])
  len_lab <- bin_labels(lb); div_lab <- bin_labels(db, "%")
  rm[, len_bin := factor(len_lab[findInterval(len, lb, left.open = TRUE) + 1], levels = len_lab)]
  rm[, div_bin := factor(div_lab[findInterval(pdiv, db, left.open = TRUE) + 1], levels = div_lab)]

  hit_found <- function(x) x$covered / x$len >= 0.5
  agg <- function(x) x[, .(hits = .N, mb = sum(as.numeric(len)) / 1e6,
                           pct = if (o$metric == "bp") 100 * sum(as.numeric(covered)) / sum(as.numeric(len))
                                 else 100 * mean(covered / len >= 0.5),
                           # what tenote missed in the cell: bases, or hits not found
                           miss_mb = sum(as.numeric(len - covered)) / 1e6,
                           miss_hits = sum(covered / len < 0.5))]
  cells <- rm[, agg(.SD), by = .(len_bin, div_bin)]
  rowm <- rm[, agg(.SD), by = .(len_bin)][, div_bin := "all"]
  colm <- rm[, agg(.SD), by = .(div_bin)][, len_bin := "all"]
  tot <- agg(rm)[, `:=`(len_bin = "all", div_bin = "all")]
  g <- rbind(cells, rowm, colm, tot, use.names = TRUE)
  g[, len_bin := factor(len_bin, levels = c(len_lab, "all"))]
  g[, div_bin := factor(div_bin, levels = c(div_lab, "all"))]
  g[, margin := len_bin == "all" | div_bin == "all"]
  setorder(g, div_bin, len_bin)
  # share of everything missed that falls in each box (bp or hits, as --metric)
  g[, missed := if (o$metric == "bp") miss_mb else miss_hits]
  g[, pct_missed := if (tot[[if (o$metric == "bp") "miss_mb" else "miss_hits"]] > 0)
                      100 * missed / tot[[if (o$metric == "bp") "miss_mb" else "miss_hits"]] else 0]

  base <- sub("\\.(png|pdf)$", "", o$out, ignore.case = TRUE)
  ext <- if (grepl("\\.pdf$", o$out, ignore.case = TRUE)) ".pdf" else ".png"
  out2 <- paste0(base, "_missed", ext)
  dir.create(dirname(o$out), showWarnings = FALSE, recursive = TRUE)
  fwrite(g[, .(divergence = div_bin, length = len_bin, rm_hits = hits,
               rm_mb = round(mb, 3), pct_found = round(pct, 1),
               missed_hits = miss_hits, missed_mb = round(miss_mb, 3),
               pct_of_all_missed = round(pct_missed, 2), miss_rate = round(100 - pct, 1))],
         paste0(base, ".tsv"), sep = "\t")

  fam <- if (o$same_family) " (same family)" else ""
  what <- paste0(if (o$metric == "bp") "% of RepeatMasker bases covered by tenote"
                 else "% of RepeatMasker hits covered >= 50% by tenote", fam)
  what2 <- paste0(if (o$metric == "bp") "Where tenote's missed RepeatMasker bases are: % of all missed bases"
                  else "Where tenote's missed RepeatMasker hits are: % of all missed hits", fam,
                  if (o$metric == "bp") ".  Totals: also the miss rate, missed / RepeatMasker bases of that row or column"
                  else ".  Totals: also the miss rate, missed / RepeatMasker hits of that row or column")
  fmt_mb <- function(mb) ifelse(mb >= 10, sprintf("%.0f", mb), ifelse(mb >= 0.1, sprintf("%.1f", mb), sprintf("%.2f", mb)))
  fmt_n <- function(n) format(n, big.mark = ",", trim = TRUE)
  fmt_pct <- function(x) ifelse(x > 0 & x < 0.5, "<1%", sprintf("%.0f%%", x))

  draw <- function(fill, limits, ramp, legend, lab, title, file) {
    d <- copy(g)
    d[, val := fill]
    d[, lab := lab]
    # ink by how dark the fill is (position on the ramp)
    d[, ink := ifelse(pmin(val, limits[2]) / limits[2] > 0.55, "white", "#1f1f1f")]
    p <- ggplot(d, aes(len_bin, div_bin)) +
      geom_tile(aes(fill = val), colour = "white", linewidth = 1.2) +
      geom_tile(data = d[margin == TRUE], fill = NA, colour = "#5c5c5c", linewidth = 0.4,
                width = 0.94, height = 0.94) +
      geom_text(aes(label = lab, colour = ink), size = 2.7, lineheight = 0.9) +
      scale_colour_identity() +
      scale_fill_gradientn(colours = ramp, limits = limits, name = legend,
                           oob = scales::squish) +
      geom_vline(xintercept = length(len_lab) + 0.5, colour = "#5c5c5c", linewidth = 0.5) +
      geom_hline(yintercept = length(div_lab) + 0.5, colour = "#5c5c5c", linewidth = 0.5) +
      scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
      labs(x = "RepeatMasker hit length (bp)", y = "RepeatMasker divergence from consensus (%)",
           title = if (is.null(o$title)) title else o$title,
           subtitle = if (is.null(o$title)) sprintf("%s vs %s; 'all' = totals of the row / column",
                                                    basename(o$tenote), basename(o$rm))
                      else title) +
      theme_minimal(base_size = 11) +
      theme(panel.grid = element_blank(), axis.ticks = element_blank(),
            plot.title = element_text(face = "bold"),
            plot.subtitle = element_text(colour = "#5c5c5c"),
            legend.key.height = unit(1.6, "cm"))
    w <- 1.1 * (length(len_lab) + 1) + 2.6; h <- 0.75 * (length(div_lab) + 1) + 1.6
    ggsave(file, p, width = w, height = h, dpi = 200, bg = "white")
  }

  # 1. % found (blue ramp, 0-100)
  draw(g$pct, c(0, 100),
       c("#f2f6fb", "#c9dbef", "#93b8e0", "#5b91cc", "#2f6db3", "#17498a", "#0b2d5c"),
       "% found",
       sprintf("%.0f%%\n%s hits\n%s Mb", g$pct, fmt_n(g$hits), fmt_mb(g$mb)),
       what, o$out)
  # 2. share of all missed (orange ramp, 0 to the largest single box; the
  #    row/column totals are larger and drawn at the darkest colour)
  cmax <- max(c(g[margin == FALSE, pct_missed], 1))
  fmt_size <- function(mb) ifelse(mb >= 1, paste(fmt_mb(mb), "Mb"),
                           ifelse(mb >= 0.001, sprintf("%.1f kb", mb * 1e3), sprintf("%.0f bp", mb * 1e6)))
  miss_lab <- if (o$metric == "bp") sprintf("%s\n%s missed", fmt_pct(g$pct_missed), fmt_size(g$miss_mb))
              else sprintf("%s\n%s hits missed", fmt_pct(g$pct_missed), fmt_n(g$miss_hits))
  # totals: also the miss rate of the whole row or column (missed / its RM bases or hits)
  miss_lab <- ifelse(g$margin, sprintf("%s\nmiss rate %.0f%%", miss_lab, 100 - g$pct), miss_lab)
  draw(g$pct_missed, c(0, cmax),
       c("#fdf4ec", "#fbdcc0", "#f7b98a", "#f0915a", "#dd6a2f", "#b44a17", "#7c2f0b"),
       if (o$metric == "bp") "% of missed\nbases" else "% of missed\nhits",
       miss_lab, what2, out2)
  msg(sprintf("plots written to %s (%s; overall %.1f%%) and %s (where the misses are); table %s.tsv",
              o$out, what, tot$pct, out2, base))
}

main()
