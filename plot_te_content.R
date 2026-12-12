#!/usr/bin/env Rscript
# plot_te_content.R -- karyotype plot of TE content by class, in windows
#
# Usage:
#   plot_te_content.R -a assembly.fa[.gz] -g annotation.gff3 -o out.png [options]
#
# Draws every chromosome as a bar whose windows (default 200 kb) are filled by
# the % of bases annotated as each TE class (stacked, same colours as the BED/GFF3);
# all non-chromosome sequences are concatenated into one "Unplaced" bar.  Three
# side panels give, per class, the % of the genome, the total Mb and the % of
# the class that lies in unplaced sequence.  A per-window table is also written.
#
# Works with tenote GFF3 (class= attribute), with other TE GFF3s that carry a
# Classification=/class= attribute or a class-like feature type (EDTA etc.),
# and with RepeatMasker .out files, so different annotations can be compared.

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

get_script_dir <- function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 0) getwd() else dirname(normalizePath(f))
}
PALETTE <- file.path(get_script_dir(), "data", "te_class_colors.tsv")
# The plot merges FasTAN's two longest period bins (1001-3000, >3000) into >1000
PLOT_TR_LABELS <- c("1-10", "11-50", "51-100", "101-200", "201-400", "401-1000", ">1000")
BG_COL <- "#F2F2F2"      # light grey: chromosome bars and pie slices without annotation
# tandem-repeat period bins and colours are shared with tenote (R/core.R)
suppressPackageStartupMessages(source(file.path(get_script_dir(), "R", "core.R")))

# file endings ggsave can write; any other --out gets ".png" appended
IMG_EXT <- "\\.(png|pdf|jpe?g|tiff?|bmp|svg|eps|ps)$"

usage <- function() cat("
Usage: plot_te_content.R -a <assembly.fa[.gz]> -g <TEs.gff3> -o <plot.png> [options]

  -a, --assembly FILE   genome FASTA (gz ok); read once for names, lengths and headers
  -g, --gff FILE        TE annotation: GFF3 (e.g. tenote's PREFIX.te.gff3) or a
                        RepeatMasker .out file (recognised by the .out ending)
  -o, --out FILE        output image (.png or .pdf); a .windows.tsv is written beside it.
                        Without an image extension, .png is added (-o plot -> plot.png)
  -t, --tandem FILE     optional FasTAN BED (tenote's PREFIX.tandem.bed): tandem
                        repeats are added to the plot, binned by period with the
                        same bins as the BED (1-10 ... 401-1000 bp), with the
                        two longest (1001-3000, >3000) merged into >1000
  -w, --window BP       window size [200000]
      --title STR       plot title [assembly file name]
      --chrom-regex RE  sequences matching RE are chromosomes (overrides the heuristic)
      --n-chrom INT     the first INT sequences of the assembly, in file order, are
                        the chromosomes; all the others go to 'Unplaced' (overrides
                        the heuristic; cannot be combined with --chrom-regex)
      --exclude LIST    comma-separated classes to ignore
                        [Simple_repeat,Low_complexity,Satellite,rRNA,tRNA,snRNA,scRNA,srpRNA,ARTEFACT]
      --width IN        image width in inches [14]
      --colorblind      use the palette that stays readable under red-green
                        colour blindness (as tenote --colorblind does for its files)

Chromosome heuristic (when --chrom-regex is not given): first, FASTA headers
that name a chromosome (NCBI '... chromosome X', ENA '..., chromosome: 1'),
excluding unlocalized/unplaced scaffolds and organelles; chromosomes are then
labelled with that name. Otherwise, the name of the longest
sequence, with its first number replaced by a placeholder that accepts numbers
or short letter names, defines chromosome names (chr1..chrX, SUPER_1..SUPER_Z,
OZ287764.1, ENA|OZ287764|OZ287764.1, 1..X). Mitochondria and plastids (M, MT,
chrM, Pt, ...) are excluded. If every sequence of a large assembly (> 50) matches,
as in scaffold-level assemblies, sequences >= 10% of the longest are used. All
other sequences form the 'Unplaced' bar. The chosen regex and sequences are
printed; use --chrom-regex or --n-chrom to override.

Every base is counted once, so the stacked bars never exceed 100%: a base in a
tandem repeat (-t) counts only as tandem repeat, even if it is also annotated
as a TE; where tandem repeats of different period bins overlap, the shorter
period wins; where TE features of different classes overlap, the first in the
order DNA, RC, LINE, SINE, Retroposon, PLE, LTR, Maverick, Unknown, Other wins.

Class order: the stacked windows go, from bottom to top, tandem repeats (short
to long period), LINE, SINE, LTR, DNA, RC, other classes, Unknown; the legend
(read across rows), the 'Total bases' columns and the pies (left to right,
clockwise) go LINE, SINE, LTR, DNA, RC, other classes, Unknown, then tandem
repeats (short to long period).
")

parse_args <- function(a) {
  o <- list(window = 200000, title = NULL, tandem = NULL, chrom_regex = NULL, width = 14,
            colorblind = FALSE,
            exclude = "Simple_repeat,Low_complexity,Satellite,rRNA,tRNA,snRNA,scRNA,srpRNA,ARTEFACT")
  key <- c("-a" = "assembly", "--assembly" = "assembly", "-g" = "gff", "--gff" = "gff",
           "-o" = "out", "--out" = "out", "-t" = "tandem", "--tandem" = "tandem", "-w" = "window", "--window" = "window",
           "--title" = "title", "--chrom-regex" = "chrom_regex", "--n-chrom" = "n_chrom",
           "--exclude" = "exclude",
           "--width" = "width")
  i <- 1
  while (i <= length(a)) {
    if (a[i] %in% c("-h", "--help")) { usage(); quit(status = 0) }
    if (a[i] == "--colorblind") { o$colorblind <- TRUE; i <- i + 1; next }
    if (!a[i] %in% names(key) || i == length(a)) { usage(); stop("bad argument: ", a[i]) }
    o[[key[[a[i]]]]] <- a[i + 1]; i <- i + 2
  }
  for (r in c("assembly", "gff", "out")) if (is.null(o[[r]])) { usage(); stop("missing --", r) }
  for (r in c("assembly", "gff", "tandem"))
    if (!is.null(o[[r]]) && !file.exists(o[[r]]))
      stop("--", r, " file not found: ", o[[r]], call. = FALSE)
  o$window <- as.numeric(o$window); o$width <- as.numeric(o$width)
  # no image extension (-o plot, -o Dbiar.v2): write a PNG
  if (!grepl(IMG_EXT, o$out, ignore.case = TRUE)) o$out <- paste0(o$out, ".png")
  if (!is.null(o$n_chrom)) {
    if (!is.null(o$chrom_regex)) stop("use either --n-chrom or --chrom-regex, not both", call. = FALSE)
    if (!grepl("^[0-9]+$", o$n_chrom) || as.numeric(o$n_chrom) < 1)
      stop("--n-chrom must be a whole number >= 1, got: ", o$n_chrom, call. = FALSE)
    o$n_chrom <- as.numeric(o$n_chrom)
  }
  o$exclude <- trimws(strsplit(o$exclude, ",")[[1]])
  if (is.null(o$title)) o$title <- sub("(_genomic)?\\.(fa|fna|fasta)(\\.gz)?$", "", basename(o$assembly))
  o
}

msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "", file = stderr())

# ---------------------------------------------------------------------------
# sequence lengths
# ---------------------------------------------------------------------------
seq_lengths <- function(asm) {
  # one pass over the FASTA: name, length and header description
  msg("reading sequence names, lengths and headers from the assembly")
  cat_cmd <- if (grepl("\\.gz$", asm)) "gzip -dc" else "cat"
  l <- fread(cmd = sprintf("%s %s | awk '/^>/{if (n != \"\") print n \"\\t\" l \"\\t\" d; n = substr($1, 2); d = substr($0, length($1) + 2); gsub(/\\t/, \" \", d); l = 0; next} {l += length($0)} END{if (n != \"\") print n \"\\t\" l \"\\t\" d}'",
                           cat_cmd, shQuote(asm)),
             header = FALSE, sep = "\t", quote = "", fill = TRUE,
             col.names = c("seq", "len", "desc"), colClasses = c("character", "numeric", "character"))
  l[is.na(desc), desc := ""]
  l[]
}

# ---------------------------------------------------------------------------
# which sequences are chromosomes
# ---------------------------------------------------------------------------
pick_chromosomes <- function(l, regex = NULL, n_chrom = NULL) {
  l[, label := seq]
  if (!is.null(n_chrom)) {
    # exactly the first n_chrom sequences, in the order of the assembly file
    if (n_chrom > nrow(l))
      warning("--n-chrom ", n_chrom, " is more than the ", nrow(l),
              " sequences in the assembly; all are shown as chromosomes", call. = FALSE)
    return(list(is_chr = seq_len(nrow(l)) <= n_chrom,
                how = sprintf("--n-chrom %d: first sequences of the assembly", n_chrom)))
  }
  if (!is.null(regex)) {
    is_chr <- grepl(regex, l$seq, perl = TRUE)
    return(list(is_chr = is_chr, how = paste0("--chrom-regex '", regex, "'")))
  }
  # NCBI / ENA headers: "... chromosome X", "... chromosome 1, GRCh38 ...",
  # "... genome assembly, chromosome: 1".  Unlocalized/unplaced scaffolds also
  # mention a chromosome but are followed by words such as "sequence",
  # "unlocalized", "scaffold"; mitochondria/plastids are excluded.
  d <- l$desc
  chr_name <- ifelse(grepl("chromosome:?\\s+[^ ,]+", d, ignore.case = TRUE, perl = TRUE),
                     sub(".*?chromosome:?\\s+([^ ,]+).*", "\\1", d, ignore.case = TRUE, perl = TRUE), NA)
  after <- ifelse(is.na(chr_name), "", sub(".*?chromosome:?\\s+[^ ,]+", "", d, ignore.case = TRUE, perl = TRUE))
  bad <- grepl("unlocali[sz]ed|unplaced|scaffold|contig|sequence|random|patch|alternat|haplotype_|mitochondri|plastid|chloroplast|apicoplast",
               paste(after, ifelse(is.na(chr_name), d, "")), ignore.case = TRUE) |
         grepl("mitochondri|plastid|chloroplast", d, ignore.case = TRUE)
  by_header <- !is.na(chr_name) & !bad
  if (sum(by_header) >= 1) {
    l[by_header, label := paste0(chr_name[by_header], " (", seq, ")")]
    return(list(is_chr = by_header, how = "FASTA headers naming a chromosome"))
  }
  # The longest sequence's name, with each number replaced by a placeholder,
  # gives the chromosome naming scheme (chr#, SUPER_#, OZ#.#, ENA|OZ#|OZ#.#,
  # #).  The placeholder also accepts short letter names (chrX, SUPER_Z, W).
  top <- which.max(l$len)
  parts <- strsplit(gsub("[0-9]+", "\001", l$seq[top]), "\001", fixed = TRUE)[[1]]
  esc <- gsub("([][|().*+?^${}\\\\])", "\\\\\\1", parts)
  nnum <- lengths(regmatches(l$seq[top], gregexpr("[0-9]+", l$seq[top])))
  tok <- "([0-9]+|[A-Za-z]{1,2}[0-9]*)"
  rx <- esc[1]
  if (nnum > 0) for (k in seq_len(nnum)) rx <- paste0(rx, if (k == 1) tok else "[0-9]+",
                                                     if (k + 1 <= length(esc)) esc[k + 1] else "")
  rx <- paste0("^", rx, "$")
  is_chr <- grepl(rx, l$seq, perl = TRUE)
  # mitochondria / plastids are not chromosomes here
  mito <- grepl("(^|[_|.])(chr)?(M|MT|Mt|mt|mito|Pt|chloroplast|plastid)($|[_|.])", l$seq, perl = TRUE)
  is_chr <- is_chr & !mito
  how <- sprintf("names like the longest sequence, regex %s", rx)
  if (sum(is_chr) == nrow(l) && nrow(l) > 50) {
    is_chr <- l$len >= 0.1 * max(l$len)
    how <- "all names alike: sequences >= 10% of the longest"
  }
  list(is_chr = is_chr, how = how)
}

# ---------------------------------------------------------------------------
# GFF3 -> intervals with a top-level TE class
# ---------------------------------------------------------------------------
RM_CLASSES <- c("DNA", "LINE", "SINE", "LTR", "RC", "Retroposon", "PLE", "Maverick",
                "Unknown", "Other", "Satellite", "Simple_repeat", "Low_complexity",
                "rRNA", "tRNA", "snRNA", "scRNA", "srpRNA", "ARTEFACT")

classify <- function(raw) {
  r <- utils::URLdecode(raw)
  top <- sub("/.*$", "", r)
  out <- ifelse(top %in% RM_CLASSES, top, NA_character_)
  low <- tolower(r)
  rule <- function(pat, cls) { k <- is.na(out) & grepl(pat, low); out[k] <<- cls }
  rule("sine", "SINE")
  rule("line|penelope|^rte|^l1|^l2|jockey|r2", "LINE")
  rule("ltr|gypsy|copia|erv|dirs|bel|pao|ngaro|ty3|ty1|retrovir", "LTR")
  rule("helitron|^rc$|rolling", "RC")
  rule("dna|tir|terminal_inverted|hat|mariner|tc1|mutator|cacta|harbinger|piggybac|mite|transposon", "DNA")
  rule("retroposon|sva", "Retroposon")
  rule("simple|microsat", "Simple_repeat")
  rule("low_complex", "Low_complexity")
  rule("satellite", "Satellite")
  rule("unknown|unspecified|repeat_region|dispersed_repeat|repeat", "Unknown")
  out[is.na(out)] <- "Other"
  out
}

read_rm_out <- function(f) {
  cat_cmd <- if (grepl("\\.gz$", f)) "gzip -dc" else "cat"
  g <- fread(cmd = sprintf("%s %s | awk 'NR > 3 && NF >= 11 {print $5 \"\\t\" $6 \"\\t\" $7 \"\\t\" $11}'",
                           cat_cmd, shQuote(f)),
             sep = "\t", header = FALSE, col.names = c("seq", "start", "end", "raw"),
             colClasses = c("character", "numeric", "numeric", "character"))
  g[, class := classify(raw)]
  msg(sprintf("%d RepeatMasker .out lines", nrow(g)))
  g[, .(seq, start = start - 1, end, class)]
}

read_gff <- function(gff) {
  if (grepl("\\.out(\\.gz)?$", gff)) return(read_rm_out(gff))
  cat_cmd <- if (grepl("\\.gz$", gff)) "gzip -dc" else "cat"
  g <- fread(cmd = sprintf("%s %s | awk -F'\\t' '!/^#/ && NF >= 9'", cat_cmd, shQuote(gff)),
             sep = "\t", header = FALSE, quote = "", select = c(1, 3, 4, 5, 9),
             col.names = c("seq", "type", "start", "end", "attr"),
             colClasses = list(character = c(1, 3, 9), numeric = c(4, 5)))
  if (nrow(g) == 0)
    stop("no features in ", gff, " (expected a GFF3 with 9 tab-separated columns,",
         " or a RepeatMasker .out)", call. = FALSE)
  # class from an attribute, else from the feature type
  # Where the class comes from, first match wins:
  #  1. a class=/Classification= attribute (tenote, EDTA, ...)
  #  2. RepeatMasker-style Target=<name> <Class/Family> <start> <end>
  #  3. Name=/ID= of the form name#Class/Family (RepeatModeler library names)
  #  4. the feature type (column 3)
  attr_val <- function(key) {
    re <- paste0("(^|;)\\s*(", key, ")=([^;]*)")
    v <- rep(NA_character_, nrow(g)); h <- grepl(re, g$attr, perl = TRUE)
    v[h] <- sub(paste0(".*", re, ".*"), "\\3", g$attr[h], perl = TRUE); v
  }
  is_cls <- function(x) !is.na(x) & (grepl("/", x) | sub("/.*", "", x) %in% RM_CLASSES)
  raw <- attr_val("class|Classification|classification|Class"); src <- ifelse(is.na(raw), NA, "class attribute")
  tg <- utils::URLdecode(attr_val("Target"))
  tg_tok <- strsplit(ifelse(is.na(tg), "", tg), " +")
  tg_cls <- vapply(tg_tok, function(t) if (length(t) >= 4 && is_cls(t[length(t) - 2])) t[length(t) - 2] else NA_character_, "")
  k <- is.na(raw) & !is.na(tg_cls); raw[k] <- tg_cls[k]; src[k] <- "Target attribute"
  nm <- attr_val("Name"); nm[is.na(nm)] <- attr_val("ID")[is.na(nm)]
  nm_cls <- ifelse(!is.na(nm) & grepl("#", nm), sub("^[^#]*#", "", nm), NA)
  k <- is.na(raw) & is_cls(nm_cls); raw[k] <- nm_cls[k]; src[k] <- "Name#class"
  k <- is.na(raw); raw[k] <- g$type[k]; src[k] <- "feature type"
  g[, class := classify(raw)]
  tab <- sort(table(src), decreasing = TRUE)
  msg(sprintf("%d features; class taken from: %s", nrow(g),
              paste(sprintf("%s %.0f%%", names(tab), 100 * tab / nrow(g)), collapse = ", ")))
  if (mean(g$class %in% c("Other", "Unknown")) > 0.9)
    msg("warning: >90% of features have no recognisable TE class (Other/Unknown); check the GFF attributes")
  g[, .(seq, start = start - 1, end, class)]
}

# FasTAN BED -> intervals with a period-bin category ("TR 1-10", ...).
# The period is read from the name field (period=N, as tenote writes it); if
# absent, the bin is recovered from the itemRgb colour.
read_tandem <- function(f) {
  cat_cmd <- if (grepl("\\.gz$", f)) "gzip -dc" else "cat"
  t <- fread(cmd = sprintf("%s %s | awk -F'\\t' '!/^(track|browser|#)/ && NF >= 3'", cat_cmd, shQuote(f)),
             sep = "\t", header = FALSE, quote = "", fill = TRUE)
  if (nrow(t) == 0) return(data.table(seq = character(), start = numeric(), end = numeric(), class = character()))
  nm  <- if (ncol(t) >= 4) as.character(t[[4]]) else rep("", nrow(t))
  rgb <- if (ncol(t) >= 9) gsub(" ", "", as.character(t[[9]])) else rep("", nrow(t))
  per <- suppressWarnings(as.numeric(ifelse(grepl("period=[0-9.]+", nm),
                                            sub(".*period=([0-9.]+).*", "\\1", nm), NA)))
  b <- tr_bin(per)
  k <- is.na(b); b[k] <- match(rgb[k], hex_to_rgb(TR_HEX_DEFAULT))
  k <- is.na(b); b[k] <- match(rgb[k], hex_to_rgb(TR_HEX_CB))
  k <- is.na(b); b[k] <- match(rgb[k], TR_COLORS_OLD)   # BEDs from older tenote versions
  b[!is.na(b) & b > length(PLOT_TR_LABELS)] <- length(PLOT_TR_LABELS)   # 1001-3000 + >3000 -> >1000
  msg(sprintf("%d tandem repeats; period bin from: name %d, itemRgb %d, unknown %d",
              nrow(t), sum(!is.na(per)), sum(is.na(per) & !is.na(b)), sum(is.na(b))))
  cls <- ifelse(is.na(b), "TR (no period)", paste("TR", PLOT_TR_LABELS[b]))
  data.table(seq = as.character(t[[1]]), start = as.numeric(t[[2]]), end = as.numeric(t[[3]]), class = cls)
}

# Give every base a single category: where intervals of different categories
# overlap, the one with the lowest prio wins.  iv: row, class, prio, start, end.
exclusive <- function(iv) {
  if (nrow(iv) == 0) return(iv[, .(row, class, start, end)])
  bp <- unique(rbind(iv[, .(row, pos = start)], iv[, .(row, pos = end)]))
  setorder(bp, row, pos)
  seg <- bp[, .(s = pos[-.N], e = pos[-1]), by = row]
  seg[, `:=`(s1 = s, e1 = e - 1)]
  x <- iv[, .(row, prio, class, s1 = start, e1 = end - 1)]
  setkey(x, row, s1, e1)
  ov <- foverlaps(seg, x, type = "within", nomatch = NULL)
  setorder(ov, row, s, prio)
  ov <- ov[!duplicated(ov, by = c("row", "s"))]
  union_by(ov[, .(row, class, start = s, end = e)], c("row", "class"))
}

union_by <- function(x, by) {
  setorderv(x, c(by, "start", "end"))
  x[, g := cumsum(c(1, start[-1] > cummax(end)[-.N])), by = by]
  x[, .(start = min(start), end = max(end)), by = c(by, "g")][, g := NULL][]
}

# ---------------------------------------------------------------------------
main <- function() {
  o <- parse_args(commandArgs(TRUE))
  l <- seq_lengths(o$assembly)
  pc <- pick_chromosomes(l, o$chrom_regex, o$n_chrom)
  l[, is_chr := pc$is_chr]
  msg(sprintf("%d chromosomes (%s); %d sequences (%.1f Mb) as Unplaced",
              sum(l$is_chr), pc$how, sum(!l$is_chr), sum(l$len[!l$is_chr]) / 1e6))
  msg("chromosomes: ", paste(head(l$label[l$is_chr], 60), collapse = " "),
      if (sum(l$is_chr) > 60) " ..." else "")

  # rows: chromosomes in assembly order, then one concatenated Unplaced row
  l[, row := fifelse(is_chr, seq, "Unplaced")]
  l[, offset := fifelse(is_chr, 0, cumsum(fifelse(is_chr, 0, len)) - len)]
  rows <- l[, .(len = sum(len), label = if (.N == 1) label[1] else "Unplaced"), by = row]
  rows <- rows[len > 0]
  rows <- rbind(rows[row != "Unplaced"], rows[row == "Unplaced"])   # Unplaced always last
  row_levels <- rows$row
  genome_len <- sum(l$len)

  g <- read_gff(o$gff)
  unknown_seq <- setdiff(unique(g$seq), l$seq)
  if (length(unknown_seq))
    msg("warning: ", length(unknown_seq), " GFF sequence(s) not in the assembly ignored, e.g. ", unknown_seq[1])
  g <- g[!class %in% o$exclude]
  te_classes <- unique(g$class)
  if (!is.null(o$tandem)) {
    tr <- read_tandem(o$tandem)
    unknown_tr <- setdiff(unique(tr$seq), l$seq)
    if (length(unknown_tr))
      msg("warning: ", length(unknown_tr), " tandem BED sequence(s) not in the assembly ignored, e.g. ", unknown_tr[1])
    g <- rbind(g, tr)
  }
  g <- l[, .(seq, row, offset)][g, on = "seq", nomatch = NULL]
  g[, `:=`(start = start + offset, end = end + offset)]
  # union per class (overlapping features of one class are counted once)
  iv <- union_by(g[, .(row, class, start, end)], c("row", "class"))

  # category order (legend, stacking, priority): TE classes, then tandem bins
  te_order <- c("DNA", "RC", "LINE", "SINE", "Retroposon", "PLE", "LTR", "Maverick",
                "Unknown", "Other", "Satellite", "Simple_repeat", "Low_complexity")
  classes <- intersect(te_order, unique(iv$class))
  classes <- c(classes, setdiff(intersect(te_classes, unique(iv$class)), classes))
  tr_levels <- intersect(c(paste("TR", PLOT_TR_LABELS), "TR (no period)"), unique(iv$class))
  classes <- c(classes, tr_levels)
  # one category per base: tandem repeats first (shorter period first), then TE classes
  prio <- c(tr_levels, setdiff(classes, tr_levels))
  # display order: stacked windows, bottom to top: TR (short -> long period),
  # LINE, SINE, LTR, DNA, RC, other classes, Unknown last; legend, columns and
  # pies (left to right / clockwise) go LINE, SINE, LTR, DNA, RC, other
  # classes, Unknown, then TR (short -> long period)
  te_disp <- intersect(c("LINE", "SINE", "LTR", "DNA", "RC"), classes)
  te_disp <- c(te_disp, setdiff(classes, c(te_disp, tr_levels, "Unknown")), intersect("Unknown", classes))
  stack_order <- c(tr_levels, te_disp)
  classes <- c(te_disp, tr_levels)
  iv[, prio := match(class, prio)]
  before <- iv[, sum(as.numeric(end - start))]
  if (length(tr_levels)) {
    te_bp_raw <- iv[!class %in% tr_levels, sum(as.numeric(end - start))]
  }
  iv <- exclusive(iv)
  if (length(tr_levels)) {
    te_bp_left <- iv[!class %in% tr_levels, sum(as.numeric(end - start))]
    msg(sprintf("%.2f Mb of TE annotation lie in tandem repeats and are counted as tandem repeat only",
                (te_bp_raw - te_bp_left) / 1e6))
  }
  msg(sprintf("%.2f Mb of overlapping annotation assigned to a single category",
              (before - iv[, sum(as.numeric(end - start))]) / 1e6))

  # windows
  W <- o$window
  win <- rows[, .(start = seq(0, len - 1, by = W)), by = .(row, len)]
  win[, end := pmin(start + W, len)]
  win[, wlen := end - start]
  setkey(win, row, start, end)
  x <- iv[, .(row, class, s1 = start, e1 = end - 1)]
  w2 <- win[, .(row, s1 = start, e1 = end - 1, wstart = start, wend = end, wlen)]
  setkey(w2, row, s1, e1)
  ov <- foverlaps(x, w2, nomatch = NULL)
  ov[, bp := pmin(i.e1, e1) - pmax(i.s1, s1) + 1]
  wc <- ov[, .(bp = sum(bp)), by = .(row, wstart, wend, wlen, class)]
  wc[, pct := round(100 * bp / wlen, 3)]

  # one palette for the plot and for tenote's BED/GFF3: TE classes from
  # data/te_class_colors.tsv, tandem-repeat bins from TR_HEX (R/core.R);
  # --colorblind switches both to their colour-blind-friendly versions
  pal <- load_te_colors(PALETTE, o$colorblind)
  set_tr_palette(o$colorblind)
  cols <- pal$color[match(classes, pal$class)]
  trc <- TR_HEX[seq_along(PLOT_TR_LABELS)]
  k <- match(classes, paste("TR", PLOT_TR_LABELS))
  cols[!is.na(k)] <- trc[k[!is.na(k)]]
  cols[is.na(cols)] <- "#888888"
  names(cols) <- classes

  # per-window table
  out_tsv <- sub(IMG_EXT, "", o$out, ignore.case = TRUE)
  out_tsv <- paste0(out_tsv, ".windows.tsv")
  wtab <- dcast(wc, row + wstart + wend ~ class, value.var = "pct", fill = 0)
  wtab <- merge(win[, .(row, wstart = start, wend = end)], wtab, by = c("row", "wstart", "wend"), all.x = TRUE)
  for (j in setdiff(names(wtab), c("row", "wstart", "wend"))) set(wtab, which(is.na(wtab[[j]])), j, 0)
  wtab[, row := factor(row, levels = row_levels)]
  setorder(wtab, row, wstart)
  setnames(wtab, c("row", "wstart", "wend"), c("chromosome", "start", "end"))
  setcolorder(wtab, c("chromosome", "start", "end", intersect(classes, names(wtab))))
  fwrite(wtab, out_tsv, sep = "\t", scipen = 50)
  msg("per-window % by class written to ", out_tsv)

  # --- left panel: stacked % per window inside each chromosome bar -----------
  nr <- length(row_levels)
  yrow <- setNames(rev(seq_len(nr)), row_levels)       # first chromosome on top
  H <- 0.8                                            # bar height = 100%
  bars <- rows[, .(row, y = yrow[row], len)]
  wc[, class := factor(class, levels = stack_order)]
  setorder(wc, row, wstart, class)
  wc[, top := cumsum(pct), by = .(row, wstart)]
  wc[, `:=`(y = yrow[row], ymin = yrow[row] - H / 2 + (top - pct) / 100 * H,
            ymax = yrow[row] - H / 2 + top / 100 * H)]
  p_karyo <- ggplot() +
    geom_rect(data = bars, aes(xmin = 0, xmax = len / 1e6, ymin = y - H / 2, ymax = y + H / 2),
              fill = BG_COL, colour = NA) +
    geom_rect(data = wc, aes(xmin = wstart / 1e6, xmax = wend / 1e6, ymin = ymin, ymax = ymax,
                             fill = class), colour = NA) +
    scale_fill_manual(values = cols, breaks = classes, name = if (length(tr_levels)) "Class" else "TE class",
                      guide = guide_legend(byrow = TRUE)) +
    scale_y_continuous(breaks = yrow, labels = rows$label[match(names(yrow), rows$row)], expand = c(0.01, 0.01)) +
    scale_x_continuous(expand = c(0.01, 0.01)) +
    labs(title = o$title,
         subtitle = sprintf("%% of each %s kb window annotated as each %s (bar height = 100%%)",
                            format(W / 1000, big.mark = ","),
                            if (length(tr_levels)) "TE class or tandem-repeat period bin\n(bases in tandem repeats count as tandem repeat only)" else "TE class"),
         x = "Genomic position (Mb)", y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          axis.text.y = element_text(face = "bold", size = 8),
          axis.title = element_text(face = "bold"),
          plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "grey30"))

  # --- right panels -----------------------------------------------------------
  st <- iv[, .(bp = sum(as.numeric(end - start))), by = .(class, unplaced = row == "Unplaced")]
  st <- st[, .(mb = sum(bp) / 1e6, pct_genome = 100 * sum(bp) / genome_len,
               pct_unplaced = 100 * sum(bp[unplaced]) / sum(bp)), by = class]
  st[, class := factor(class, levels = classes)]
  te_pct <- 100 * iv[!class %in% tr_levels, sum(as.numeric(end - start))] / genome_len
  tr_pct <- 100 * iv[class %in% tr_levels, sum(as.numeric(end - start))] / genome_len
  pct_title <- if (length(tr_levels))
    sprintf("%% of genome (TEs: %.1f%%, tandem: %.1f%%)", te_pct, tr_pct) else
    sprintf("%% of genome (all TEs: %.1f%%)", te_pct)
  unpl_len <- sum(l$len[!l$is_chr])
  bar_theme <- theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 8),
          axis.title = element_text(face = "bold"),
          plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
          panel.grid.major.x = element_blank())
  # pies: slices in legend order, clockwise from 12 o'clock, plus the
  # non-annotated rest in light grey; slices >= 6% are labelled.  Beside each
  # pie, the values of its largest categories (all tandem repeats as one "TR").
  NA_COL <- BG_COL
  pie_cols <- c(cols, "Not annotated" = NA_COL)
  TR_SWATCH <- TR_HEX[5]      # a mid step of the tandem-repeat ramp stands for all bins
  make_pie <- function(bp, total, title, text_size = 2.6, n_top = 8) {
    d <- data.table(class = names(bp), bp = as.numeric(bp))[bp > 0]
    d[, pct := 100 * bp / total]
    d <- rbind(d, data.table(class = "Not annotated", bp = max(0, total - sum(d$bp)),
                             pct = max(0, 100 - sum(d$pct))))
    d[, class := factor(class, levels = c(classes, "Not annotated"))]
    setorder(d, class)
    d[, `:=`(ymax = pmin(100, cumsum(pct)), ymin = pmin(100, cumsum(pct) - pct))]
    d[, mid := (ymin + ymax) / 2]
    d[, lab := ifelse(pct >= 6, sprintf("%.0f%%", pct), "")]
    d[, ink := ifelse(class %in% c("Not annotated", "Unknown") | pct < 6, "grey20", "white")]
    pie <- ggplot(d) +
      geom_rect(aes(xmin = 0, xmax = 1, ymin = ymin, ymax = ymax, fill = class),
                colour = "white", linewidth = 0.3, show.legend = FALSE) +
      geom_text(aes(x = 0.62, y = mid, label = lab), size = text_size, fontface = "bold",
                colour = d$ink) +
      coord_polar(theta = "y", direction = 1, start = 0, clip = "off") +
      scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
      scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
      scale_fill_manual(values = pie_cols) +
      theme_void(base_size = 10) + theme(plot.margin = margin(2, 2, 2, 2))
    # value table: top categories by size, tandem repeats merged, then the rest
    v <- d[class != "Not annotated", .(bp = sum(bp), pct = sum(pct)),
           by = .(cat = ifelse(class %in% tr_levels, "TR", as.character(class)))]
    setorder(v, -bp)
    v <- head(v, n_top)
    v <- rbind(v, d[class == "Not annotated", .(cat = "None", bp, pct)])
    v[, col := ifelse(cat == "TR", TR_SWATCH, ifelse(cat == "None", NA_COL, pie_cols[cat]))]
    v[, y := -seq_len(.N)]
    fmt_mb <- function(b) ifelse(b >= 1e8, sprintf("%.0f", b / 1e6),
                          ifelse(b >= 1e6, sprintf("%.1f", b / 1e6), sprintf("%.2f", b / 1e6)))
    ts <- text_size * 1.3
    tab <- ggplot(v) +
      geom_point(aes(x = 0, y = y), shape = 22, size = 2.8, fill = v$col, colour = "grey55", stroke = 0.2) +
      geom_text(aes(x = 0.1, y = y, label = cat), hjust = 0, size = ts) +
      geom_text(aes(x = 1.04, y = y, label = ifelse(pct < 0.05, "<0.1%", sprintf("%.1f%%", pct))),
                hjust = 1, size = ts) +
      geom_text(aes(x = 1.46, y = y, label = fmt_mb(bp)), hjust = 1, size = ts, colour = "grey30") +
      annotate("text", x = c(1.04, 1.46), y = 0, label = c("%", "Mb"), hjust = 1, size = ts,
               fontface = "bold", colour = "grey30") +
      scale_x_continuous(limits = c(-0.08, 1.48), expand = c(0, 0)) +
      # same row spacing in every table (room for n_top + 1 rows), centred vertically
      scale_y_continuous(limits = c(-(nrow(v) + 0.6), 0.6) +
                           c(-1, 1) * max(0, n_top + 1 - nrow(v)) / 2, expand = c(0, 0)) +
      theme_void(base_size = 10) + theme(plot.margin = margin(2, 2, 2, 2))
    wrap_elements(full = (pie | tab) + plot_layout(widths = c(1, 1.05))) +
      labs(title = title) +
      theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 9,
                                      margin = margin(0, 0, 4, 0)))
  }
  bp_all <- setNames(st$mb * 1e6, as.character(st$class))
  p1 <- make_pie(bp_all, genome_len, paste0(pct_title, "; grey/None: not annotated"), 2.6)
  # one column per TE class, and a single stacked column for all tandem repeats
  st[, col := factor(ifelse(class %in% tr_levels, "TRs", as.character(class)),
                     levels = c(setdiff(classes, tr_levels), if (length(tr_levels)) "TRs"))]
  p2 <- ggplot(st, aes(col, mb, fill = class)) +
    geom_col(width = 0.7, show.legend = FALSE, position = position_stack(reverse = TRUE)) +
    geom_text(data = st[, .(mb = sum(mb)), by = col], aes(col, mb, label = sprintf("%.2f", mb)),
              inherit.aes = FALSE, vjust = -0.4, size = 2.7, colour = "grey20") +
    scale_fill_manual(values = cols) + scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = "Total bases", x = NULL, y = "Mb") + bar_theme
  chr_len <- genome_len - unpl_len
  bp_chr <- iv[row != "Unplaced", .(bp = sum(as.numeric(end - start))), by = class]
  bp_unp <- iv[row == "Unplaced", .(bp = sum(as.numeric(end - start))), by = class]
  p3a <- make_pie(setNames(bp_chr$bp, bp_chr$class), chr_len,
                  sprintf("Chromosomes, %s Mb", format(round(chr_len / 1e6, 1), big.mark = ",")), 2.4)
  p3 <- if (unpl_len > 0) {
    p3b <- make_pie(setNames(bp_unp$bp, bp_unp$class), unpl_len,
                    sprintf("Unplaced, %s Mb (%.1f%%)",
                            format(round(unpl_len / 1e6, 1), big.mark = ","), 100 * unpl_len / genome_len), 2.4)
    p3a | p3b
  } else p3a + labs(subtitle = "(no unplaced sequence)")

  right <- (p1 / p2 / p3) + plot_layout(heights = c(1.1, 0.9, 1))
  p_karyo <- p_karyo + theme(legend.position = "bottom", legend.title = element_text(face = "bold"))
  plot <- (p_karyo | right) + plot_layout(widths = c(1.9, 1.3))
  height <- max(6, min(5 + 0.3 * nr, 30))
  ggsave(o$out, plot, width = o$width, height = height, units = "in", dpi = 300, bg = "white",
         limitsize = FALSE)
  msg(sprintf("plot written to %s (%d rows, %.1f x %.1f in); TE content %.1f%%%s",
              o$out, nr, o$width, height, te_pct,
              if (length(tr_levels)) sprintf(", tandem repeats %.1f%%", tr_pct) else ""))
}

main()
