# core.R -- library of functions for tenote
# All interval logic uses data.table. Internally coordinates are 0-based,
# half-open [start, end) (BED convention); they are converted to 1-based
# closed coordinates only when writing the RepeatMasker-like table / GFF.

suppressPackageStartupMessages(library(data.table))

msg <- function(...) {
  cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "", file = stderr())
}

run_cmd <- function(cmd, args, stdout = "", stderr = "", wd = NULL) {
  if (!is.null(wd)) { old <- setwd(wd); on.exit(setwd(old)) }
  # arguments are shell-quoted: FastGA/GIXmake mask arguments start with '#'
  st <- system2(cmd, shQuote(args), stdout = stdout, stderr = stderr)
  if (!identical(st, 0L)) {
    log_tail <- ""
    if (is.character(stderr) && nzchar(stderr) && file.exists(stderr)) {
      l <- readLines(stderr, warn = FALSE)
      l <- l[nzchar(trimws(l))]
      if (length(l))
        log_tail <- paste0("\n  last lines of ", stderr, ":\n    ",
                           paste(tail(l, 15), collapse = "\n    "))
    }
    stop(sprintf("command failed (exit %s): %s %s%s", st, cmd,
                 paste(args, collapse = " "), log_tail), call. = FALSE)
  }
  invisible(st)
}

# FasTAN and GIXmake (and possibly FastGA) occasionally crash with a signal
# when multi-threaded; their output does not depend on the thread count.
# Retry on a crash (exit status > 128), single-threaded on the last attempt.
# A normal error exit (e.g. 1) is not retried.
run_retry <- function(cmd, args_for, threads, stdout = "", stderr = "", wd = NULL,
                      label = cmd, attempts = 3) {
  for (attempt in seq_len(attempts)) {
    thr <- if (attempt < attempts) threads else 1L
    res <- tryCatch({ run_cmd(cmd, args_for(thr), stdout = stdout, stderr = stderr, wd = wd); 0L },
                    error = function(e) e)
    if (identical(res, 0L)) return(invisible(0L))
    st <- suppressWarnings(as.integer(sub(".*exit ([0-9]+).*", "\\1", conditionMessage(res))))
    if (is.na(st) || st <= 128 || attempt == attempts) stop(res)
    msg(label, " crashed (exit ", st, "), attempt ", attempt, " of ", attempts,
        if (attempt + 1 == attempts) ", retrying single-threaded" else ", retrying")
  }
}

# ---------------------------------------------------------------------------
# Tandem repeats (FasTAN)
# ---------------------------------------------------------------------------

# Period-length bins requested for the tandem-repeat colours.
TR_BINS   <- c(0, 10, 50, 100, 200, 400, 1000, 3000, Inf)
TR_LABELS <- c("1-10", "11-50", "51-100", "101-200", "201-400",
               "401-1000", "1001-3000", ">3000")
# Tandem-repeat colours, the same in the BED and in plot_te_content.R: one
# colour per bin, in even lightness steps from very dark (short periods) to
# light.  The plot merges the two longest bins into >1000 and draws them in
# the 1001-3000 colour.  Two palettes, each matched to a colour column of
# data/te_class_colors.tsv:
#   default     reds, the light end leaning pink, away from DNA's orange
#   colorblind  (--colorblind) darker brown-reds; with the 'color_colorblind'
#               TE colours they stay apart from every TE class for red-green
#               colour-blind readers (the default reds can look like LTR green)
TR_HEX_DEFAULT <- c("#420006", "#62000C", "#820412", "#A50516",
                    "#C90A18", "#DE3A46", "#E56873", "#EB8D97")
TR_HEX_CB      <- c("#2C0900", "#441200", "#5D1B00", "#772500",
                    "#913206", "#B33606", "#CA482B", "#CD6C5B")
hex_to_rgb <- function(hex) apply(col2rgb(hex), 2, paste, collapse = ",")
TR_HEX <- TR_HEX_DEFAULT
TR_COLORS <- hex_to_rgb(TR_HEX)
# switch the tandem-repeat colours used by write_tr_bed() and the plot
set_tr_palette <- function(colorblind = FALSE) {
  TR_HEX <<- if (colorblind) TR_HEX_CB else TR_HEX_DEFAULT
  TR_COLORS <<- hex_to_rgb(TR_HEX)
  invisible(TR_HEX)
}
# viridis(8), written by tenote before the colours were unified with the plot;
# kept so that the period bin can still be recovered from an old BED's itemRgb
TR_COLORS_OLD <- c("68,1,84", "70,51,127", "54,92,141", "39,127,142",
                   "31,161,135", "74,193,109", "160,218,57", "253,231,37")

# Parse a FasTAN .1ano file with ONEview.  Returns chrom, start, end (0-based
# half-open, scaffold coordinates), period (estimated unit size) and div
# (% differences between consecutive units).
read_fastan <- function(ano, oneview = "ONEview") {
  awk <- paste0(
    "awk 'BEGIN{OFS=\"\\t\"; ns=0}",
    " $1==\"S\"{name[ns++]=$3}",
    " $1==\"M\"{if(have) print c,b,e,u,x; c=name[$2]; b=$3; e=$4; u=\"NA\"; x=\"NA\"; have=1}",
    " $1==\"L\"{u=$3} $1==\"X\"{x=$2}",
    " END{if(have) print c,b,e,u,x}'")
  # ONEview's exit status is kept in a file (POSIX sh has no pipefail), so an
  # unreadable .1ano stops the run instead of giving zero tandem repeats
  st <- tempfile(); err <- tempfile()
  cmd <- sprintf("{ %s %s 2> %s; echo $? > %s; } | %s", oneview, shQuote(ano), shQuote(err), shQuote(st), awk)
  tr <- suppressWarnings(fread(cmd = cmd, header = FALSE, sep = "\t",
              col.names = c("chrom", "start", "end", "period", "div"),
              colClasses = c("character", "numeric", "numeric", "numeric", "numeric")))
  rc <- suppressWarnings(as.integer(readLines(st, warn = FALSE)))
  if (length(rc) != 1 || is.na(rc) || rc != 0)
    stop("cannot read FasTAN output ", ano, ": ", paste(readLines(err, warn = FALSE), collapse = " "),
         "\n  (truncated by a full disk or an interrupted FasTAN? delete it and its .tan.ok and rerun)",
         call. = FALSE)
  unlink(c(st, err))
  if (is.null(tr) || ncol(tr) < 5)
    tr <- data.table(chrom = character(), start = numeric(), end = numeric(),
                     period = numeric(), div = numeric())
  if (nrow(tr) == 0)
    return(data.table(chrom = character(), start = numeric(), end = numeric(),
                      period = numeric(), div = numeric(), tr_id = character()))
  setorder(tr, chrom, start, end)
  tr[, tr_id := sprintf("TR%d", .I)]
  tr[]
}

tr_bin <- function(period) {
  cut(period, TR_BINS, labels = FALSE, right = TRUE)
}

write_tr_bed <- function(tr, file, track_name = "FasTAN_tandem_repeats") {
  b <- tr_bin(tr$period)
  # (rep(): a bare "." would make one line of empty fields when there are no tandem repeats)
  out <- tr[, .(chrom, start = as.integer(start), end = as.integer(end),
                name = sprintf("%s;period=%s;bin=%s;div=%s", tr_id, period,
                               TR_LABELS[b], div),
                score = as.integer(pmax(0, pmin(1000, round((100 - div) * 10)))),
                strand = rep(".", .N), thickStart = as.integer(start),
                thickEnd = as.integer(end), itemRgb = TR_COLORS[b])]
  con <- file(file, "w")
  writeLines(sprintf('track name="%s" description="FasTAN tandem repeats coloured by period: %s" itemRgb="On"',
                     track_name, paste(TR_LABELS, collapse = ", ")), con)
  close(con)
  fwrite(out, file, sep = "\t", col.names = FALSE, append = TRUE, quote = FALSE,
         scipen = 50)
  invisible(out)
}

# ---------------------------------------------------------------------------
# Automatic FastGA -f from the library's redundancy
# ---------------------------------------------------------------------------

# With the genome as FastGA source1, a seed is discarded when its sequence
# occurs more than -f times in the library.  Libraries with many related
# consensi share long stretches, so the right -f depends on the library's
# redundancy, not its size.  We count every canonical k-mer (k = 25, about a
# FastGA seed) of the library, look up for each library position how many
# times its k-mer occurs, and return the copy count exceeded by only a
# fraction `top` of positions, clamped to [lo, hi].  k-mers are packed 2 bits
# per base into doubles (exact up to k = 26), all vectorised.
library_seed_freq <- function(fasta, k = 25, top = 0.001, lo = 10, hi = 1000) {
  stopifnot(k <= 26)
  con <- if (grepl("\\.gz$", fasta)) gzfile(fasta) else file(fasta)
  x <- readLines(con); close(con)
  hdr <- startsWith(x, ">")
  # concatenate all sequences, separated by one invalid base
  x[hdr] <- "N"
  s <- toupper(paste(x, collapse = ""))
  a <- match(strsplit(s, "", fixed = TRUE)[[1]], c("A", "C", "G", "T")) - 1L
  rm(s, x)
  n <- length(a) - k + 1L
  if (n <= 0) return(lo)
  bad <- is.na(a)
  a[bad] <- 0L
  cb <- c(0L, cumsum(bad))
  ok <- (cb[(k + 1L):(n + k)] - cb[1:n]) == 0L         # window without N
  f <- numeric(n); r <- numeric(n)
  for (i in seq_len(k)) {
    w <- a[i:(n + i - 1L)]
    f <- f * 4 + w
    r <- r + (3 - w) * 4^(i - 1)
  }
  km <- pmin(f, r)[ok]
  rm(f, r, a)
  dt <- data.table(km = km)
  occ <- dt[, n := .N, by = km]$n
  q <- as.numeric(quantile(occ, 1 - top, names = FALSE, type = 1))
  list(f = as.integer(min(hi, max(lo, ceiling(q)))), quantile = q,
       positions = length(occ),
       frac_over = sapply(c(10, 50, 200, 500), function(t) mean(occ > t)))
}

# ---------------------------------------------------------------------------
# TE hits (FastGA)
# ---------------------------------------------------------------------------

# Read FastGA PAF (-pafx, with CIGAR) through trim_paf.awk, which recomputes
# exact alignment statistics and trims every alignment to its maximal scoring
# local segment(s).  genome_is_query = TRUE when the genome was FastGA source1.
# Returns genome coords (qs,qe) and TE coords (ts,te), 0-based half-open,
# forward orientation, plus exact counts and a local alignment score.
read_fastga_paf <- function(paf, genome_is_query = TRUE, awk_script,
                            scoring = c(MA = 2, MI = 3, GO = 5, GE = 2),
                            min_score = 30, min_len = 20, threads = 1L) {
  empty <- data.table(chrom = character(), clen = numeric(), qs = numeric(),
                      qe = numeric(), strand = character(), te_name = character(),
                      te_class = character(), tlen = numeric(), ts = numeric(),
                      te = numeric(), n_match = numeric(), n_mis = numeric(),
                      n_ins = numeric(), n_del = numeric(), score = numeric())
  if (!file.exists(paf) || file.size(paf) == 0) return(empty)
  vars <- paste(sprintf("-v %s=%s", names(scoring), scoring), collapse = " ")
  awk_cmd <- function(f) sprintf("awk %s -v MINSCORE=%s -v MINLEN=%s -f %s %s", vars,
                                 min_score, min_len, shQuote(awk_script), shQuote(f))
  cols <- c("n1", "l1", "s1", "e1", "strand", "n2", "l2", "s2", "e2", "M", "X", "I", "D", "score")
  ccls <- list(character = c(1, 5, 6), numeric = c(2:4, 7:14))
  # awk is single-threaded: for large files split the PAF into `threads`
  # parts (whole lines, in order) and trim them in parallel.
  # (awk, not GNU `split -n`, so that this also works on macOS.)
  parts <- character()
  if (threads > 1 && file.size(paf) > 20e6) {
    pre <- paste0(paf, ".part")
    nl <- as.numeric(system(sprintf("awk 'END{print NR}' %s", shQuote(paf)), intern = TRUE))
    per <- ceiling(nl / threads)
    st <- system(sprintf("awk -v per=%.0f -v pre=%s '{ f = sprintf(\"%%s%%03d\", pre, int((NR - 1) / per)); if (f != last) { if (last != \"\") close(last); last = f } print > f }' %s",
                         per, shQuote(pre), shQuote(paf)))
    if (identical(st, 0L)) parts <- sort(Sys.glob(paste0(pre, "[0-9][0-9][0-9]")))
  }
  if (length(parts) > 1) {
    outs <- paste0(parts, ".trim")
    res <- parallel::mclapply(seq_along(parts), function(i)
      system(paste(awk_cmd(parts[i]), ">", shQuote(outs[i]))), mc.cores = threads)
    if (!all(unlist(res) == 0)) stop("trimming of FastGA alignments failed")
    p <- rbindlist(lapply(outs[file.size(outs) > 0], fread, header = FALSE, sep = "\t",
                          col.names = cols, colClasses = ccls))
    unlink(c(parts, outs))
    if (nrow(p) == 0) return(empty)
  } else {
    if (length(parts)) unlink(parts)
    p <- fread(cmd = awk_cmd(paf), header = FALSE, sep = "\t", col.names = cols, colClasses = ccls)
  }
  map_trimmed(p, genome_is_query, empty)
}

# Read the output of tenote_trimpaf (same columns as trim_paf.awk).
read_trimmed <- function(f, genome_is_query = TRUE, keep_order = FALSE) {
  empty <- read_fastga_paf("", genome_is_query)
  if (!file.exists(f) || file.size(f) == 0) return(if (keep_order) empty[, nr := numeric()][] else empty)
  cols <- c("n1", "l1", "s1", "e1", "strand", "n2", "l2", "s2", "e2", "M", "X", "I", "D", "score")
  if (keep_order) cols <- c(cols, "nr")          # input line number (window files)
  p <- fread(f, header = FALSE, sep = "\t", col.names = cols,
             colClasses = list(character = c(1, 5, 6), numeric = c(2:4, 7:length(cols))))
  nr <- if (keep_order) p$nr else NULL
  p <- map_trimmed(p, genome_is_query, empty)
  if (keep_order) p[, nr := if (nrow(p)) nr else numeric()]
  p[]
}

map_trimmed <- function(p, genome_is_query, empty) {
  if (nrow(p) == 0) return(empty)
  # I = bases only in source1, D = bases only in source2
  if (genome_is_query) {
    p <- p[, .(chrom = n1, clen = l1, qs = s1, qe = e1, strand, lib = n2,
               tlen = l2, ts = s2, te = e2, n_match = M, n_mis = X,
               n_ins = I, n_del = D, score)]
  } else {
    p <- p[, .(chrom = n2, clen = l2, qs = s2, qe = e2, strand, lib = n1,
               tlen = l1, ts = s1, te = e1, n_match = M, n_mis = X,
               n_ins = D, n_del = I, score)]
  }
  hash <- regexpr("#", p$lib, fixed = TRUE)
  p[, te_name := ifelse(hash > 0, substr(lib, 1, hash - 1), lib)]
  p[, te_class := ifelse(hash > 0, substr(lib, hash + 1, nchar(lib)), "Unknown")]
  p[, lib := NULL]
  setcolorder(p, names(empty))
  p[]
}

# RepeatMasker-like percentages: n_ins = genome bases absent from the TE
# (insertions in the genome copy), n_del = TE bases absent from the genome copy.
add_aln_stats <- function(h) {
  h[, `:=`(
    pdiv = round(100 * n_mis / pmax(1, n_match + n_mis), 1),
    pdel = round(100 * n_del / pmax(1, qe - qs), 1),
    pins = round(100 * n_ins / pmax(1, qe - qs), 1),
    block = n_match + n_mis + n_ins + n_del)]
  h[]
}

# Link collinear alignments of the same TE that FastGA reports as separate
# pieces (its aligner works in diagonal boxes, so a long alignment is often
# split at box boundaries or at larger indels).  Two hits are linked when the
# second starts within -max_overlap..max_gap bp of the end of the first on
# both the genome and the TE, consistently (|gap_genome - gap_TE| <= max_indel).
# Chains are built by pointer jumping, so the whole step is vectorised.
chain_hits <- function(h, max_gap = 500, max_overlap = 100, max_indel = 300,
                       gap_open = 5, gap_ext = 2) {
  h <- copy(h)
  if (nrow(h) < 2) return(h[, `:=`(chain = .I, chain_score = score)][])
  h[, row := .I]
  # TE coordinate where the hit "starts"/"ends" in genome order
  h[, `:=`(t_first = fifelse(strand == "+", ts, te), t_last = fifelse(strand == "+", te, ts))]
  x <- h[, .(chrom, te_name, strand, s1 = qe - max_overlap, e1 = qe + max_gap,
             a = row, a_qs = qs, a_qe = qe, a_tl = t_last)]
  y <- h[, .(chrom, te_name, strand, s1 = qs, e1 = qs, b = row, b_qs = qs,
             b_qe = qe, b_tf = t_first)]
  setkey(y, chrom, te_name, strand, s1, e1)
  # successors must move strictly forward on the genome (guarantees no cycles)
  p <- foverlaps(x, y, type = "any", nomatch = NULL)[a != b & b_qs > a_qs & b_qe > a_qe]
  if (nrow(p) == 0) { h[, c("row", "t_first", "t_last") := NULL]
                      h[, `:=`(chain = .I, chain_score = score)]; return(h[]) }
  p[, `:=`(gq = b_qs - a_qe, gt = fifelse(strand == "+", b_tf - a_tl, a_tl - b_tf))]
  p <- p[gt >= -max_overlap & gt <= max_gap & abs(gq - gt) <= max_indel]
  # keep a one-to-one matching: best (smallest) jump per predecessor and successor
  p[, cost := abs(gq) + abs(gt)]
  setorder(p, cost)
  p <- p[!duplicated(a)][!duplicated(b)]
  nxt <- rep(NA_integer_, nrow(h)); prv <- rep(NA_integer_, nrow(h))
  nxt[p$a] <- p$b; prv[p$b] <- p$a
  # chain head of every hit: follow predecessors (vectorised over all hits)
  head <- seq_len(nrow(h)); cur <- prv
  while (any(!is.na(cur))) { k <- !is.na(cur); head[k] <- cur[k]; cur[k] <- prv[cur[k]] }
  h[, chain := head]
  gp <- p[, .(b, gq, gt)]
  h[, gap_pen := 0]
  h[gp$b, gap_pen := gap_open + gap_ext * abs(gp$gq - gp$gt)]
  # pieces stay separate lines (RepeatMasker style, same ID); the chain score
  # is used as their priority when overlaps are resolved
  h[, chain_score := sum(score) - sum(gap_pen), by = chain]
  h[, c("row", "t_first", "t_last", "gap_pen") := NULL]
  h[]
}

# Resolve overlapping hits RepeatMasker style: every genome position is given
# to the highest-scoring alignment covering it; lower scoring alignments are
# trimmed to the parts nobody better claims (and can be split in two).
# Implemented by cutting the genome at every hit boundary into elementary
# segments, picking the best hit per segment (vectorised foverlaps) and
# re-joining consecutive segments of the same hit.
resolve_overlaps <- function(h, min_frag = 20, priority = c("score", "density")) {
  priority <- match.arg(priority)
  if (nrow(h) == 0) return(h[, hit_id := integer()][])
  h <- copy(h)
  h[, hit_id := .I]
  if (!"chain" %in% names(h)) h[, `:=`(chain = .I, chain_score = score)]
  h[, prio := if (priority == "score") chain_score else score / (qe - qs)]
  # A hit lying inside a better-ranked hit can never win a segment, so it is
  # dropped before segmentation (exact; with redundant libraries most hits are
  # such copies, and the segment x hit table below grows with their depth).
  # Each hit is compared with the preceding hit reaching furthest right.
  if (!identical(Sys.getenv("TENOTE_NO_PRUNE"), "1")) {   # switch for testing only
  setorder(h, chrom, qs, -qe, -prio, -score, hit_id)
  h[, rk := frank(h, -prio, -score, hit_id, ties.method = "first")]
  h[, `:=`(cm = cummax(qe)), by = chrom]
  h[, at := cummax(ifelse(qe == cm, seq_len(.N), 0L)), by = chrom]
  h[, dom := { pa <- shift(at); !is.na(pa) & shift(cm) >= qe & rk[pmax(pa, 1L)] < rk }, by = chrom]
  h <- h[dom == FALSE]
  h[, c("rk", "cm", "at", "dom") := NULL]
  }
  # elementary segments
  bp <- unique(rbindlist(list(h[, .(chrom, pos = qs)], h[, .(chrom, pos = qe)])))
  setorder(bp, chrom, pos)
  seg <- bp[, .(s = pos[-.N], e = pos[-1]), by = chrom]
  seg[, `:=`(s1 = s, e1 = e - 1)]                 # closed coords for foverlaps
  hh <- h[, .(chrom, s1 = qs, e1 = qe - 1, hit_id, prio, score)]
  setkey(hh, chrom, s1, e1)
  ov <- foverlaps(seg, hh, type = "within", nomatch = NULL)
  # best hit for each segment: highest score, then longest, then earliest id
  setorder(ov, chrom, i.s1, -prio, -score, hit_id)
  best <- ov[, .SD[1], by = .(chrom, i.s1), .SDcols = c("s", "e", "hit_id")]
  setorder(best, chrom, s)
  best[, grp := rleid(chrom, hit_id, cumsum(c(TRUE, s[-1] != e[-.N])))]
  frag <- best[, .(fs = s[1], fe = e[.N]), by = .(grp, chrom, hit_id)]
  frag <- frag[fe - fs >= min_frag]
  out <- h[frag, on = .(hit_id)]
  # proportional re-scaling of TE coordinates and stats for trimmed pieces
  out[, frac_s := (fs - qs) / (qe - qs)]
  out[, frac_e := (fe - qs) / (qe - qs)]
  out[, tl := te - ts]
  out[strand == "+", `:=`(nts = ts + round(frac_s * tl), nte = ts + round(frac_e * tl))]
  out[strand == "-", `:=`(nts = te - round(frac_e * tl), nte = te - round(frac_s * tl))]
  out[, f := frac_e - frac_s]
  out[, `:=`(n_match = round(n_match * f), block = round(block * f),
             score = round(score * f), n_mis = round(n_mis * f),
             n_del = round(n_del * f), n_ins = round(n_ins * f))]
  out[, `:=`(qs = fs, qe = fe, ts = nts, te = pmax(nte, nts + 1))]
  out[, c("fs", "fe", "frac_s", "frac_e", "tl", "nts", "nte", "f", "grp", "prio") := NULL]
  setorder(out, chrom, qs, qe)
  out[]
}

# After overlap resolution, merge consecutive pieces of the same chain that
# FastGA split at box boundaries or around a short unaligned stretch: the gap
# must be short (<= max_gap) and of about the same length on genome and TE
# (|gap_genome - gap_TE| <= max_indel), so a continuous copy is reported as
# one line as RepeatMasker does.  Bridged bases are counted as mismatches /
# indels in the statistics.
merge_adjacent <- function(h, max_gap = 100, max_indel = 10) {
  if (nrow(h) < 2) return(h)
  h <- copy(h)
  setorder(h, chrom, chain, qs)
  h[, `:=`(pq = shift(qe), pts = shift(ts), pte = shift(te)), by = .(chrom, chain)]
  h[, gq := qs - pq]
  h[, gt := fifelse(strand == "+", ts - pte, pts - te)]
  h[, join := !is.na(pq) & gq >= -max_indel & gt >= -max_indel &
              pmax(gq, gt) <= max_gap & abs(gq - gt) <= max_indel]
  h[is.na(join), join := FALSE]
  h[, `:=`(b_mis = fifelse(join, pmax(0, pmin(gq, gt)), 0),
           b_ins = fifelse(join, pmax(0, gq - pmax(gt, 0)), 0),
           b_del = fifelse(join, pmax(0, gt - pmax(gq, 0)), 0))]
  h[, g := cumsum(!join)]
  out <- h[, .(chrom = chrom[1], clen = clen[1], qs = min(qs), qe = max(qe),
               strand = strand[1], te_name = te_name[1], te_class = te_class[1],
               tlen = tlen[1], ts = min(ts), te = max(te), n_match = sum(n_match),
               n_mis = sum(n_mis) + sum(b_mis), n_ins = sum(n_ins) + sum(b_ins),
               n_del = sum(n_del) + sum(b_del), score = sum(score),
               chain = chain[1], chain_score = chain_score[1]), by = g]
  out[, g := NULL]
  out <- add_aln_stats(out)
  setorder(out, chrom, qs, qe)
  out[]
}

# Flag TE fragments FULLY contained in a tandem repeat (no partial overlaps).
flag_tr_contained <- function(h, tr) {
  h[, in_tandem := "."]
  if (nrow(h) == 0 || nrow(tr) == 0) return(h[])
  x <- h[, .(row = .I, chrom, s1 = qs, e1 = qe - 1)]
  y <- tr[, .(chrom, s1 = start, e1 = end - 1, tr_id)]
  setkey(y, chrom, s1, e1)
  ov <- foverlaps(x, y, type = "within", nomatch = NULL)
  if (nrow(ov)) {
    ov <- ov[, .(tr_id = paste(unique(tr_id), collapse = ",")), by = row]
    h[ov$row, in_tandem := ov$tr_id]
  }
  h[]
}

# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------

write_te_table <- function(h, file) {
  out <- h[, .(score = as.integer(score), perc_div = pdiv, perc_del = pdel,
               perc_ins = pins, seqid = chrom,
               q_start = as.integer(qs + 1), q_end = as.integer(qe),
               q_left = as.integer(clen - qe), strand,
               repeat_name = te_name, class_family = te_class,
               r_start = as.integer(ts + 1), r_end = as.integer(te),
               r_left = as.integer(tlen - te), ID = id,
               in_tandem_repeat = in_tandem)]
  for (v in intersect(c("copy_type", "domains", "n_domains"), names(h)))   # only with --pantera
    set(out, j = v, value = h[[v]])
  fwrite(out, file, sep = "\t", quote = FALSE, scipen = 50)
  invisible(out)
}

# TE class colours: column 'color', or 'color_colorblind' with --colorblind
load_te_colors <- function(file, colorblind = FALSE) {
  pal <- fread(file, sep = "\t", header = TRUE)
  if (colorblind) {
    if (!"color_colorblind" %in% names(pal)) stop("no color_colorblind column in ", file, call. = FALSE)
    pal[, color := color_colorblind]
  }
  rgb <- col2rgb(pal$color)
  pal[, rgb := paste(rgb[1, ], rgb[2, ], rgb[3, ], sep = ",")]
  pal[]
}

# One colour per top-level class (LINE, SINE, LTR, DNA, ...), the same as in
# plot_te_content.R; families of a class (LINE/L1, LINE/RTE) share its colour.
te_color <- function(cls, pal) {
  top <- sub("/.*$", "", cls)
  col <- pal$rgb[match(top, pal$class)]
  miss <- is.na(col); col[miss] <- pal$rgb[match("Other", pal$class)]
  col
}

# TE fragments fully inside a tandem repeat are drawn in their class colour at
# 70% transparency.  Genome browsers do not read alpha from feature colours
# (IGV desktop and BED itemRgb take RGB only; an 8-digit hex colour is not
# recognised), so the colour is pre-blended with white: 30% colour + 70% white,
# which is how a 70%-transparent colour looks on a white background.
TANDEM_TRANSPARENCY <- 0.7
fade_rgb <- function(rgb, fade, transparency = TANDEM_TRANSPARENCY) {
  if (!any(fade)) return(rgb)
  v <- matrix(as.numeric(unlist(strsplit(rgb[fade], ","))), nrow = 3)
  v <- round((1 - transparency) * v + transparency * 255)
  rgb[fade] <- paste(v[1, ], v[2, ], v[3, ], sep = ",")
  rgb
}

write_te_bed <- function(h, file, pal, track_name = "FastGA_TE_annotation") {
  if (nrow(h) == 0) {
    writeLines(sprintf('track name="%s" description="TE annotation (FastGA), coloured by TE class" itemRgb="On"', track_name), file)
    return(invisible(NULL))
  }
  out <- h[, .(chrom, start = as.integer(qs), end = as.integer(qe),
               name = paste0(te_name, "#", te_class),
               score = as.integer(pmax(0, pmin(1000, round(10 * (100 - pdiv))))),
               strand, thickStart = as.integer(qs), thickEnd = as.integer(qe),
               itemRgb = fade_rgb(te_color(te_class, pal), in_tandem != "."))]
  con <- file(file, "w")
  writeLines(sprintf('track name="%s" description="TE annotation (FastGA), coloured by TE class" itemRgb="On"',
                     track_name), con)
  close(con)
  fwrite(out, file, sep = "\t", col.names = FALSE, append = TRUE, quote = FALSE,
         scipen = 50)
  invisible(out)
}

gff_escape <- function(x) gsub(";", "%3B", gsub("=", "%3D", gsub(",", "%2C", x, fixed = TRUE), fixed = TRUE), fixed = TRUE)

write_te_gff <- function(h, file, pal, source = "tenote") {
  if (nrow(h) == 0) { writeLines("##gff-version 3", file); return(invisible(NULL)) }
  rgb <- fade_rgb(te_color(h$te_class, pal), h$in_tandem != ".")
  hex <- vapply(strsplit(rgb, ","), function(v)
    sprintf("#%02X%02X%02X", as.integer(v[1]), as.integer(v[2]), as.integer(v[3])), "")
  out <- h[, .(seqid = chrom, source = source, type = "dispersed_repeat",
               start = as.integer(qs + 1), end = as.integer(qe),
               score = as.integer(score), strand, phase = ".",
               attr = paste0("ID=TE", seq_len(.N), "_", id,
                             ";Name=", gff_escape(te_name),
                             ";Target=", gff_escape(te_name), " ", ts + 1, " ", te, " +",
                             ";class=", gff_escape(te_class),
                             ";perc_div=", pdiv,
                             ";in_tandem_repeat=", in_tandem,
                             if ("copy_type" %in% names(h)) paste0(";copy_type=", copy_type),
                             if ("domains" %in% names(h)) paste0(";domains=", domains, ";n_domains=", n_domains),
                             ";color=", hex))]
  con <- file(file, "w")
  writeLines("##gff-version 3", con)
  close(con)
  fwrite(out, file, sep = "\t", col.names = FALSE, append = TRUE, quote = FALSE,
         scipen = 50)
  invisible(out)
}

# ---------------------------------------------------------------------------
# Post-processing of the trimmed hits in bounded memory.
#
# R needs roughly 10x the size of the trimmed-hit text while chaining and
# resolving overlaps, so a large file is cut into genome windows of about
# `window_bytes` each.  A long sequence gets several consecutive windows,
# processed in order; small sequences are pooled whole into shared windows.
# Between consecutive windows of a sequence the cut is moved to a position
# that no hit overlaps and no chain can bridge (gap > margin); the hits after
# it are carried into the next window.  The result is the same as processing
# the whole sequence at once (the original input order, used to break exact
# ties, is kept in an extra column).  Independent sequences run in parallel,
# as many at a time as the memory budget allows.

physical_mem_gb <- function() {
  v <- Sys.getenv("TENOTE_MEM_GB")
  if (nzchar(v)) return(as.numeric(v))
  if (file.exists("/proc/meminfo")) {
    l <- grep("^MemTotal:", readLines("/proc/meminfo"), value = TRUE)
    if (length(l)) return(as.numeric(gsub("[^0-9]", "", l)) / 1024^2)
  }
  b <- suppressWarnings(tryCatch(as.numeric(system("sysctl -n hw.memsize 2>/dev/null", intern = TRUE)),
                                 error = function(e) NA))
  if (length(b) == 1 && !is.na(b)) return(b / 1024^3)
  16
}

process_trimmed <- function(trimmed, seqlen, annotate, genome_is_query, threads,
                            margin = 501, step = message,
                            window_bytes = WINDOW_BYTES) {
  sz <- file.size(trimmed)
  if (sz <= window_bytes) {
    step(sprintf("chaining and resolving overlaps: %.0f MB of trimmed alignments", sz / 1e6))
    return(annotate(read_trimmed(trimmed, genome_is_query)))
  }
  # windows: at most ~100 (+ pools), so the split keeps < 200 files open
  nwin <- min(100, ceiling(sz / window_bytes))
  W <- ceiling(sum(seqlen$len) / nwin)
  sl <- copy(seqlen)
  sl[, big := len >= W]
  sl[, nw := ifelse(big, ceiling(len / W), 1)]
  sl[, pool := ifelse(big, NA_real_, floor(cumsum(ifelse(big, 0, len)) / W))]
  sl[big == TRUE, base := cumsum(nw) - nw]
  nbig <- sl[big == TRUE, sum(nw)]
  sl[big == FALSE, base := nbig + match(pool, unique(pool)) - 1]
  sl[, wsize := ifelse(big, W, 0)]
  map <- paste0(trimmed, ".map")
  fwrite(sl[, .(chrom, base, wsize)], map, sep = "\t", col.names = FALSE)
  pre <- paste0(trimmed, ".w")
  unlink(Sys.glob(paste0(pre, "*")))
  C <- if (genome_is_query) 1 else 6
  Q <- if (genome_is_query) 3 else 8
  awk <- paste0("FNR == NR { B[$1] = $2; S[$1] = $3; next } ",
                "{ c = $", C, "; if (!(c in B)) { print \"unknown sequence \" c > \"/dev/stderr\"; exit 1 } ",
                "k = B[c]; if (S[c] > 0) k += int($", Q, " / S[c]); ",
                "f = sprintf(\"%s%05d\", P, k); print $0 \"\\t\" NR - NM > f }")
  step(sprintf("splitting %.0f MB of trimmed alignments into genome windows", sz / 1e6))
  nm <- length(readLines(map))
  run_cmd("awk", c("-F", "\t", "-v", paste0("P=", pre), "-v", paste0("NM=", nm), awk, map, trimmed))
  unlink(map)
  wfile <- function(k) sprintf("%s%05d", pre, k)
  # tasks: the windows of each long sequence (in order), or one pooled window
  tasks <- c(lapply(which(sl$big), function(i) wfile(sl$base[i] + seq_len(sl$nw[i]) - 1)),
             lapply(sort(unique(sl$base[!sl$big])), wfile))
  tasks <- lapply(tasks, function(f) f[file.exists(f)])
  tasks <- tasks[lengths(tasks) > 0]
  tsz <- vapply(tasks, function(f) max(file.size(f)), 0)
  tasks <- tasks[order(-tsz)]
  budget <- 0.6 * physical_mem_gb() * 1024^3
  cores <- max(1L, min(threads, length(tasks), floor(budget / (12 * max(tsz)))))
  step(sprintf("chaining and resolving overlaps: %d windows in %d tasks, %d in parallel (memory %.0f GB)",
               sum(lengths(tasks)), length(tasks), cores, physical_mem_gb()))
  run_task <- function(ti) {
    files <- tasks[[ti]]; carry <- NULL; out <- vector("list", length(files))
    for (k in seq_along(files)) {
      h <- read_trimmed(files[k], genome_is_query, keep_order = TRUE)
      if (!is.null(carry)) h <- rbind(carry, h)
      carry <- NULL
      setorder(h, nr)
      if (k < length(files) && nrow(h) > 1) {
        qs <- sort(h$qs); qe <- h$qe[order(h$qs)]
        cm <- cummax(qe)
        cut_ok <- which(qs[-1] > cm[-length(cm)] + margin)
        if (length(cut_ok)) {
          cutpos <- qs[max(cut_ok) + 1]
          carry <- h[qs >= cutpos]; h <- h[qs < cutpos]
        } else { carry <- h; h <- h[0] }
      }
      h[, nr := NULL]
      r <- annotate(h)
      if (nrow(r)) r[, chain := as.numeric(chain) + (ti * 1000 + k) * 1e10]
      out[[k]] <- r
      unlink(files[k])
    }
    rbindlist(out, fill = TRUE)
  }
  res <- parallel::mclapply(seq_along(tasks), run_task, mc.cores = cores, mc.preschedule = FALSE)
  err <- vapply(res, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  if (any(err)) stop("processing of trimmed alignments failed (out of memory? lower TENOTE_WINDOW_BYTES): ",
                     paste(unlist(res[err]), collapse = "; "))
  unlink(Sys.glob(paste0(pre, "*")))
  rbindlist(res, fill = TRUE)
}

# Warn when the work directory's disk looks too small.  Peak use is roughly
# 10 bytes per genome base with a large, redundant library (FastGA's .1aln,
# the trimmed hits and their per-window copy); much less with small libraries.
check_disk <- function(dir, genome) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  free_kb <- suppressWarnings(tryCatch(
    as.numeric(strsplit(tail(system(sprintf("df -Pk %s", shQuote(dir)), intern = TRUE), 1), " +")[[1]][4]),
    error = function(e) NA))
  if (is.na(free_kb)) return(invisible(NULL))
  gsz <- file.size(genome) * (if (grepl("\\.gz$", genome)) 3.5 else 1)  # ~ bases
  need_gb <- 10 * gsz / 1e9
  free_gb <- free_kb / 1024^2
  msg(sprintf("disk: %.0f GB free in %s (a large library may need up to ~%.1f GB)", free_gb, dir, need_gb))
  if (free_gb < need_gb)
    msg("warning: free disk space may be too small for this genome; FasTAN/FastGA write ",
        "truncated files when the disk fills up")
  invisible(NULL)
}

# ---- IGV session ----------------------------------------------------------
# TRUE for a BGZF (bgzip) file: gzip with a 'BC' extra field in the first block
is_bgzf <- function(file) {
  b <- tryCatch(readBin(file, "raw", 14L), error = function(e) raw(0))
  length(b) == 14L && identical(b[1:4], as.raw(c(0x1f, 0x8b, 0x08, 0x04))) &&
    identical(b[13:14], charToRaw("BC"))
}
xml_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE); gsub('"', "&quot;", x, fixed = TRUE)
}
# The genome file IGV should load, and what is still missing for that (NULL if
# nothing).  IGV reads a plain FASTA (it makes the .fai itself) or a bgzip
# FASTA with .fai and .gzi; it cannot read an ordinary gzip FASTA.
igv_genome <- function(genome) {
  if (!grepl("\\.gz$", genome)) return(list(path = genome, todo = NULL))
  if (is_bgzf(genome)) {
    ok <- file.exists(paste0(genome, ".fai")) && file.exists(paste0(genome, ".gzi"))
    return(list(path = genome, todo = if (!ok) sprintf("samtools faidx %s", shQuote(genome))))
  }
  plain <- sub("\\.gz$", "", genome)
  list(path = plain,
       todo = if (!file.exists(plain)) sprintf("gzip -dc %s > %s", shQuote(genome), shQuote(plain)))
}
# Session file (File > Open Session in IGV) that loads the genome, the TE
# track and the tandem-repeat track.  The tracks are given relative to the
# session file, which lies beside them; the genome by its full path.
# The TE track is the GFF3, not the BED: IGV colours it the same (its 'color'
# attribute) and a click on a TE lists all its attributes (class, divergence,
# position on the consensus, copy_type with --pantera).
write_igv_session <- function(file, genome, te_gff, tr_bed) {
  g <- igv_genome(genome)
  res <- c(te_gff, tr_bed); id <- xml_escape(basename(res))
  type <- c("gff3", "bed")
  nm <- c("TEs", "Tandem repeats"); mode <- c("EXPANDED", "COLLAPSED")
  writeLines(c(
    '<?xml version="1.0" encoding="UTF-8" standalone="no"?>',
    sprintf('<Session genome="%s" locus="All" version="8">', xml_escape(g$path)),
    '    <Resources>',
    sprintf('        <Resource path="%s" type="%s"/>', id, type),
    '    </Resources>',
    '    <Panel name="FeaturePanel">',
    sprintf('        <Track id="%s" name="%s" displayMode="%s" visible="true"/>', id, nm, mode),
    '    </Panel>',
    '</Session>'), file)
  invisible(g)
}

# ---- panteraGA run folder (-p) ---------------------------------------------
# The library and the stats file of a panteraGA run folder.
pantera_files <- function(dir) {
  if (!dir.exists(dir)) stop("--pantera: not a folder: ", dir, call. = FALSE)
  lib <- list.files(dir, pattern = "-pantera-final\\.fa$", full.names = TRUE)
  if (length(lib) != 1)
    stop("--pantera: expected one *-pantera-final.fa in ", dir, ", found ", length(lib),
         if (length(lib)) paste0(" (", paste(basename(lib), collapse = ", "), ")"), call. = FALSE)
  stats <- sub("\\.fa$", ".stats.tsv", lib)
  if (!file.exists(stats)) stop("--pantera: no ", basename(stats), " in ", dir, call. = FALSE)
  domains <- sub("-final\\.fa$", "-domains.tsv", lib)
  list(library = lib, stats = stats, domains = if (file.exists(domains)) domains)
}
# name, length and terminal repeat (LTR or TIR) of each element
read_pantera_stats <- function(file) {
  st <- fread(file, sep = "\t", quote = "", header = TRUE)
  need <- c("name", "TE_len", "struct_type", "struct_len", "left_gap", "right_gap")
  if (length(miss <- setdiff(need, names(st))))
    stop(basename(file), " lacks the column(s) ", paste(miss, collapse = ", "), call. = FALSE)
  num <- function(x) fcoalesce(suppressWarnings(as.numeric(x)), 0)
  st[, .(name = as.character(name), TE_len = as.numeric(TE_len),
         struct_type = fcoalesce(as.character(struct_type), ""),
         struct_len = num(struct_len), left_gap = num(left_gap), right_gap = num(right_gap))]
}
# Adds 'copy_type' to the TE fragments: what each copy (the fragments sharing an
# id) keeps of its consensus.
#   full_length        reaches both ends and covers >= min_cover of the consensus
#   internal_deletion  reaches both ends, covers less
#   5_truncated        reaches the 3' end only (the usual LINE copy)
#   3_truncated        reaches the 5' end only
#   internal_fragment  reaches neither end
# and, for elements with terminal LTRs in the stats, copies that lie within
# one LTR:
#   solo_LTR           covers >= min_cover of the LTR, and no other copy of the
#                      element lies within 'flank' bp
#   LTR_fragment       the other ones: a shorter piece, or an LTR beside other
#                      pieces of the element (a broken-up copy)
# The two LTRs of an element are alike, so which one such a copy is placed on
# says nothing.
# An end is reached within max(end_tol, 2% of the consensus) bp.  A terminal
# repeat counts as terminal when its gaps to the ends are <= term_gap bp, as in
# panteraGA.  Elements missing in the stats get ".".
add_copy_type <- function(h, st, end_tol = 20, min_cover = 0.8, flank = 1000, term_gap = 8) {
  h <- copy(h)
  if (nrow(h) == 0) { h[, copy_type := character()]; return(h) }
  h[, row := .I]
  # bp of the consensus covered by each copy (union of its fragments)
  x <- h[order(id, ts, te), .(id, ts, te)]
  x[, prev := shift(cummax(te), fill = -Inf), by = id]
  cp <- x[, .(a = min(ts), b = max(te), cov = sum(pmax(0, te - pmax(ts, prev)))), by = id]
  one <- h[, .(chrom = chrom[1], lo = min(qs), hi = max(qe), te_name = te_name[1],
               key = paste0(te_name[1], "#", te_class[1]), L = tlen[1]), by = id]
  cp <- one[cp, on = "id"]
  k <- match(cp$key, st$name)
  cp[, tol := pmax(end_tol, 0.02 * L)]
  cp[, `:=`(has5 = a <= tol, has3 = b >= L - tol)]
  cp[, type := fifelse(has5 & has3, fifelse(cov >= min_cover * L, "full_length", "internal_deletion"),
                fifelse(has3, "5_truncated", fifelse(has5, "3_truncated", "internal_fragment")))]
  # copies that are one LTR and nothing else
  cp[, `:=`(sl = st$struct_len[k], lg = st$left_gap[k], rg = st$right_gap[k])]
  cp[, ltr := !is.na(k) & st$struct_type[k] == "LTR" & sl > 0 & lg <= term_gap & rg <= term_gap]
  cp[is.na(ltr), ltr := FALSE]
  cp[, inltr := ltr & ((a >= lg - tol & b <= lg + sl + tol) | (a >= L - rg - sl - tol & b <= L - rg + tol))]
  cp[inltr == TRUE, type := "LTR_fragment"]
  cp[, cand := inltr & (b - a) >= min_cover * sl]
  if (any(cp$cand)) {
    q <- cp[cand == TRUE, .(chrom, te_name, lo = lo - flank, hi = hi + flank, cid = id)]
    nb <- h[q, on = .(chrom, te_name, qs < hi, qe > lo), nomatch = NULL, allow.cartesian = TRUE,
            .(cid, id = x.id)][id != cid]
    cp[cand == TRUE & !id %in% nb$cid, type := "solo_LTR"]
  }
  cp[is.na(k), type := "."]
  h[, copy_type := cp$type[match(id, cp$id)]]
  setorder(h, row); h[, row := NULL]
  h[]
}

# Protein domains of the elements (<lib>-pantera-domains.tsv): name, domain,
# start, end (1-based, inclusive, on the consensus).
read_pantera_domains <- function(file) {
  d <- fread(file, sep = "\t", quote = "", header = TRUE)
  need <- c("name", "domain", "start", "end")
  if (length(miss <- setdiff(need, names(d))))
    stop(basename(file), " lacks the column(s) ", paste(miss, collapse = ", "), call. = FALSE)
  d <- d[, .(name = as.character(name), domain = as.character(domain),
             ds = as.numeric(start) - 1, de = as.numeric(end))]
  d[!is.na(ds) & !is.na(de) & de > ds]
}
# Adds 'domains' and 'n_domains' to the TE fragments, per copy (the fragments
# sharing an id):
#   domains    the domains of its element that the copy spans, in consensus
#              order (GAG,RT,INT); "." if none.  A domain is spanned when the
#              copy aligns to >= min_cover of one of its hits on the consensus
#   n_domains  spanned/known for the element (3/5); "." for an element with no
#              domain in the file
# This is about which part of the consensus the copy has, not about its own
# sequence: a spanned domain can still carry stop codons or frameshifts.
add_domains <- function(h, dom, min_cover = 0.8) {
  h <- copy(h)
  h[, `:=`(domains = ".", n_domains = ".")]
  if (nrow(h) == 0 || nrow(dom) == 0) return(h[])
  h[, key := paste0(te_name, "#", te_class)]
  dom <- dom[name %chin% unique(h$key)]
  if (nrow(dom) == 0) { h[, key := NULL]; return(h[]) }
  dom[, hit := .I]
  # known domains of each element, in consensus order
  first <- dom[, .(pos = min(ds)), by = .(name, domain)][order(name, pos)]
  known <- first[, .(n_known = .N), by = name]
  # bp of each domain hit that each copy aligns to
  ov <- dom[h[, .(id, key, ts, te)], on = .(name = key, ds < te, de > ts), nomatch = NULL,
            allow.cartesian = TRUE, .(id, hit, domain, len = x.de - x.ds,
                                      bp = pmin(x.de, i.te) - pmax(x.ds, i.ts))]
  per <- ov[, .(frac = min(1, sum(bp) / len[1])), by = .(id, hit, domain)]
  per <- per[frac >= min_cover, .(id, domain)]
  per <- unique(per)
  cp <- unique(h[, .(id, key)])
  if (nrow(per)) {
    per <- cp[per, on = "id"]
    per <- first[per, on = .(name = key, domain)][order(id, pos)]
    got <- per[, .(domains = paste(domain, collapse = ","), n = .N), by = id]
    cp <- got[cp, on = "id"]
  } else cp[, `:=`(domains = NA_character_, n = NA_integer_)]
  cp <- known[cp, on = .(name = key)]
  cp[, n_domains := fifelse(is.na(n_known), ".", paste0(fcoalesce(n, 0L), "/", n_known))]
  cp[is.na(domains), domains := "."]
  k <- match(h$id, cp$id)
  h[, `:=`(domains = cp$domains[k], n_domains = cp$n_domains[k], key = NULL)]
  h[]
}
