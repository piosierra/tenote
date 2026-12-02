# bench.R -- comparison of tenote output with a RepeatMasker .out file
suppressPackageStartupMessages(library(data.table))

read_rm_out <- function(file, drop_simple = TRUE) {
  rm <- fread(cmd = sprintf("awk 'NR>3{print $1,$2,$3,$4,$5,$6,$7,$9,$10,$11,$15}' %s", shQuote(file)),
              header = FALSE, sep = " ",
              col.names = c("score", "pdiv", "pdel", "pins", "chrom", "qb", "qe",
                            "strand", "te_name", "te_class", "id"))
  rm[, `:=`(qs = qb - 1, strand = fifelse(strand == "C", "-", "+"))]
  if (drop_simple)
    rm <- rm[!te_class %in% c("Simple_repeat", "Low_complexity", "Satellite")]
  rm[, .(chrom, qs, qe, strand, te_name, te_class, score, pdiv, id)]
}

read_tool_out <- function(file) {
  t <- fread(file, sep = "\t")
  t[, .(chrom = seqid, qs = q_start - 1, qe = q_end, strand,
        te_name = repeat_name, te_class = class_family, score, pdiv = perc_div,
        id = ID, in_tandem = in_tandem_repeat)]
}

union_iv <- function(x) {
  x <- x[, .(chrom, qs, qe)]
  setorder(x, chrom, qs, qe)
  x[, g := cumsum(c(1, (qs[-1] > cummax(qe)[-.N]))), by = chrom]
  x[, .(qs = min(qs), qe = max(qe)), by = .(chrom, g)][, g := NULL][]
}

bp <- function(x) sum(as.numeric(x$qe - x$qs))

# overlap (bp) between two interval sets, optionally requiring a label match
pair_overlap <- function(a, b) {
  A <- a[, .(chrom, s1 = qs, e1 = qe - 1, a_row = .I, a_name = te_name, a_cls = te_class)]
  B <- b[, .(chrom, s1 = qs, e1 = qe - 1, b_name = te_name, b_cls = te_class)]
  setkey(B, chrom, s1, e1)
  ov <- foverlaps(A, B, nomatch = NULL)
  ov[, ol := pmin(e1, i.e1) - pmax(s1, i.s1) + 1]
  ov[]
}

top_class <- function(x) sub("/.*$", "", x)

compare_to_rm <- function(tool, rm) {
  U_rm <- union_iv(rm); U_t <- union_iv(tool)
  inter <- pair_overlap(U_rm[, .(chrom, qs, qe, te_name = "", te_class = "")],
                        U_t[, .(chrom, qs, qe, te_name = "", te_class = "")])
  inter_bp <- sum(as.numeric(inter$ol))
  ov <- pair_overlap(rm, tool)
  same_fam <- sum(as.numeric(ov[a_name == b_name, ol]))
  same_cls <- sum(as.numeric(ov[top_class(a_cls) == top_class(b_cls), ol]))
  # element level: fraction of each RM hit covered (any / same family)
  rm_len <- rm[, qe - qs]
  cov_any <- ov[, .(c = sum(ol)), by = a_row]
  cov_fam <- ov[a_name == b_name, .(c = sum(ol)), by = a_row]
  fa <- numeric(nrow(rm)); fa[cov_any$a_row] <- cov_any$c
  ff <- numeric(nrow(rm)); ff[cov_fam$a_row] <- cov_fam$c
  fa <- pmin(1, fa / rm_len); ff <- pmin(1, ff / rm_len)
  # tool hits with no RM support
  ov2 <- pair_overlap(tool, union_iv(rm)[, .(chrom, qs, qe, te_name = "", te_class = "")])
  t_cov <- numeric(nrow(tool)); cc <- ov2[, .(c = sum(ol)), by = a_row]
  t_cov[cc$a_row] <- cc$c; t_cov <- t_cov / tool[, qe - qs]
  list(
    summary = data.table(
      rm_hits = nrow(rm), tool_hits = nrow(tool),
      rm_bp = bp(U_rm), tool_bp = bp(U_t), shared_bp = inter_bp,
      bp_sensitivity = round(inter_bp / bp(U_rm), 4),
      bp_precision = round(inter_bp / bp(U_t), 4),
      same_family_bp_frac = round(same_fam / bp(U_rm), 4),
      same_class_bp_frac = round(same_cls / bp(U_rm), 4),
      rm_hits_found_50pct = round(mean(fa >= 0.5), 4),
      rm_hits_found_50pct_same_family = round(mean(ff >= 0.5), 4),
      tool_hits_unsupported = round(mean(t_cov < 0.1), 4)),
    rm_cov_any = fa, rm_cov_fam = ff, rm_len = rm_len, tool_cov = t_cov)
}

by_length_bin <- function(cmp, rm) {
  bins <- cut(cmp$rm_len, c(0, 50, 100, 200, 500, 1000, 5000, Inf),
              labels = c("1-50", "51-100", "101-200", "201-500", "501-1000",
                         "1001-5000", ">5000"))
  data.table(len_bin = bins, any = cmp$rm_cov_any >= 0.5,
             fam = cmp$rm_cov_fam >= 0.5, len = cmp$rm_len)[
    , .(rm_hits = .N, rm_bp = sum(len), found_any = round(mean(any), 3),
        found_same_family = round(mean(fam), 3)), keyby = len_bin]
}

by_family <- function(tool, rm) {
  ov <- pair_overlap(rm, tool)
  shared <- ov[a_name == b_name, .(shared_bp = sum(as.numeric(ol))), by = .(te_name = a_name)]
  r <- rm[, .(rm_hits = .N, rm_bp = sum(as.numeric(qe - qs))), by = .(te_name, te_class)]
  t <- tool[, .(tool_hits = .N, tool_bp = sum(as.numeric(qe - qs))), by = .(te_name)]
  out <- merge(merge(r, t, by = "te_name", all = TRUE), shared, by = "te_name", all = TRUE)
  for (j in c("rm_hits", "rm_bp", "tool_hits", "tool_bp", "shared_bp"))
    set(out, which(is.na(out[[j]])), j, 0)
  out[, recall_bp := round(shared_bp / pmax(1, rm_bp), 3)]
  setorder(out, -rm_bp)
  out[]
}
