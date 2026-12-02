#!/usr/bin/env Rscript
# benchmark_vs_rm.R -- compare a tenote .te.tsv with a RepeatMasker .out
#
# Usage: benchmark_vs_rm.R <tenote.te.tsv> <RepeatMasker.out> <out_prefix> [label]
#
# Simple_repeat / Low_complexity / Satellite lines of the .out are ignored (the
# FastGA part of tenote does not annotate them).  Writes
#   <out_prefix>.summary.tsv   global bp / element level agreement
#   <out_prefix>.by_length.tsv recall of RM hits by RM hit length
#   <out_prefix>.by_div.tsv    recall of RM hits by RM divergence
#   <out_prefix>.by_family.tsv per-family bp recall
#   <out_prefix>.by_class.tsv  bp per TE class in both annotations

suppressPackageStartupMessages(library(data.table))
get_script_dir <- function() {
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 0) getwd() else dirname(normalizePath(f))
}
source(file.path(get_script_dir(), "R", "bench.R"))

a <- commandArgs(TRUE)
if (length(a) < 3) stop("Usage: benchmark_vs_rm.R <te.tsv> <rm.out> <out_prefix> [label]")
label <- if (length(a) > 3) a[4] else basename(a[1])
tool <- read_tool_out(a[1])
rm <- read_rm_out(a[2])

cmp <- compare_to_rm(tool, rm)
s <- cbind(label = label, cmp$summary)
fwrite(s, paste0(a[3], ".summary.tsv"), sep = "\t")

bl <- by_length_bin(cmp, rm)
fwrite(cbind(label = label, bl), paste0(a[3], ".by_length.tsv"), sep = "\t")

db <- data.table(div = cut(rm$pdiv, c(-1, 5, 10, 15, 20, 25, 30, 100),
                           labels = c("0-5", "5-10", "10-15", "15-20", "20-25", "25-30", ">30")),
                 any = cmp$rm_cov_any >= .5, fam = cmp$rm_cov_fam >= .5, len = cmp$rm_len)[
  , .(rm_hits = .N, rm_bp = sum(len), found_any = round(mean(any), 3),
      found_same_family = round(mean(fam), 3)), keyby = .(rm_divergence = div)]
fwrite(cbind(label = label, db), paste0(a[3], ".by_div.tsv"), sep = "\t")

fam <- by_family(tool, rm)
fwrite(cbind(label = label, fam), paste0(a[3], ".by_family.tsv"), sep = "\t")

cls <- merge(rm[, .(rm_bp = sum(as.numeric(qe - qs)), rm_hits = .N), by = .(class = te_class)],
             tool[, .(tool_bp = sum(as.numeric(qe - qs)), tool_hits = .N), by = .(class = te_class)],
             by = "class", all = TRUE)
fwrite(cbind(label = label, cls), paste0(a[3], ".by_class.tsv"), sep = "\t")

options(width = 200)
print(s); print(bl); print(db)
