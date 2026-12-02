# filter_aln.awk -- drop FastGA alignment records whose coordinates fall
# outside their contig, before ALNtoPAF reads the file.
#
# Input: a .1aln file as ASCII (ONEview).  The two genome skeletons come first
# ('g' groups with 'S' scaffold, 'C' contig and 'G' gap lines); every
# alignment starts with an 'A' line:  A a_contig a_beg a_end b_contig b_beg b_end
# with contig-relative coordinates.  FastGA occasionally emits an alignment
# that runs past the end of a contig; ALNtoPAF then stops with
# "Subrange ... out of bounds (Get_Contig_Piece)".  Such records (and the
# lines that belong to them, up to the next 'A') are removed and counted.
# Header count lines are dropped; ONEview -b recomputes them.
BEGIN { g = 0; skip = 0; dropped = 0 }
/^[#@+%]/ { next }
$1 == "g" { g++; nc[g] = 0; print; next }
$1 == "C" && g > 0 && g <= 2 { len[g, nc[g]++] = $2; print; next }
$1 == "A" {
  if (nc[1] == 0 || nc[2] == 0) { print "filter_aln: no GDB skeletons in the file; cannot check coordinates" > "/dev/stderr"; exit 1 }
  a = $2; b = $5
  bad = (a >= nc[1] || b >= nc[2] || $3 < 0 || $4 > len[1, a] || $3 > $4 ||
         $6 < 0 || $7 > len[2, b] || $6 > $7)
  if (bad) { dropped++; skip = 1; print "dropped A " $0 > "/dev/stderr"; next }
  skip = 0; print; next
}
skip && $1 !~ /^[ga]$/ { next }
{ skip = 0; print }
END { print "filter_aln: dropped " dropped " alignment(s) with out-of-range coordinates" > "/dev/stderr" }
