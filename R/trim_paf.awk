# trim_paf.awk -- exact re-scoring and local trimming of FastGA PAF alignments
#
# Input : PAF with a CIGAR tag (cg:Z:, '=' 'X' 'I' 'D' operations), as produced
#         by FastGA -pafx.  I consumes source1 (query) only, D consumes source2.
#         The CIGAR runs along source2 forward; on '-' strand source1 is
#         read backward (reverse complement), as in SAM/minimap2 PAF.
# Output: one tab separated line per maximal-scoring local segment with
#         n1 l1 s1 e1 strand n2 l2 s2 e2 matches mismatches I D score
#
# Why: FastGA's -i similarity floor is applied to whole alignments, and the
# wave aligner can extend a genuine seed hit far into unrelated sequence
# (e.g. satellite arrays) when -i is low.  We re-score every alignment with a
# cross_match/RMBlast-like affine scheme and keep only the maximal scoring
# segments (recursive Kadane on CIGAR runs), so low -i can be used safely.
#
# Variables (set with -v): MA match, MI mismatch, GO gap open, GE gap extend,
# MINSCORE minimum segment score, MINLEN minimum segment length (source1).

BEGIN { FS = OFS = "\t"
        if (MA == "") MA = 2; if (MI == "") MI = 3
        if (GO == "") GO = 5; if (GE == "") GE = 2
        if (MINSCORE == "") MINSCORE = 30; if (MINLEN == "") MINLEN = 20 }

function best_segment(lo, hi,    k, cur, best, cs, bs, be) {
  # max-sum subarray of run scores sc[lo..hi]; sets BS, BE, BSC
  cur = 0; best = 0; cs = lo; bs = -1; be = -1
  for (k = lo; k <= hi; k++) {
    if (cur <= 0) { cur = 0; cs = k }
    cur += sc[k]
    if (cur > best) { best = cur; bs = cs; be = k }
  }
  BS = bs; BE = be; BSC = best
}

{
  cig = ""
  for (f = 13; f <= NF; f++) if (substr($f, 1, 5) == "cg:Z:") { cig = substr($f, 6); break }
  if (cig == "") next
  # Parse the CIGAR in linear time: run lengths with split(), operations by
  # deleting the digits (cutting the string run by run would be quadratic in
  # the CIGAR length).
  nl = split(cig, L, /[=XIDM]/)
  ops = cig; gsub(/[0-9]+/, "", ops)
  n = length(ops)
  P1[0] = 0; P2[0] = 0; CM[0] = 0; CX[0] = 0; CI[0] = 0; CD[0] = 0
  for (j = 1; j <= n; j++) {
    len = L[j] + 0; op = substr(ops, j, 1)
    P1[j] = P1[j-1]; P2[j] = P2[j-1]
    CM[j] = CM[j-1]; CX[j] = CX[j-1]; CI[j] = CI[j-1]; CD[j] = CD[j-1]
    if (op == "=" || op == "M") { sc[j] = MA * len; P1[j] += len; P2[j] += len; CM[j] += len }
    else if (op == "X") { sc[j] = -MI * len; P1[j] += len; P2[j] += len; CX[j] += len }
    else if (op == "I") { sc[j] = -(GO + GE * len); P1[j] += len; CI[j] += len }
    else               { sc[j] = -(GO + GE * len); P2[j] += len; CD[j] += len }
  }
  # recursive (stack based) extraction of maximal scoring segments
  top = 1; LO[1] = 1; HI[1] = n
  while (top > 0) {
    lo = LO[top]; hi = HI[top]; top--
    if (lo > hi) continue
    best_segment(lo, hi)
    if (BS < 0 || BSC < MINSCORE) continue
    a = BS; b = BE
    # CIGAR walks source2 forward; source1 forward on '+', backward on '-'
    s2 = $8 + P2[a-1]; e2 = $8 + P2[b]
    if ($5 == "+") { s1 = $3 + P1[a-1]; e1 = $3 + P1[b] }
    else           { e1 = $4 - P1[a-1]; s1 = $4 - P1[b] }
    if (e1 - s1 >= MINLEN)
      print $1, $2, s1, e1, $5, $6, $7, s2, e2,
            CM[b]-CM[a-1], CX[b]-CX[a-1], CI[b]-CI[a-1], CD[b]-CD[a-1], BSC
    top++; LO[top] = lo; HI[top] = a - 1
    top++; LO[top] = b + 1; HI[top] = hi
  }
  delete sc; delete L; delete P1; delete P2; delete CM; delete CX; delete CI; delete CD
}
