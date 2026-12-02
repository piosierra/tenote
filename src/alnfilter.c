/* alnfilter.c -- copy a FastGA .1aln file, dropping alignments whose
 * coordinates fall outside their contig.
 *
 * FastGA occasionally writes an alignment that runs past the end of a contig;
 * ALNtoPAF then stops with "Subrange ... out of bounds (Get_Contig_Piece)".
 * This does the same as tenote's R/filter_aln.awk, but reads and writes the
 * binary file directly with ONElib (from the FASTGA sources), instead of a
 * round trip through ASCII with ONEview.  It is not a change to FastGA.
 *
 * Build:  cc -O2 -o tenote_alnfilter alnfilter.c <FASTGA>/ONElib.c -I<FASTGA> -lpthread -lm -lz
 * Usage:  tenote_alnfilter in.1aln out.1aln
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ONElib.h"

typedef struct { I64 n, max; I64 *len; } Lens;

static void push(Lens *l, I64 v)
{ if (l->n == l->max)
    { l->max = l->max ? 2 * l->max : 1024;
      l->len = realloc(l->len, l->max * sizeof(I64));
      if (l->len == NULL) { fprintf(stderr, "alnfilter: out of memory\n"); exit(1); }
    }
  l->len[l->n++] = v;
}

int main(int argc, char *argv[])
{ OneFile *in, *out;
  Lens     g[2] = { {0, 0, NULL}, {0, 0, NULL} };
  int      grp = 0, skip = 0, i;
  I64      dropped = 0, kept = 0;
  char     t;
  char     cmd[4096];

  if (argc != 3)
    { fprintf(stderr, "Usage: tenote_alnfilter in.1aln out.1aln\n"); return 1; }
  in = oneFileOpenRead(argv[1], NULL, "aln", 1);
  if (in == NULL) { fprintf(stderr, "alnfilter: cannot open %s\n", argv[1]); return 1; }
  out = oneFileOpenWriteFrom(argv[2], in, true, 1);
  if (out == NULL) { fprintf(stderr, "alnfilter: cannot write %s\n", argv[2]); return 1; }
  cmd[0] = 0;
  for (i = 0; i < argc && strlen(cmd) + strlen(argv[i]) + 2 < sizeof(cmd); i++)
    { if (i) strcat(cmd, " "); strcat(cmd, argv[i]); }
  oneAddProvenance(out, "tenote_alnfilter", "1.0", "%s", cmd);

  while ((t = oneReadLine(in)) != 0)
    { switch (t)
        { case 'g':
            grp++; skip = 0;
            break;
          case 'C':
            if (grp >= 1 && grp <= 2) push(&g[grp - 1], oneInt(in, 0));
            break;
          case 'A':
            if (g[0].n == 0 || g[1].n == 0)
              { fprintf(stderr, "alnfilter: %s has no GDB skeletons (older FastGA?); cannot check coordinates\n", argv[1]);
                return 1;
              }
            { I64 a = oneInt(in, 0), ab = oneInt(in, 1), ae = oneInt(in, 2);
              I64 b = oneInt(in, 3), bb = oneInt(in, 4), be = oneInt(in, 5);
              int bad = a < 0 || a >= g[0].n || b < 0 || b >= g[1].n
                     || ab < 0 || ab > ae || ae > g[0].len[a]
                     || bb < 0 || bb > be || be > g[1].len[b];
              if (bad)
                { dropped++; skip = 1;
                  fprintf(stderr, "dropped A %lld %lld %lld %lld %lld %lld\n",
                          (long long) a, (long long) ab, (long long) ae,
                          (long long) b, (long long) bb, (long long) be);
                  continue;
                }
              kept++; skip = 0;
            }
            break;
          case 'a':
            skip = 0;
            break;
          default:
            if (skip) continue;
        }
      oneWriteLineFrom(out, in);
    }
  oneFileClose(out);
  oneFileClose(in);
  fprintf(stderr, "filter_aln: dropped %lld alignment(s) with out-of-range coordinates (%lld kept)\n",
          (long long) dropped, (long long) kept);
  return 0;
}
