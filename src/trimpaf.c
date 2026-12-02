/* trimpaf.c -- exact re-scoring and local trimming of FastGA PAF alignments.
 *
 * A C version of tenote's R/trim_paf.awk, with identical output; about two
 * orders of magnitude faster, so it can read ALNtoPAF's output from a pipe
 * and the (very large) PAF with CIGAR strings never has to be written to disk.
 *
 * Input : PAF with a cg:Z: CIGAR ('=' 'X' 'I' 'D' 'M'), on stdin or a file.
 *         I consumes source1 only, D source2 only; the CIGAR walks source2
 *         forward and source1 backward on the '-' strand.
 * Output: n1 l1 s1 e1 strand n2 l2 s2 e2 matches mismatches I D score, one
 *         line per maximal-scoring segment (recursive Kadane on CIGAR runs).
 *
 * Usage : tenote_trimpaf [-m MA] [-x MI] [-o GO] [-e GE] [-s MINSCORE] [-l MINLEN] [file.paf]
 * Build : cc -O2 -o tenote_trimpaf trimpaf.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

typedef long long ll;

static ll MA = 2, MI = 3, GO = 5, GE = 2, MINSCORE = 30, MINLEN = 20;

static ll *sc, *P1, *P2, *CM, *CX, *CI, *CD, *LO, *HI;
static size_t cap = 0;

static void grow(size_t n)
{ if (n + 2 <= cap) return;
  while (cap < n + 2) cap = cap ? 2 * cap : 4096;
#define RE(p) do { p = realloc(p, cap * sizeof(ll)); if (!p) { fprintf(stderr, "trimpaf: out of memory\n"); exit(1); } } while (0)
  RE(sc); RE(P1); RE(P2); RE(CM); RE(CX); RE(CI); RE(CD); RE(LO); RE(HI);
}

int main(int argc, char *argv[])
{ int c;
  while ((c = getopt(argc, argv, "m:x:o:e:s:l:")) != -1)
    switch (c)
      { case 'm': MA = atoll(optarg); break;
        case 'x': MI = atoll(optarg); break;
        case 'o': GO = atoll(optarg); break;
        case 'e': GE = atoll(optarg); break;
        case 's': MINSCORE = atoll(optarg); break;
        case 'l': MINLEN = atoll(optarg); break;
        default:
          fprintf(stderr, "Usage: tenote_trimpaf [-m MA] [-x MI] [-o GO] [-e GE] [-s MINSCORE] [-l MINLEN] [file.paf]\n");
          return 1;
      }
  FILE *in = stdin;
  if (optind < argc && strcmp(argv[optind], "-") != 0)
    { in = fopen(argv[optind], "r");
      if (!in) { fprintf(stderr, "trimpaf: cannot open %s\n", argv[optind]); return 1; }
    }
  static char obuf[1 << 20];
  setvbuf(stdout, obuf, _IOFBF, sizeof(obuf));

  char *line = NULL; size_t lcap = 0; ssize_t len;
  char *f[13];
  while ((len = getline(&line, &lcap, in)) > 0)
    { if (line[len - 1] == '\n') line[--len] = 0;
      /* split the first 12 fields; the rest are tags */
      int nf = 0; char *p = line, *cig = NULL;
      while (nf < 12)
        { f[nf++] = p;
          char *t = strchr(p, '\t');
          if (!t) { p = NULL; break; }
          *t = 0; p = t + 1;
        }
      if (nf < 12 || !p) continue;
      while (p && *p)
        { char *t = strchr(p, '\t');
          if (t) *t = 0;
          if (strncmp(p, "cg:Z:", 5) == 0) { cig = p + 5; break; }
          p = t ? t + 1 : NULL;
        }
      if (!cig || !*cig) continue;

      ll q0 = atoll(f[2]), q1 = atoll(f[3]), t0 = atoll(f[7]);
      int minus = !(f[4][0] == '+' && f[4][1] == 0);

      /* parse CIGAR runs */
      size_t n = 0; char *s = cig;
      grow(strlen(cig));
      P1[0] = P2[0] = CM[0] = CX[0] = CI[0] = CD[0] = 0;
      while (*s)
        { ll l = 0;
          while (*s >= '0' && *s <= '9') l = l * 10 + (*s++ - '0');
          char op = *s ? *s++ : 'D';
          n++;
          P1[n] = P1[n-1]; P2[n] = P2[n-1];
          CM[n] = CM[n-1]; CX[n] = CX[n-1]; CI[n] = CI[n-1]; CD[n] = CD[n-1];
          if (op == '=' || op == 'M') { sc[n] = MA * l; P1[n] += l; P2[n] += l; CM[n] += l; }
          else if (op == 'X')         { sc[n] = -MI * l; P1[n] += l; P2[n] += l; CX[n] += l; }
          else if (op == 'I')         { sc[n] = -(GO + GE * l); P1[n] += l; CI[n] += l; }
          else                        { sc[n] = -(GO + GE * l); P2[n] += l; CD[n] += l; }
        }

      /* recursive (stack based) extraction of maximal scoring segments,
         in the same order as trim_paf.awk */
      size_t top = 1; LO[1] = 1; HI[1] = (ll) n;
      while (top > 0)
        { ll lo = LO[top], hi = HI[top]; top--;
          if (lo > hi) continue;
          ll cur = 0, best = 0, cs = lo, bs = -1, be = -1, k;
          for (k = lo; k <= hi; k++)
            { if (cur <= 0) { cur = 0; cs = k; }
              cur += sc[k];
              if (cur > best) { best = cur; bs = cs; be = k; }
            }
          if (bs < 0 || best < MINSCORE) continue;
          ll a = bs, b = be, s1, e1;
          ll s2 = t0 + P2[a-1], e2 = t0 + P2[b];
          if (!minus) { s1 = q0 + P1[a-1]; e1 = q0 + P1[b]; }
          else        { e1 = q1 - P1[a-1]; s1 = q1 - P1[b]; }
          if (e1 - s1 >= MINLEN)
            printf("%s\t%s\t%lld\t%lld\t%s\t%s\t%s\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\n",
                   f[0], f[1], s1, e1, f[4], f[5], f[6], s2, e2,
                   CM[b]-CM[a-1], CX[b]-CX[a-1], CI[b]-CI[a-1], CD[b]-CD[a-1], best);
          top++; LO[top] = lo; HI[top] = a - 1;
          top++; LO[top] = b + 1; HI[top] = hi;
        }
    }
  if (fflush(stdout) != 0 || ferror(stdout)) { fprintf(stderr, "trimpaf: write error\n"); return 1; }
  return 0;
}
