# tenote

Fast, library-based transposable element (TE) annotation, similar in spirit to
RepeatMasker, built on Gene Myers' **FasTAN** (tandem repeats) and **FastGA**
(alignment of the genome against a TE library). It is written in R with
data.table, and the main script is `tenote`.

It trades some sensitivity for speed. With FastGA's default settings (and `-f` set from the library) it
recovers about 76% of the bp that RepeatMasker masks on the test chromosome,
and almost everything it reports (99.9% of its bp) is also masked by
RepeatMasker. Young copies are found almost
completely; copies more than about 25% diverged are mostly missed. See
*Benchmark* below.

## Install

```bash
./install_deps.sh /path/to/deps          # clones + builds FastGA and FasTAN, and tenote's two C helpers
export PATH=/path/to/deps/bin:$PATH
# R >= 4.0 with data.table:  apt install r-cran-data.table | conda install r-data.table
```

Other requirements: `awk`, `gzip`, a C compiler and a POSIX shell.

`install_deps.sh` also builds two small C programs of tenote's own (in
`src/`): `tenote_trimpaf`, the alignment re-scoring and trimming (a C version
of `R/trim_paf.awk` with identical output, ~150x faster), and
`tenote_alnfilter` (see Notes). tenote uses them when they are on the PATH and
falls back to the much slower awk scripts otherwise; for large genomes they
matter.

tenote runs on Linux and macOS. Beyond R, FastGA and FasTAN it uses only
`sh`, `awk`, `gzip`, `cat` and `rm`, with no GNU-only options. Its awk scripts
give identical output under gawk, mawk and BWK one-true-awk (the awk shipped
with macOS). On macOS, `install_deps.sh` needs the Xcode command-line tools
(`xcode-select --install`).

Keep the output and work directory on a local disk, not in a cloud-synced
folder (OneDrive, Dropbox, iCloud). The work directory holds indexes and
temporary files several times the genome's size, and syncing them slows
everything down or leaves files half-written.

`install_deps.sh` builds the stock (unpatched) FastGA and FasTAN.

## Usage

```bash
tenote -g genome.fa.gz -l TElib.fa -o out/myGenome -t 32 \
            --chunk-size 500000000 -j 4
```

| option | default | meaning |
|---|---|---|
| `-t` | 8 | total threads |
| `-j` | 1 | genome chunks run concurrently (each gets `t/j` threads) |
| `--chunk-size` | 0 (no split) | split the genome into chunks of whole sequences of about this many bp. Chunks that already finished are skipped when the command is rerun, so a failed run can be restarted. |
| `--direction` | `genome-lib` | genome = FastGA source1 (best, see benchmark); `lib-genome` is the reverse |
| `--min-identity`, `--min-aln-len`, `--min-chain`, `--chain-break` | FastGA's defaults (`-i.7 -l100 -c85 -s1000`) | passed to FastGA only when given (`-i -l -c -s`) |
| `--seed-freq` | `auto` | FastGA `-f`, set from the library's redundancy (see below); give a number to override |
| `--min-score` | 50 | minimum local alignment score after re-scoring |
| `--scoring` | 2,3,5,2 | match, mismatch, gap open, gap extend |
| `--min-frag` | 20 | minimum fragment length after overlap resolution |
| `--colorblind` | off | colour the BED and GFF3 files with the colour-blind-friendly palette (see "Colours and transparency") |
| `--chain-gap`, `--chain-indel` | 500, 300 | when to link collinear pieces of one copy |

Library headers should be `name#Class/Family`, as in RepeatModeler, Pantera
or Dfam exports.

### Searching with TEaln instead of FastGA (experimental)

```bash
tenote -g genome.fa.gz -l TElib.fa -o out/myGenome --aligner tealn
```

`--aligner tealn` replaces the FastGA search (GIXmake, FastGA, ALNtoPAF) by
TEaln of [FasTEA](https://github.com/c-zhou/FASTEA), an aligner written for
TE libraries (spaced seeds, banded X-drop extension). Everything after the
search is unchanged: TEaln's alignments are re-scored, trimmed, chained and
resolved like FastGA's, and tandem repeats still come from FasTAN.
`install_deps.sh` builds TEaln; `tenote_trimpaf` is required. The FastGA
options (`--seed-freq`, `--min-identity`, `--direction`, ...) have no effect;
`--tealn-extra '-n 3'` passes options to TEaln. tenote's `--scoring` and
`--min-score` still decide which alignments are kept: TEaln itself scores
with 1,1,3,1 and reports alignments from score 30, so `--scoring 1,1,3,1
--min-score 30` keeps all it finds (more old copies, somewhat more false
hits).

### With a panteraGA run folder (`-p`)

```bash
tenote -g genome.fa.gz -p pantera_output/ -o out/myGenome
```

`-p, --pantera DIR` replaces `-l`. tenote takes the library of the run
(`*-pantera-final.fa`) and reads the terminal repeats of each element from its
stats file (`*-pantera-final.stats.tsv`). Every TE copy (the fragments that
share an `ID`) then gets a `copy_type`, written as an extra column of
`PREFIX.te.tsv` and as an attribute in `PREFIX.te.gff3`:

| `copy_type` | the copy ... |
|---|---|
| `full_length` | reaches both ends of the consensus and covers at least 80% of it |
| `internal_deletion` | reaches both ends, but covers less than 80% |
| `5_truncated` | reaches the 3' end only (the usual LINE copy) |
| `3_truncated` | reaches the 5' end only |
| `internal_fragment` | reaches neither end |
| `solo_LTR` | lies within one LTR of an element with terminal LTRs, covers at least 80% of the LTR, and has no other copy of the element within 1 kb |
| `LTR_fragment` | lies within one LTR but is not a solo LTR: a shorter piece, or an LTR next to other pieces of the element |

If the folder has the domains file (`*-pantera-domains.tsv`), every copy
also gets `domains`, the protein domains of its element that it spans, in
consensus order (`GAG,RT,INT`, or `.`), and `n_domains`, spanned/known
(`3/5`, or `.` for an element without domains). A domain is spanned when the
copy aligns to at least 80% of one of its hits on the consensus. This says
which part of the consensus the copy has, not whether the domain is intact in
the copy: it can still carry stop codons or frameshifts.

An end counts as reached within 20 bp, or 2% of the consensus if that is
more. Types are given per copy as tenote chains it: a copy with a deletion
too long to be chained (`--chain-indel`) is two copies, a `3_truncated` and a
`5_truncated` one. Nothing else changes: the annotation is the one `-l` gives
with the same library, and without `-p` the outputs have none of these fields.

## Outputs

| file | content |
|---|---|
| `PREFIX.tandem.bed` | FasTAN tandem arrays, BED9. The name field holds `TRn;period=;bin=;div=`. The score is 10 × % identity between consecutive units. `itemRgb` is set by period bin (1-10, 11-50, 51-100, 101-200, 201-400, 401-1000, 1001-3000, >3000) in reds, one per bin, from very dark (1-10) to light (>3000). These are the colours of the plot. |
| `PREFIX.te.tsv` | RepeatMasker `.out`-like table: `score perc_div perc_del perc_ins seqid q_start q_end q_left strand repeat_name class_family r_start r_end r_left ID in_tandem_repeat`. Coordinates are 1-based and inclusive, with start < end on both genome and TE. The strand column is `+` or `-`. `in_tandem_repeat` gives the TR ID(s) **fully containing** the fragment, or `.` (partial overlaps are not flagged). Fragments of one copy share an `ID`. |
| `PREFIX.te.bed` | BED9, `itemRgb` by top-level TE class, with the same colours as `plot_te_content.R` (LINE dark blue, SINE light blue, LTR green, DNA orange, RC yellow, PLE purple, Retroposon dark teal, Maverick magenta, Unknown grey; all in `data/te_class_colors.tsv`). Families of a class share its colour. With `--colorblind`, a second palette is used (see below). TE fragments fully inside a tandem repeat use the same colour at 70% transparency, pre-blended with white (see below). |
| `PREFIX.te.gff3` | GFF3 `dispersed_repeat` features with `Target`, `class`, `perc_div`, `in_tandem_repeat` and `color` attributes (`#RRGGBB`, faded like the BED for TEs inside tandem repeats). |
| `PREFIX.igv.xml` | [IGV](https://igv.org) session: *File > Open Session* loads the genome, the TE track (`PREFIX.te.gff3`, expanded) and the tandem-repeat track (`PREFIX.tandem.bed`). The TE track is the GFF3 so that a click on a TE lists all its attributes (class, divergence, position on the consensus, and `copy_type` with `-p`); IGV colours it by its `color` attribute, as the BED. The two tracks are referenced relative to the session file, so the three files can be moved together; the genome is referenced by its full path. IGV reads a plain FASTA, or a bgzip FASTA with `.fai` and `.gzi` indexes, but not an ordinary gzip FASTA: for that case the session points to the uncompressed file name and tenote prints the command that creates it. |
| `PREFIX.summary.tsv` | bp and counts per TE class and per tandem-repeat period bin (the bp of each bin sums the arrays; FasTAN arrays can overlap, and the `TOTAL` lines are unions). |

## Plotting TE content along chromosomes

```bash
Rscript plot_te_content.R -a genome.fa.gz -g out/myGenome.te.gff3 -o myGenome_TEs.png -w 200000
# with tandem repeats
Rscript plot_te_content.R -a genome.fa.gz -g out/myGenome.te.gff3 -t out/myGenome.tandem.bed -o myGenome_TEs_TR.png
```

The plot shows each chromosome as a bar. Its windows (`-w`, default 200 kb)
are filled with the % of bases annotated as each TE class, stacked, in
the colours of the BED/GFF files. All non-chromosome sequences are joined into one
"Unplaced" bar. Side panels give, per class, the % of the genome, the total Mb
and the share of the class lying in unplaced sequence. A `.windows.tsv` beside
the image holds the per-window percentages.

- **Input:** a tenote GFF3, any TE GFF3 whose class is in a `class=` or
  `Classification=` attribute (EDTA), in a RepeatMasker-style
  `Target=<name> <Class/Family> <start> <end>`, or in `Name=name#Class/Family`.
  RepeatMasker `.out` files work too. The log says where the class was found,
  and warns if most features have none.
- **Chromosomes:** taken from NCBI/ENA FASTA headers that name a chromosome
  ("... chromosome X", "..., chromosome: 1"), labelled e.g. "X (NC_004354.4)".
  Unlocalized/unplaced scaffolds and organelles are excluded. Without such
  headers, they are found from the name of the longest sequence (chr1..chrX,
  SUPER_1..SUPER_Z, OZ287764.1, 1..X). The chosen set is printed;
  `--chrom-regex` overrides it, and so does `--n-chrom INT`, which takes
  exactly the first INT sequences of the assembly (in file order) as
  chromosomes and puts all the others in "Unplaced".
- **Panels on the right:** a pie of genome content by class (light grey =
  not annotated) with a table of its largest categories (% and Mb, tandem
  repeats merged as "TR"); total Mb per class, with tandem repeats as one
  stacked "TRs" column; and two pies with tables for the chromosomes and for
  the unplaced sequence. Plot colours are those of tenote's GFF/BED files: TE
  classes from `data/te_class_colors.tsv`; tandem-repeat bins from very dark
  red (1-10) to light red (>1000, drawn in the BED's 1001-3000 colour).
  `--colorblind` switches to the colour-blind-friendly palette.
- **Tandem repeats (`-t PREFIX.tandem.bed`, optional):** FasTAN arrays are
  added as extra categories, one per period bin of the BED (1-10 ... 401-1000
  bp), with the BED's two longest bins (1001-3000, >3000) merged into >1000. The bin is read from `period=` in the name
  field, or from the itemRgb colour. Every base is counted once, so a window
  never exceeds 100%: a base in a tandem repeat counts as tandem repeat only,
  even when it is also a TE. Overlapping arrays go to the shorter-period bin;
  overlapping TE features of different classes go to the first of DNA, RC,
  LINE, SINE, Retroposon, PLE, LTR, Maverick, Unknown, Other. The stacked windows
  run, bottom to top, tandem repeats (short to long period), LINE, SINE, LTR,
  DNA, RC, other classes, Unknown; the legend, columns and pies go, left
  to right, LINE, SINE, LTR, DNA, RC, other classes, Unknown, then tandem
  repeats (short to long period).
  The log reports how many TE bases moved to tandem repeats.
- **Speed:** the FASTA is read once, for names, lengths and headers.
- **Requirements:** ggplot2 and patchwork in addition to data.table.

## Restarting and the work directory

Intermediate files live in `PREFIX.work/` (removed after success unless `--keep`). Rerunning the same command after a failure skips finished chunks and reuses the library index and the computed `-f`. Within a chunk, each finished step (FasTAN, FastGA, ALNtoPAF + trimming) leaves a `.ok` marker in `PREFIX.work/chunks/`, so an interrupted chunk resumes after its last finished step instead of repeating FastGA. The work directory records the genome, library, options and FastGA/FasTAN binaries it was made with, and the tool refuses to reuse it if any of these changed. If a FastGA, FasTAN or GIXmake call fails, the error shows the last lines of its log.

## Ambiguous bases in the library

FAtoGDB splits a sequence into separate pieces at every N, even a single one,
and FastGA alignments cannot cross such a split. It reads the other IUPAC codes
(R, Y, ...) as A. Consensi often contain such codes: 21 of the 38 Myr consensi
have Ns, and 3,339 of 4,220 in nonredundant3libs have some ambiguous base. In
its private copy of the library, tenote replaces each ambiguous base with one of
the bases it stands for (N: any; R: A or G; ...). The choice uses a fixed seed,
so runs are reproducible. Lengths, and therefore all TE coordinates in the
output, are unchanged; the original library file is not touched.

On the Myr chromosome this raised bp sensitivity from 0.742 to 0.765, and
same-family agreement from 0.626 to 0.670. Deleting the ambiguous bases instead
gave the same accuracy (0.766), but it shifts TE coordinates relative to your
library, so tenote replaces rather than deletes.

## Seed frequency cutoff (`-f`), set automatically

With the genome as FastGA's first input, a seed is discarded when its sequence
occurs more than `-f` times **in the library**. FastGA's default of 10 is fine
for a small, non-redundant library. Libraries with many related consensi share
long stretches, and then most seeds of those families are thrown away.

With `--seed-freq auto` (the default) the tool counts every 25-mer of the
library on both strands. It sets `-f` to the copy count exceeded by only 0.1%
of library positions, clamped to 10–1000. The value is logged and cached in
the work directory.

| library | sequences | 25-mer positions in >50 copies | auto `-f` |
|---|---|---|---|
| Myr Pantera | 38 | 0% | 13 |
| 380-sequence test library (10 variants per family) | 380 | 0% | 20 |
| nonredundant3libs | 4,220 | 11.7% | 460 |

On a simulated genome of 1,500 mutated copies from nonredundant3libs (0–25%
divergence), `-f 10` recovered 78% of the TE bp and auto (`-f 460`) 87%. For
the 128 most redundant consensi the figures were 54% and 89%. A higher `-f`
costs CPU and memory with a redundant library (here 15 → 109 s and 0.34 →
1.4 GB); check peak memory on one real chunk before planning a 10 Gb run.
Counting the library takes about 15 s and 1.2 GB of RAM for 14 Mb.

### Colours and transparency

There are two palettes, both in `data/te_class_colors.tsv` (TE classes) and
`R/core.R` (tandem-repeat bins). The default has reds for tandem repeats and
a dark green for LTR. For readers with red-green colour blindness the mid
reds can look like the LTR green, so `--colorblind` (in `tenote` and in
`plot_te_content.R`) switches to a variant with darker brown-reds for tandem
repeats and a lighter green; the other colours change only slightly. The
option only changes colours: to recolour existing results, rerun the plot
with it, and rerun tenote for the BED/GFF3 files.

Genome browsers don't read alpha from feature colours. IGV desktop parses
`#RRGGBB` or `r,g,b` only (an 8-digit `#RRGGBBAA` is not recognised and the
feature falls back to the default colour), and BED `itemRgb` is RGB only.
"70% transparency" for TEs inside tandem repeats is therefore written as the
class colour blended with white, 0.3 × colour + 0.7 × 255. That is how a 70%
transparent colour looks on a white background, and it shows the same in
every viewer. Change `TANDEM_TRANSPARENCY` in `R/core.R` to adjust it.

## Progress and speed

Each step is logged as it starts. FasTAN, GIXmake, FastGA and ALNtoPAF use
all threads (`-t`, divided by `-j`). ALNtoPAF's output (PAF with CIGAR
strings, about 15 bytes per genome base with a large library: ~150 GB for a
10 Gb genome) is piped straight into `tenote_trimpaf` (~250 MB/s, faster than
ALNtoPAF writes it), so it is never stored; only the trimmed hits (~1/10 of
that) are written.

Chaining and overlap resolution in R need roughly 10x the size of the trimmed
hits in memory, so a large set (over `TENOTE_WINDOW_BYTES`, default 3e8) is
cut into at most ~100 genome windows: consecutive windows along a long
chromosome, small scaffolds pooled. Between two windows of a chromosome the
cut is moved to a place no hit overlaps and no chain can bridge, so the
result is identical to processing the whole chromosome at once. Chromosomes
run in parallel, as many at once as fit in 60% of the machine's memory
(detected; set `TENOTE_MEM_GB` to override). Before overlap resolution, hits
lying entirely inside a better-scoring hit are dropped (they can never win);
with redundant libraries this removes most of the work.

Without `tenote_trimpaf` the PAF is written to disk and trimmed by
`R/trim_paf.awk` (about 1.5 MB/s per core, split over all threads); on a
10 Gb genome that takes many hours.

Timings for a 10 Gb amphibian genome with a 3-library merged TE library
(auto `-f` 439, 8 threads, macOS): FasTAN 17 min, GIXmake 3 min, FastGA 4 h,
ALNtoPAF 32 min (156 GB of PAF).

## How it works

1. **Tandem repeats.** `FAtoGDB` and then `FasTAN -m` produce tandem arrays
   with a unit (period) estimate and a divergence.
2. **TE search.** FastGA aligns the genome (source1) against the
   library (source2) with FastGA's default settings. The tool builds both
   indexes with `GIXmake` and passes the `.gix` files, because given a `.1gdb`
   FastGA re-indexes it on every call. Alignments go to a `.1aln` file and
   are converted with `ALNtoPAF -x` (PAF with exact CIGAR strings).
3. **Exact re-scoring and trimming.** `tenote_trimpaf` (or `R/trim_paf.awk`) reads each CIGAR,
   computes exact match, mismatch and indel counts, and keeps only the
   maximal-scoring local segments (a recursive Kadane scan over CIGAR runs).
   This matters most if `-i` is lowered: FastGA can then extend real seed hits
   for kilobases into unrelated sequence such as satellites. FastGA's own match
   counts in streamed PAF are estimates, so all statistics are recomputed from
   the CIGAR.
4. **Chaining.** FastGA splits long alignments into pieces, mostly at its
   internal box boundaries. Collinear pieces of the same TE are linked by
   pointer jumping, and the chain score becomes the priority used in the next
   step. This raised family agreement with RepeatMasker from 0.55 to 0.68.
5. **Overlap resolution, RepeatMasker style.** The genome is cut at every hit
   boundary, each elementary segment goes to the highest-priority hit
   (vectorised `foverlaps`), and segments are re-joined. Lower-scoring hits
   are trimmed or split. TE coordinates of trimmed pieces are interpolated.
6. Pieces of a chain separated by short gaps of about the same length on
   genome and TE (≤ 100 bp) are merged into one line. The bridged bases are
   counted as mismatches or indels.
7. **Containment.** `foverlaps(type = "within")` against the FasTAN arrays
   flags TE fragments that lie fully inside a tandem repeat.

The FastGA part does not mask simple repeats or low-complexity sequence
(by design); FasTAN covers tandem arrays.

## Benchmark

The full report is in the benchmark document. Data: SUPER_7 (25.6 Mb) with
the 38-sequence Myr Pantera library. RepeatMasker 4.2.6 was run with
`-nolow -lib`, using the RMBlast engine through the Dfam Rust `rmblastn` port,
because the official RMBlast binaries could not be downloaded in the build
environment.

| run (FastGA defaults) | bp sensitivity | bp precision | same family (bp) | RM hits ≥50% found |
|---|---|---|---|---|
| **genome→lib (default)** | **0.765** | **0.999** | **0.670** | **0.414** |
| genome→lib, before replacing ambiguous library bases | 0.742 | 0.999 | 0.626 | 0.399 |
| lib→genome | 0.341 | 1.000 | 0.293 | 0.087 |

Direction matters. FastGA's adaptive seeds come from source1: the longest
match of each source1 position in source2. With the genome as source1, every
genome copy seeks its closest consensus. With the library as source1, each
library position only seeds the genome copies that share its longest exact
match, which are the youngest ones, so older copies are missed.

## Notes and limits

- **Lowering FastGA's settings is risky with stock FastGA.** With `-c` below
  about 50, stock FastGA can loop forever (an empty search box is passed to
  its wave aligner; reproduced here with a 1.1 kb fragment and `-c40`). With
  `-c` and `-l` lowered to 40 it also aborted with "Cannot write overlap
  gather file" (an alignment with an empty trace). Neither happened with the
  defaults. Lowering them (with a patched FastGA) raised bp sensitivity to
  0.81 in our tests.
- The replacement bases for ambiguous library positions come from a small
  fixed-seed generator built into tenote (mawk ignores `srand` seeds), so the
  library copy and the output are identical between runs and awk versions.
- Multi-threaded FasTAN and GIXmake occasionally crash (segfault): about 1 run
  in 8 for FasTAN on a 7.6 Mb test, 2 in 6 for GIXmake on 1 Mb. Their output
  does not depend on the thread count, so the tool retries a crashed step and
  runs it single-threaded on the last attempt (FastGA too). Normal error exits
  are not retried.
- FastGA occasionally writes an alignment that runs past the end of a contig
  (often a library consensus split at Ns). ALNtoPAF then stops with
  "Subrange ... out of bounds (Get_Contig_Piece)". The tool keeps FastGA's
  alignments in a `.1aln` file and converts them itself. If that conversion
  fails, it removes alignments with out-of-range coordinates, logs how many,
  and converts again. The filter is `tenote_alnfilter`, a small C program
  built by `install_deps.sh` from `src/alnfilter.c` against FastGA's ONElib;
  it reads and writes the binary `.1aln` directly (about 5x faster than the
  fallback, an ASCII round trip through ONEview and `R/filter_aln.awk`, which
  is used when `tenote_alnfilter` is not on the PATH). FastGA itself is not
  modified.
- RepeatMasker finds more of the old and short copies (more than 25%
  diverged, or under 200 bp), because FastGA needs exact seed matches.
- Near-identical consensi (subfamilies) are assigned slightly differently from
  RepeatMasker, which uses complexity-adjusted, GC-specific matrices.
- `perc_div` is raw mismatches / aligned bases; it is not Kimura- or
  CpG-adjusted.
- Chunking can change a few marginal hits. FastGA's index sampling depends on
  which sequences share a chunk: on a 1 Mb test, 3 of about 240 low-scoring
  fragments differed.


## Length x divergence grid against RepeatMasker

`plot_found_heatmap.R` shows how much of a RepeatMasker annotation tenote
finds, in a grid of RM hit length (x) by RM divergence from the consensus (y),
with row and column totals:

```bash
Rscript plot_found_heatmap.R -t out/myGenome.te.tsv -r myGenome.fa.out -o found.png
Rscript plot_found_heatmap.R -t out/myGenome.te.tsv -r myGenome.fa.out -o found_hits.png --metric hits --same-family
```

`--metric bp` (default): % of the cell's RM bases covered by a tenote TE;
`--metric hits`: % of RM hits covered >= 50%. `--same-family` counts only
coverage by a tenote hit of the same family. Bins are set with `--len-breaks`
and `--div-breaks`. Simple_repeat, Low_complexity and Satellite are ignored. The
grid is also written as `<out>.tsv`.

A second plot, `<out>_missed.png`, uses the same grid to show where the misses
are: each box holds its share of everything tenote missed (RepeatMasker bases
not covered, or hits not found with `--metric hits`), so the boxes add up to
100%. The totals in the margins also give the miss rate of the whole row
or column: the part of its RepeatMasker bases (or hits) that tenote missed.
