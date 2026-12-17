# Toolkit to analyze syncmer graphs

This code is experimental and currently only used to play around and analyze syncmere graphs built with syng. Use at your own risk.

## Installation

``` bat
git clone --recurse-submodules https://github.com/eblerjana/syncmer-toolkit.git
cd syncmer-toolkit
mkdir build && cd build
cmake ..
make
```


## Usage

``` bat
syncmer-toolkit histogram <.1path file> <.1khash file> <outname>
syncmer-toolkit histogram <.1gbwt file> <.1khash file> <outname>
syncmer-toolkit distances <.1path file> <.1khash file> <syncmerset> <outname>
syncmer-toolkit query <.1path file> <.1khash file> <unique-syncmers.tsv> <fasta filename> <seqid:start-end> <outname>
syncmer-toolkit anchors <.1path file> <unique-syncmers.tsv> <reference fasta filename> <outname>

```
## Commands

### histogram

Computes a histogram over all "unique" syncmeres that occur at most once per input file provided to syng to build the graph. In other words, each such syncmere is allowed to occur at most once across all paths that are contained in the same input file. The histogram then counts in how many files such syncmeres are seen.

Arguments:
- `<.1path file>` or `<.1gbwt file>`: ``.1path`` or ``.1gwt`` files produced by syng.
- `<.1khash file>`: ``.1khash`` file produced by syng.
- `<outname>`: name of the output file TSV file, with columns `syncmer_ID` and `total_count`.


Currently, running this command with the `.1gbwt` file seems very slow, as the traversal of paths in the GBWT takes a lot of time. If available, use the `.1path` file instead.


### distances

For the subset of unique syncmers, this command parses the ``.1path`` file again to determine the distances between subsequent syncmeres along the paths. For each source file, it then outputs a histogram of distances.

Arguments:
- `<.1path file>`: ``.1path`` file produced by syng.
- `<.1khash file>`: ``.1khash`` file produced by syng.
- `<unique-syncmers.tsv>`:  the `<outname>_syncmers.tsv` file produced by `histogram`.
- `<outname>`: name of the output file TSV file, with columns `source_id`, `distance`, `count`.

### query

Given a genomic interval on one of the original input FASTA files, this command reports the unique syncmers (the ones `histogram` would report, passed in via `<unique-syncmers.tsv>`) that fall into that interval.

Arguments:
- `<.1path file>`, `<.1khash file>`: the same graph files used by the other commands.
- `<unique-syncmers.tsv>`: the `<outname>_syncmers.tsv` file produced by `histogram`.
- `<fasta filename>`: the name of one of the FASTA files originally given to `syng` to build the graph, matched against the source filenames recorded in the `.1path` file.
- `<seqid:start-end>`: the region to query. `start` and `end` are 0-based and half-open, i.e. a syncmer at offset `p` is included iff `start <= p < end`.
- `<outname>`: path of the output TSV, with columns `syncmer_ID`, `position`, `count` and `sequence`.

`seqid` identifies the sequence within the FASTA file, either by name or by its 1-based position in the file:
- If the graph was built with sequence names recorded (the default; disabled in `syng` via `-noNames`), `seqid` must match that name.
- If the graph has no stored sequence names for that FASTA file, `seqid` must instead be given as the sequence's 1-based position within the file (e.g. `2:1000-2000` for the second sequence in that FASTA file).

If a syncmer is traversed in reverse orientation by the path, `sequence` is reported as the reverse complement.

### anchors

Determines the anchors: the unique syncmers that are shared by all haplotypes and occur in the same order and orientation in all of them. They mark the regions where all haplotypes agree, i.e. everything outside the top-level bubbles of the graph. The anchors are reported in the order in which they occur along a chosen reference haplotype.

Arguments:
- `<.1path file>`: `.1path` file produced by syng.
- `<unique-syncmers.tsv>`: the `<outname>_syncmers.tsv` file produced by `histogram`.
- `<reference fasta filename>`: the name of one of the FASTA files originally given to `syng` to build the graph. It is used as the reference haplotype and matched against the source filenames recorded in the `.1path` file.
- `<outname>`: path of the output TSV: metadata lines starting with `#`, followed by a table with columns `syncmer_ID`, `reference_contig` and `reference_position`.

Each FASTA file given to `syng` is one haplotype. A syncmer is an anchor if:
- it occurs exactly once in every haplotype (its `total_count` in `<unique-syncmers.tsv>` equals the number of FASTA files), and
- its order and orientation are the same in all haplotypes. A syncmer that is out of order or in a different orientation in at least one haplotype (e.g. due to a rearrangement or inversion) is not an anchor. All syncmers involved in an order violation are removed, not just a minimal set.

Contig breaks in the non-reference haplotypes are not penalized: each contig is compared to the reference on its own, so contigs can be stored in any order and reverse-complemented. On a contig with as many syncmers in reversed as in forward orientation (relative to the reference), the contig is treated as forward. The reference contigs are concatenated in the order in which they are stored in the `.1path` file. If a non-reference contig spans several reference contigs that are arranged differently, anchors can be lost.

The output starts with tab-separated metadata lines:
- `#syncmer_length <length>`: the syncmer length in bp.
- `#reference_contig <name> <length>`: one line per reference contig, with its name (the same as in the `reference_contig` column) and its length in bp. All contigs of the reference are listed, including those without anchors.

``` bat
#syncmer_length	63
#reference_contig	chr1	248387328
#reference_contig	chr2	242696752
syncmer_ID	reference_contig	reference_position
```

When parsing the file, skip lines that *start* with `#`. Do not treat `#` as a general comment character (e.g. `comment='#'` in pandas): this would cut off contig names that contain `#`, such as `HG002#1#chr1`.

Output columns:
- `syncmer_ID`: the syncmer ID, negative if the syncmer is traversed in reverse orientation on the reference.
- `reference_contig`: the reference contig the anchor is located on: its sequence name if the graph was built with sequence names (the default; disabled in `syng` via `-noNames`), otherwise its 1-based position in the FASTA file.
- `reference_position`: the 0-based position of the syncmer on that contig.

Lines (and the `#reference_contig` metadata lines) are ordered by reference contig, in the order in which the contigs are stored in the `.1path` file, then by position.


## Visualizing results

There are some plotting scripts that can be used to visualize results:

``` bat
python3 scripts/plot_syncmer_stats.py <outname>_histogram.tsv <outname.pdf>
python3 scripts/plot_nx_curve.py <outname>_syncmers.tsv <outname.pdf>
```
