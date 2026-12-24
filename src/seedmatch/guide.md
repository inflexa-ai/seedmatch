# The seedmatch guide

This guide gives the options, the limits, and the edge cases of the functions of seedmatch. The README of the project gives an example of each function. A `D-NNN` ID names an entry of `divergences.md` in this package. To read this guide from the installed package, use `importlib.resources.files("seedmatch").joinpath("guide.md").read_text()`.

## The parts of seedmatch

This version has these parts:

- the FASTA reader and the sequence set
- the seeds, targets (including bidirectional G:U wobble via `WobbleMode`), and nearest-neighbor seed thermodynamics (`seed_thermodynamics`, `SeedThermodynamics`, `ThermodynamicModel`)
- the search: the counts and the ranges, with mismatches and indels
- the annotation: the EnsDb file or an Ensembl or GENCODE GTF file, the 2bit and FASTA genome files, and the feature sequences of a `Reference`
- the DE table: the reader and the filter (`require_padj=False` retains DESeq2 independent-filtered rows)
- the seed counts, `full_search`, `full_search_ranges`, and `seed_match_report`
- the HTML table of the report
- the statistics: the KS and Wilcoxon tests, DTS, the Wasserstein and scale-normalized Wasserstein areas (`normalized_wasserstein`, `NormalizedWasserstein`), and `ecdf_test` for two gene sets
- the PR and ROC curves of scores and 0/1 labels
- the k-mer counts of a sequence set, and the number of genes with each k-mer
- the alignment text of a seed match
- the distances between the matches of a sequence
- the e-value of a seed count against a null of shuffled guides
- the benchmark of the seed counts against a gold standard of genes that go down
- the reader of the miRDB table of predicted miRNA targets
- the wobble and bulge search: the sites with G:U pairs or a bulge, their count for each gene, and the null of this count
- the 3' compensatory search: the sites with a seed match and, before it in the sequence, a match of a 3' region of the guide
- the TRRUST and STRING network scores
- the plots of the ECDF, the Wasserstein areas, the k-mer counts, the alignment, the match ranges, and the PR and ROC curves
- the registry of the upstream resources, and the command `seedmatch-fetch` that downloads them

## The tables

seedmatch uses pandas 2.2 or later. A text column of a table that seedmatch returns has the dtype that the installed pandas gives a column of text: `object` on pandas 2, and `str` on pandas 3.

## The sequences

If a gene has more than one sequence, make the set with `SequenceSet.from_records(records, gene_ids=...)`.

`write_fasta(sequences, path)` writes a set to a FASTA file, with the ID of each sequence in its header line. The file does not hold the gene IDs. `read_fasta` gives each record its ID as the gene ID. `read_fasta` also reads a gzip, bzip2, or xz FASTA file, for example a transcript FASTA file of Ensembl or GENCODE.

## The ECDF tests

`ecdf_test` compares the `log2FoldChange` values of two gene sets, and its default test is KS. Import the members with `from seedmatch import EcdfTest`. Then use `test=EcdfTest.WILCOXON`, `EcdfTest.WASSERSTEIN`, or `EcdfTest.DTS` for another test. The DTS test must have `rng`, a `numpy.random.Generator` or an int seed, because its p-value comes from permutations. `assign_groups(de, groups)` gives the group of each row of `de`.

The default alternative `GREATER` has another meaning for `EcdfTest.KS` and for `EcdfTest.WILCOXON`. With KS, a small p-value shows that the target values are lower. With WILCOXON, a small p-value shows that the target values are higher. To find lower target values with WILCOXON, set `alternative=Alternative.LESS`. Import `Alternative` from `seedmatch`.

On the Ttr D1 example data of SeedMatchR (Schlegel et al., 2022), the genes with a seed match have lower values. With the pre-annotated `mer7m8` column and without `filter_de`, KS with `GREATER` gives p = 1.04e-4, but WILCOXON with `GREATER` gives p = 0.9996, and WILCOXON with `Alternative.LESS` gives p = 3.9e-4. With counts computed directly from the sequences and the filtered table, the p-values are 0.0011, 0.9986, and 0.0015, as in R.

## The annotation

`Reference.sequences` also takes a `TranscriptFilter` and a `PerGene` option. The defaults are the defaults of `load_annotations` in R. `PerGene.LONGEST` selects, for each gene, the transcript with the longest feature. For `FeatureType.UTR3`, this is the transcript with the longest 3' UTR. `PerGene.UNION` merges the ranges of the transcripts of a gene.

The genome file of a `Reference` is a 2bit file, or a FASTA file with its index files. `Reference.from_directory(path)` opens the one `.sqlite` file and the one `.2bit` or `.fa.gz` file of a directory. `Reference.from_gtf(gtf, genome)` reads a GTF file instead of an EnsDb file.

## The k-mer counts

The result of `kmer_counts` holds a sparse matrix with one row for each sequence and one column for each k-mer. R draws a histogram of the result of `kmer_gene_counts` in `kmer_hist`. `kmer_histogram` gives the bins, and `seedmatch.plot.plot_kmer_histogram` draws the figure (D-066).

`kmers.matrix` is a `scipy.sparse.csr_array`. `kmers.to_frame()` gives the layout of `sequence_kmer_counts` in R. This frame is dense and holds n · 4^k · 8 bytes for n sequences. The value of `k` is at most 12 (D-043).

## The alignment text

`alignment_text` takes a row of `find_matches` and the seed of the search. Use `seed=` for the seed of another search. `left_pad` and `right_pad` show more bases of the sequence on each side, and each pad is at most the length of the sequence. A `|` shows a Watson-Crick pair. A position outside the sequence is a space (D-046).

## The distances between matches

The columns of `match_distances` are `seq_id`, `gene_id`, and `distance`. The default `anchor=MatchAnchor.FIVE_PRIME_END` is the R default `fivePrimeEnd`, and it uses the `end` of each match. `MatchAnchor.THREE_PRIME_END` uses the `start`, and `MatchAnchor.CENTER` uses the center. A sequence with n matches gives n(n − 1)/2 rows, thus a sequence with many matches gives a large result.

## The e-values

The column `e_value` is the empirical permutation tail probability of a gene's observed count against a null of shuffled guides (named `e_value` for SeedMatchR compatibility; it is an unadjusted per-gene empirical p-value, not a BLAST-style E-value). `e_value_null` makes the random counts of `annotate_seed_counts`. By default (`shuffle_mode=ShuffleMode.MONO`), it permutes mononucleotides as in R; `shuffle_mode=ShuffleMode.DINUCLEOTIDE` draws exact uniform dinucleotide-preserving Eulerian shuffles (Altschul and Erickson, 1985; Kandel et al., 1996) so vertebrate CpG depletion does not bias the null. Setting `pseudocount=True` in `e_values` computes the Phipson–Smyth (2010) permutation p-value `(at_least + 1) / (n_random + 1)`.

`rng` is a `numpy.random.Generator` or an int seed, and the default `n_random` is 1000. The null is a required argument of `e_values`, because the R default does not exist. Genes match by `gene_id` (D-008). The result has the rows of `de` whose gene is in the null.

`e_value_null` runs its searches on a thread pool, and `workers` sets the width of the pool. The null holds genes x `n_random` x 4 bytes. A count that is NaN, infinite, or negative raises `InputError`, because R gives it the e-value 0. This holds also for a row whose gene is not in the null, where R drops the row (D-047).

`e_values` cannot tell which count a null holds. Each null fits one count. `e_value_null` fits the count of `annotate_seed_counts`, and `wobble_bulge_null` fits the column `overall_matches` of `annotate_wobble_bulge_counts`. A null of the other count gives wrong e-values and no message. For example, the null of `e_value_null` gives e-values that are too small for `overall_matches`.

## The benchmark

A gene is in the gold standard of `benchmark_predictions` if one of its rows has `padj` at most `padj_cutoff` and `log2FoldChange` below `l2fc_cutoff`. The default cutoffs are the R defaults: 0.15 and 0.

`benchmark.pr` is a `PrCurve`, and `benchmark.roc` is a `RocCurve`. The PR curve and the ROC curve use the same labels, but the ROC curve of R does not (D-006).

A row with a NaN `padj` or a NaN `log2FoldChange` does not pass the cutoffs. It is a negative unless another row of its gene passes, as in R. The negatives are the other rows of `de`, thus a filter of `de` before the call also changes the negatives. A NaN score raises `InputError`. So do a cutoff that is not a number, and a gold standard without a positive or without a negative row (D-048).

## The miRDB table

`read_mirdb` reads the file that `seedmatch-fetch mirdb` downloads, and this file has no header. `species` is the text of the miRDB ID before the first `-`, and `mirna_name` is the text after it. A code without a row raises `InputError` that lists the codes of the file.

The reader reads 2^18 lines at a time. The result holds about 40 bytes for each row and the distinct strings. A score that is not a finite decimal number raises `InputError`. The ID fields keep `#`, quote characters, and the text `NA` as text (D-049).

## The wobble and bulge search

A guide U can pair with a target A or G (`R`), and under `WobbleMode.BOTH` a guide G can also pair with a target C or T (`Y`). The default `wobble_mode=WobbleMode.GUIDE_U` matches SeedMatchR. A bulge is a run of extra target bases between two seed positions.

`max_bulge` is the longest run of extra bases, and its default is 4. `bulge_free` is the number of seed positions from g2 that no bulge is next to. Its default is 3, thus a bulge lies only between g5 and g6, g6 and g7, or g7 and g8. A sequence has one row for each distinct start of a match, and the row names the first pattern that matches at this start.

`wobble_bulge_matches` searches the set one time for each pattern, and `workers` sets the width of the thread pool. R stops for each call of its wobble and bulge search, and its count rule counts one site more than one time (D-005). `wobble_bulge_null(guide, sequences, rng=1, n_random=100)` makes the null of `overall_matches` for `e_values`. Its shuffles are those of `e_value_null`, and its thread pool runs over the shuffles.

## The 3' compensatory search

A region of `compensatory_sites` is a window of the guide that starts after the seed window, at g9 for the `MER7M8` seed. The target of a region is the reverse complement of the window. It lies before the seed match in the same sequence.

`min_length` is the shortest region, and its default is 6. `max_length` is the longest region, and its default is each position up to the guide end. `first_position` is the first guide position of a region. R always uses g8, and `first_position=8` gives the R regions (D-056). `max_distance` is the largest number of bases between a region and its seed match. R `limit` L gives `max_distance` L - 2, thus the default 98 is the R default 100.

A region is dropped if a longer region of the same seed match contains it (D-053). The seed match has between `min_seed_mismatch` (default 0) and `max_seed_mismatch` mismatches; setting `min_seed_mismatch=1` with `max_seed_mismatch=1` isolates strictly compensatory seed-mismatched sites. The region can have `max_region_mismatch` mismatches. R returns no row for each input (D-004). `workers` sets the width of the thread pool. The function takes the fields above as a `CompensatoryOptions` object, in the third position.

## The TRRUST scores

`read_trrust` reads the file that `seedmatch-fetch trrust` downloads, and this file has no header. An edge goes from a regulator to its target. A `Repression` edge is in the repression channel, and an `Activation` edge is in the activation channel. An `Unknown` edge is in no channel. The score of a gene in a channel is the sum of two terms, divided by 2. The terms are the mean of the seed flags of its regulators, and its own seed flag.

A gene of `seed_genes` has the flag 1, and each other gene has the flag 0. A gene without a regulator in a channel has the score NaN, because the mean of no value is not defined. The columns `repressors` and `activators` give the number of regulators. `aggregator=Aggregator.DEGREE_IMPORTANCE` divides the flag of a regulator by the number of its targets. Import `Aggregator` from `seedmatch`. R takes the messages from the targets, not from the regulators (D-007).

`read_trrust` keeps line 1 as an edge, because the file has no header. R loses this edge. The reader keeps `#`, quote characters, and the text `NA` as text (D-057). If no gene of `seed_genes` is a gene of the table, `trrust_scores` warns with `SeedMatchWarning` (D-058).

## The STRING scores

`read_string_links` reads the file that `seedmatch-fetch string` downloads. It keeps the links with `combined_score >= score_threshold`. The default 400 is the default of STRINGdb. Then it keeps the links with a score above the `percentile` of these scores. The default 0.95 is the default `p` of R, and `links.cutoff` is the score at this percentile. For the STRING rat file, the defaults give the cutoff 940.

`string_gene_network` takes the gene of a protein from the `protein` table of the annotation, not from BioMart (D-013). For a GTF, `load_gtf` makes this table from the attribute `protein_id` of the `CDS` lines. `GeneNetwork.unmapped_proteins` lists each protein without a gene, and a link of such a protein gives no pair (D-061). A gene with more than one protein gets the links of each protein, and a pair gets the highest score of its links (D-060). `network.edges` has a row for each order of each pair.

The neighbors of a gene are the `gene2` values of its rows. The score of a gene is the sum of two terms, divided by 2. The terms are the mean of the seed counts of its neighbors, and its own seed count. `aggregator=Aggregator.DEGREE_IMPORTANCE` divides the count of a neighbor by the number of its neighbors.

The gene IDs of `de` must be the Ensembl gene IDs of the annotation. A gene with more than one row in `de` gets the highest count. R keeps the first count (D-062). A count that is NaN, infinite, or negative raises `InputError`, also in a row of a gene outside the network. If no gene of `de` is a gene of the network, `string_scores` warns with `SeedMatchWarning` (D-062).

`score_threshold=0` and `percentile=0` make a large network. On the STRING rat file, the reader keeps 13,894,314 links. The read takes 10.1 seconds, and the peak memory above the start is about 660 MB. `string_gene_network` takes 3.6 seconds and about 1.8 GB more, and it gives 11,097,016 rows. `string_scores` takes 1.8 seconds and about 630 MB more. In a sandbox with a small memory limit, keep the defaults.

## The plots and the HTML report

The functions of `seedmatch.plot` work only with the extra `plot`, which installs matplotlib. A plot function returns a `matplotlib.figure.Figure` and writes no file. To write the file, call `savefig` of the figure. `report_html` is in the core, and its result is ASCII HTML.

These figures differ from the figures of R:

- `plot_ecdf` gives a figure for each p-value. R stops for a p-value of 0.01 (D-063).
- The legend of `plot_ecdf` counts the values of each line. R counts the gene lists (D-064).
- `plot_wasserstein` draws the ECDF that the areas use. R draws a line from the left edge of the panel (D-065).
- `plot_kmer_histogram` draws one figure, and each bar holds the same number of integer counts. R draws the histogram two times, with bins of `pretty` (D-066).
- `plot_alignment` names the guide line `siRNA`, as the data.frame of R does. The figure of R names it `miRNA` (D-067).
- `plot_ranges` draws each row at its position in the table, and each option has an effect. R draws only the first 6 rows of a data.frame, and it ignores `xlim`, `main`, and `col` (D-068).
- `plot_benchmark` draws a figure for a curve with one distinct score and for an infinite score. R stops for one distinct score of 0 or less, and for an infinite score (D-069).
- `report_html` labels the windows from the guide, and its table has no fixed element ID. R gives fixed labels and the ID `mygt` (D-070).

## The resources

The registry in `seedmatch.resources` pins the URL, the version, the size, the SHA-256 digest, and the license of each file. `seedmatch-fetch` downloads a file only through `https`. A download that does not agree with the registry leaves no file. If a file is present and its digest agrees, the command does not download it again. If the digest differs, the command stops with an error and keeps the file.

`python -m seedmatch.fetch` runs the same command. The files of a reference are large, and `seedmatch-fetch list` prints one tab-separated line for each file: `group`, `key`, `name`, `version`, `size`, `sha256`, `url`, `license`, and `description`.

If `DEST` is absent, the command makes it. For each file, it prints the path, a tab, and `downloaded` or `present` on standard output. Before a download, it prints the file name and the size on standard error. The exit status is 0 for success and 1 for an error. An error prints `seedmatch-fetch: <message>` on standard error.

Ctrl-C ends the command with status 130. A usage error exits with status 2. A key that the registry does not have gives a message that lists the valid keys.

Use one `DEST` for each reference build. `Reference.from_directory(DEST)` opens the one `.sqlite` file and the one `.2bit` file of the directory. A directory with the EnsDb files of different builds has more than one `.sqlite` file, and `from_directory` raises `InputError`.

`read_deseq2_table` reads each table of `example sirna` from `DEST`, because it accepts the gzip format. `read_mirdb` reads the miRDB file from `DEST`. `read_trrust` reads the TRRUST file. `read_string_links` reads the STRING file.

Python code can use the registry without the command. `seedmatch.resources.REGISTRY` holds each `seedmatch.resources.Entry`, and an entry holds its files as `seedmatch.resources.Resource` objects. `seedmatch.resources.lookup(group, key)` returns the entry of a `seedmatch.resources.Group` member and a key. `seedmatch.resources.STRING_VERSION` is the pinned STRING version.

`seedmatch.fetch.fetch_resource(resource, dest)` downloads one resource into the directory `dest`, and it returns the path of the file. A failed download raises `seedmatch.fetch.FetchError`. The keyword `opts` takes a `seedmatch.fetch.FetchOpts`, and its field `open_url` is the HTTP client. A client takes a URL and returns a `seedmatch.fetch.HttpResponse`. `seedmatch.fetch.DEFAULT_FETCH_OPTS` uses `seedmatch.fetch.open_url`, a client of `urllib.request`.

## Installation, environment, and threads

Prebuilt `abi3` wheels cover Linux `x86_64`, Linux `aarch64` (`manylinux_2_28`), and macOS `arm64` on Python 3.12 or later. They need no compiler, no R runtime, and no system library beyond standard glibc 2.28+ on Linux or macOS system libraries. Building from the source distribution (sdist) requires a Rust toolchain (Rust 1.88 or later) and a C linker (`cc`).

The core modules write no cache files, open no network connections, and do not modify environment variables. The optional `plot` extra imports `matplotlib`, which caches font metadata in the directory named by `MPLCONFIGDIR` (falling back to a temporary directory if unset; if no cache directory is writable, importing `seedmatch.plot` raises `SeedMatchError` naming `MPLCONFIGDIR`).

Functions that run parallel searches (`full_search`, `full_search_ranges`, `seed_match_report`, `e_value_null`, `wobble_bulge_matches`, `wobble_bulge_null`, `compensatory_sites`) accept `workers: int | None = None`. The default `None` uses the minimum of `os.cpu_count()` (container CPU quota) and the process CPU affinity (`os.process_cpu_count()` on Python 3.13+ or `len(os.sched_getaffinity(0))` on Linux Python 3.12).

## Search and curve rules

### Search rules (Biostrings 2.78.0 parity)

1. Matches overlap (`count_matches("AA", SequenceSet.from_records([("s", "AAAA")]))` gives 3).
2. With `indels=False` and `max_mismatch > 0`, matches may extend past sequence ends (bases outside the sequence count as mismatches), trying 1-based starts from `2 - m` to `n` for pattern length `m` and sequence length `n`.
3. `fixed_pattern` and `fixed_subject` control IUPAC ambiguity matching on each side using the 16 × 16 compatibility table.
4. With `indels=True` and `0 < max_mismatch < m`, each sequence position `j` aligns from the first matching pattern letter `i0` with banded edit-distance DP (`cost = i0 + d <= max_mismatch`), selecting non-nested matches in ascending start/end order via Biostrings held-candidate resolution. When `max_mismatch >= m`, rule 2 applies with `min_mismatch = 0`.
5. When `max_mismatch == 0`, `indels` is ignored.
6. `min_mismatch > 0` is permitted only with `indels=False`.
7. All reported genomic and match coordinates are 1-based and inclusive.

### PR and ROC curve rules

`pr_curve` and `roc_curve` implement hard-label precision–recall (Keilwagen, Grosse, and Grau 2014; Davis and Goadrich 2006) and ROC curves with PRROC 1.4 row/threshold ordering and `log1p` precision preservation (`D-050`).

## Requirements and cost

All core functions require no environment variables and read only explicit local path arguments (or in-memory objects). Measurements below come from an Apple M2 Max (12 CPUs, Python 3.12) on canonical `rnor7` 3' UTRs (18,614 sequences, 17,913,962 bases) unless noted.

| Function(s) | Files / Environment | Time and memory cost | Hard limits & measured cost |
|---|---|---|---|
| `count_matches`, `find_matches` | None (in-memory) | Mismatch (`m <= 64`): O((N + S·min(k, m))·(min(k, m) + 1)); Indel (`m <= 64`): O(N + S) reverse-Myers filter + O(m·k) DP at candidates; `m > 64`: scalar fallback; O(1) work memory per block (65,536 bases) | `MAX_PATTERN_LENGTH = 20000` (bounds DP & matches Biostrings); 0.048–0.077 s single-thread per search on `rnor7` |
| `seed_match_report`, `full_search`, `full_search_ranges` | None (in-memory); `workers` thread pool | Sum of grid searches across `workers` threads; O(S + matches) memory | `0.18–0.20 s` (`workers=None`) / `1.19–1.22 s` (`workers=1`), peak RSS `137–140 MiB` on `rnor7` |
| `Reference.from_paths`, `Reference.from_directory`, `Reference.from_gtf` | Explicit local EnsDb/GTF and 2bit/FASTA (+ `.fai`/`.gzi`) | EnsDb + 2bit: SQL-filtered & `mmap` range-decoded; `load_gtf`: O(exons) in-memory SQLite (~540 B/exon) | Feature width sum `<= 2^62 - 1` (`int64` safety); `hg38` GTF (1.65M exons): ~30 s, ~860 MiB |
| `read_fasta`, `read_deseq2_table`, `read_mirdb`, `read_trrust`, `read_string_links` | Explicit local file path | Streaming chunked O(lines) time | Table line limit `1024` chars (`read_mirdb`, `read_trrust`, `read_string_links`); `csv.field_size_limit()` for DESeq2; miRDB 6.0 (6.83M lines): 6.2 s, ~670 MiB (~155 MiB for 1 species); rat STRING 12.5 (14.1M lines): 8.6 s, ~95 MiB |
| `ecdf_test`, `ks_test`, `wilcoxon_test`, `dts_test`, `wasserstein_areas`, `benchmark_predictions` | None (in-memory) | KS/Wilcoxon/PR/ROC: O(n log n), O(n); DTS: O(`n_boot`·n), bounded blocks (27–80 MiB); Wasserstein: O(n log n + `n_interp` log n), 64K-point chunks | `n_interp >= 2`; pooled range bounds prevent float64 overflow (`D-034`, `D-038`); `benchmark_predictions` 1M rows: 0.33 s, 220 MiB |
| `kmer_counts`, `kmer_gene_counts` | None (in-memory) | O(N) counting in 2^20-window blocks; sparse CSR matrix + O(4^k) labels | Hard limit `1 <= k <= 12` (`4^12 = 16,777,216` labels, ~2 GiB peak for `k = 12`); `k = 7` on `rnor7`: 0.11 s, 360 MiB |
| `match_distances` | None (in-memory) | O(m log m + P) time; **quadratic output size:** `n(n - 1)/2` rows × 24 bytes for `n` matches in one sequence (allocated upfront via `np.full`) | 10,000 matches in one sequence = 49,995,000 rows (1.2 GB), 0.3 s |
| `e_value_null`, `wobble_bulge_null`, `e_values` | None (in-memory); `workers` thread pool | `n_random` shuffles across `workers` threads; result `genes × n_random × 4` bytes allocated upfront via `np.full` before first draw | `e_value_null` 1,000 shuffles on `rnor7`: 9–13 s (`workers=None`), 75 MiB peak |
| `wobble_bulge_matches`, `compensatory_sites` | None (in-memory); `workers` thread pool | Wobble/bulge: `1 + max_bulge·max(0, 6 - bulge_free)` searches; Compensatory: up to `O(guide_len^2)` windows, **up to `S·W·max_distance` pairs** | `max_bulge <= 19993`; `rnor7` defaults: wobble 0.40 s (~20 MiB), compensatory 1.4 s (~17 MiB) |
| `trrust_scores`, `string_gene_network`, `string_scores` | None (in-memory; `Reference` for STRING map) | O(E log E) edges, O(E + G) memory | Rat STRING defaults (84,654 edges): `string_gene_network` 0.04–0.2 s (25 MiB), `string_scores` 0.015 s (5 MiB) |
| `seedmatch.plot.*` | Extra `plot` (`matplotlib`); `MPLCONFIGDIR` cache | O(n) artists (`PolyCollection`/`LineCollection`), returns `Figure` without writing files | Side `< 50` in, layout canvas `<= 25,000,000` pixels (~95 MiB); `plot_ecdf` 22k rows: 0.033 s, 3 MiB |
