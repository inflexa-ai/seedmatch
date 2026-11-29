# Measure wall time and memory of SeedMatchR::SeedMatchReport for publication benchmarks.
#
# Environment variables:
#   BENCH_FASTA   path to the FASTA file (gene IDs as record IDs)
#   BENCH_DE      path to the 8+ column TSV DE table (must contain gene_id, log2FoldChange, padj, baseMean)
#   BENCH_REPEATS number of timed calls after one warmup call (default: 5)
#   BENCH_GUIDE   siRNA guide sequence 5'->3' (default: UUAUAGAGCAAGAACACUGUUUU)
#   BENCH_JSON    optional output path for JSON summary

suppressPackageStartupMessages({
  library(Biostrings)
  library(SeedMatchR)
})

rss_mib <- function() {
  pid <- Sys.getpid()
  val <- suppressWarnings(as.numeric(system(sprintf("ps -o rss= -p %d", pid), intern = TRUE)))
  if (length(val) == 1 && is.finite(val)) val / 1024 else NA_real_
}

json_escape <- function(x) {
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub("\"", "\\\\\"", x)
  paste0("\"", x, "\"")
}

json_num <- function(x) {
  if (length(x) == 0 || !is.finite(x)) "null" else sprintf("%.6f", x)
}

fasta <- Sys.getenv("BENCH_FASTA")
de_path <- Sys.getenv("BENCH_DE")
repeats <- as.integer(Sys.getenv("BENCH_REPEATS", "5"))
guide <- Sys.getenv("BENCH_GUIDE", "UUAUAGAGCAAGAACACUGUUUU")
json_out <- Sys.getenv("BENCH_JSON", "")

stopifnot(nzchar(fasta), nzchar(de_path), repeats >= 1)

seqs <- Biostrings::readDNAStringSet(fasta)
de <- utils::read.delim(de_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
rss_before <- rss_mib()

t0 <- proc.time()[["elapsed"]]
warmup_res <- SeedMatchR::SeedMatchReport(de, seqs, guide)
first_call_s <- proc.time()[["elapsed"]] - t0

times <- numeric(repeats)
result <- warmup_res
for (i in seq_len(repeats)) {
  t_start <- proc.time()[["elapsed"]]
  result <- SeedMatchR::SeedMatchReport(de, seqs, guide)
  times[[i]] <- proc.time()[["elapsed"]] - t_start
}
rss_after <- rss_mib()

report <- result$report
in_silico_total <- as.numeric(report$Total[report$Category == "In silico predictions"])
off_target_total <- as.numeric(report$Total[report$Category == "Off-target predictions"])
commit_file <- file.path(find.package("SeedMatchR"), "COMMIT")
seedmatchr_commit <- if (file.exists(commit_file)) trimws(readLines(commit_file, n = 1)) else ""

pkgs <- c("SeedMatchR", "Biostrings", "dplyr", "gt")
pkg_versions <- vapply(pkgs, function(p) as.character(packageVersion(p)), character(1))

times_json <- paste(vapply(times, json_num, character(1)), collapse = ", ")
vers_json <- paste(
  mapply(function(k, v) sprintf("%s: %s", json_escape(k), json_escape(v)), pkgs, pkg_versions),
  collapse = ", "
)

payload <- sprintf(
  paste0(
    "{\n",
    "  \"r_version\": %s,\n",
    "  \"seedmatchr_commit\": %s,\n",
    "  \"packages\": {%s},\n",
    "  \"n_sequences\": %d,\n",
    "  \"total_bases\": %d,\n",
    "  \"first_call_seconds\": %s,\n",
    "  \"repeat_seconds\": [%s],\n",
    "  \"median_seconds\": %s,\n",
    "  \"iqr_seconds\": %s,\n",
    "  \"min_seconds\": %s,\n",
    "  \"max_seconds\": %s,\n",
    "  \"rss_before_mib\": %s,\n",
    "  \"rss_after_mib\": %s,\n",
    "  \"in_silico_total\": %s,\n",
    "  \"off_target_total\": %s\n",
    "}\n"
  ),
  json_escape(as.character(getRversion())),
  json_escape(seedmatchr_commit),
  vers_json,
  length(seqs),
  sum(Biostrings::width(seqs)),
  json_num(first_call_s),
  times_json,
  json_num(stats::median(times)),
  json_num(stats::IQR(times)),
  json_num(min(times)),
  json_num(max(times)),
  json_num(rss_before),
  json_num(rss_after),
  json_num(in_silico_total),
  json_num(off_target_total)
)

if (nzchar(json_out)) {
  writeLines(payload, json_out)
} else {
  cat(payload)
}
