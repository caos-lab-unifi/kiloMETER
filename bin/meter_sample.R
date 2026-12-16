#!/usr/bin/env Rscript
# METER per-sample step: create_read_table + filter_cov_alpha100.
#
# Outputs (current directory):
#   <sample>.rds              read table (input of meter_detect_PTR)
#   <sample>.alpha100.cov.gz  coverage of alpha=0/1 reads (input of METER quant)

suppressPackageStartupMessages({
    library(METER)
    library(optparse)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--sample", type = "character"),
    make_option("--cpg", type = "character",
                help = "Bismark CpG_context file"),
    make_option("--dmr", type = "character", help = "DMR table (RDS)"),
    make_option("--min_sites", type = "integer", default = 6L)
)))

for (a in c("sample", "cpg", "dmr")) {
    if (is.null(opt[[a]]) || !nzchar(opt[[a]])) stop("Missing --", a)
}

bismark2bedgraph <- Sys.which("bismark2bedGraph")
if (!nzchar(bismark2bedgraph)) stop("bismark2bedGraph not found in PATH")

sample <- opt$sample
read_table_path <- paste0(sample, ".rds")

message("[", Sys.time(), "] create_read_table: ", sample)
read_table <- create_read_table(
    path_cpg_file = opt$cpg,
    dmr_table = readRDS(opt$dmr)
)
saveRDS(read_table, read_table_path)
rm(read_table)
invisible(gc())

# filter_cov_alpha100 writes "CpG_context_<sample>.txt.gz" in path_out: keep
# it in a subdirectory so it never clobbers the staged input file.
path_filter <- "filter_cov_alpha100"
message("[", Sys.time(), "] filter_cov_alpha100: ", sample)
filter_cov_alpha100(
    path_bismark2bedGraph = bismark2bedgraph,
    path_cpg_file = opt$cpg,
    path_read_table = read_table_path,
    path_out = path_filter,
    min_sites = opt$min_sites,
    remove_cpg = FALSE
)

cov <- list.files(path_filter, pattern = "\\.bismark\\.cov\\.gz$",
                  full.names = TRUE)
if (length(cov) != 1L) {
    stop("Expected one .bismark.cov.gz in ", path_filter, ", found ",
         length(cov))
}
if (!file.rename(cov, paste0(sample, ".alpha100.cov.gz"))) {
    stop("Cannot move ", cov)
}
unlink(file.path(path_filter, "CpG_context_*"))

message("[", Sys.time(), "] done: ", sample)
