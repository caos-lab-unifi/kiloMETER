#!/usr/bin/env Rscript
# METER subtype (cohort, breast only): DMR beta table + EpiDISH RPC.

suppressPackageStartupMessages({
    library(METER)
    library(optparse)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--cov_dir", type = "character",
                help = "Directory with <sample>.bismark.cov.gz files"),
    make_option("--subtype_dmr", type = "character",
                help = "Subtype DMR table (RDS)"),
    make_option("--subtype_ref", type = "character",
                help = "Subtype reference matrix (RDS)"),
    make_option("--id_pattern", type = "character",
                default = ".bismark.cov.gz"),
    make_option("--min_sites", type = "integer", default = 10L)
)))

for (a in c("cov_dir", "subtype_dmr", "subtype_ref")) {
    if (is.null(opt[[a]]) || !nzchar(opt[[a]])) stop("Missing --", a)
}

message("[", Sys.time(), "] create_dmr_beta_table")
beta <- create_dmr_beta_table(
    dmr_table = readRDS(opt$subtype_dmr),
    path_cov_files = opt$cov_dir,
    id_pattern = opt$id_pattern,
    min_sites = opt$min_sites
)
saveRDS(beta, "dmr_beta_subtype.rds")

message("[", Sys.time(), "] meter_subtype")
est <- meter_subtype(ref_mat = readRDS(opt$subtype_ref), dmr_beta = beta)
saveRDS(est, "RPC_components.rds")
write.csv(cbind(samp_id = rownames(est), est), "RPC_components.csv",
          row.names = FALSE)

message("[", Sys.time(), "] METER subtype done (", nrow(est), " samples)")
