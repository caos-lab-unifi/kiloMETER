#!/usr/bin/env Rscript
# METER quant (cohort): DMS beta table + proportion of tumor-like sites (PTS).

suppressPackageStartupMessages({
    library(METER)
    library(optparse)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--cov_dir", type = "character",
                help = "Directory with <sample>.alpha100.cov.gz files"),
    make_option("--dms", type = "character", help = "DMS table (RDS)"),
    make_option("--id_pattern", type = "character",
                default = ".alpha100.cov.gz")
)))

for (a in c("cov_dir", "dms")) {
    if (is.null(opt[[a]]) || !nzchar(opt[[a]])) stop("Missing --", a)
}

dms <- readRDS(opt$dms)

message("[", Sys.time(), "] create_dms_beta_table")
beta <- create_dms_beta_table(
    dms_table = dms,
    path_cov_files = opt$cov_dir,
    id_pattern = opt$id_pattern
)
saveRDS(beta, "dms_beta.rds")

message("[", Sys.time(), "] meter_quant_PTS")
pts <- meter_quant_PTS(dms_table = dms, beta_table = beta)
saveRDS(pts, "meter_quant_PTS.rds")
write.csv(pts, "meter_quant_PTS.csv", row.names = FALSE)

message("[", Sys.time(), "] METER quant done (", nrow(pts), " samples)")
