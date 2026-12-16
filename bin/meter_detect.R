#!/usr/bin/env Rscript
# METER detect (cohort): proportion of tumor-like reads (PTR) + detection call.

suppressPackageStartupMessages({
    library(METER)
    library(optparse)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--read_tables", type = "character",
                help = "Directory with <sample>.rds read tables"),
    make_option("--ptr_zscores", type = "character",
                help = "RDS with PTR z-score thresholds"),
    make_option("--z_col", type = "character", default = "z3",
                help = "Threshold column [default: %default]"),
    make_option("--est_method", type = "character", default = "PTR_all",
                help = "Threshold row [default: %default]"),
    make_option("--min_sites", type = "integer", default = 6L),
    make_option("--cores", type = "integer", default = 1L)
)))

for (a in c("read_tables", "ptr_zscores")) {
    if (is.null(opt[[a]]) || !nzchar(opt[[a]])) stop("Missing --", a)
}

zs <- as.data.frame(readRDS(opt$ptr_zscores))
if (!opt$z_col %in% colnames(zs)) {
    stop("Column '", opt$z_col, "' not in ", opt$ptr_zscores, " (",
         paste(colnames(zs), collapse = ", "), ")")
}
thr <- zs[[opt$z_col]][zs$est_method == opt$est_method]
if (length(thr) != 1L || is.na(thr)) {
    stop("Cannot get a unique ", opt$est_method, "/", opt$z_col,
         " threshold from ", opt$ptr_zscores)
}
ptr_col <- tolower(opt$est_method)

message("[", Sys.time(), "] meter_detect_PTR")
ptr <- meter_detect_PTR(
    path_read_tables = opt$read_tables,
    min_sites = opt$min_sites,
    ncores = opt$cores
)
ptr$threshold <- thr
ptr$threshold_def <- paste(opt$est_method, opt$z_col, sep = ":")
ptr$meter_detected <- ptr[[ptr_col]] >= thr

saveRDS(ptr, "meter_detect_PTR.rds")
write.csv(ptr, "meter_detect_PTR.csv", row.names = FALSE)

message("[", Sys.time(), "] METER detect done (", nrow(ptr), " samples, ",
        "threshold ", signif(thr, 4), ")")
