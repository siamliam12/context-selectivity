# Export the mash posterior means and lfsr to CSV, with variant row names and the 44 tissue names.
# Run from ~/research/main:
#   micromamba run -n rmash Rscript decomposition/scripts/mash_export.R \
#     | tee decomposition/logs/mash_export.log
M <- "decomposition/data/raw/mash/gtexresults/"
OUT <- "decomposition/data/interim/"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

p <- readRDS(paste0(M, "output/MatrixEQTLSumStats.Portable.Z.coved.K3.P3.lite.single.expanded.V1.posterior.rds"))
d <- readRDS(paste0(M, "data/MatrixEQTLSumStats.Portable.Z.rds"))
tiss <- colnames(d$strong.z)
rp <- rownames(p$posterior.means); rz <- rownames(d$strong.z)
stopifnot(length(rp) == length(rz), all(rp == rz))
cat("row names match element by element:", all(rp == rz), "\n")
stopifnot(length(tiss) == ncol(p$posterior.means))

for (n in c("posterior.means", "lfsr")) {
  x <- p[[n]]
  colnames(x) <- tiss
  f <- paste0(OUT, "mash_", sub("\\.", "_", n), ".csv.gz")
  write.csv(as.data.frame(x), gzfile(f), quote = FALSE)
  cat("wrote", f, ":", nrow(x), "x", ncol(x), "\n")
}
cat("tissues:", paste(tiss, collapse = ", "), "\n")