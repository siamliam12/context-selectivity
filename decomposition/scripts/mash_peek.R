# What is inside the mash GTEx files: object layout, row naming, the 44 tissue names.
# Run from ~/research/main:
#   micromamba run -n rmash Rscript decomposition/scripts/mash_peek.R \
#     | tee decomposition/logs/mash_peek.log
M <- "decomposition/data/raw/mash/gtexresults/"

p <- readRDS(paste0(M, "output/MatrixEQTLSumStats.Portable.Z.coved.K3.P3.lite.single.expanded.V1.posterior.rds"))
cat("posterior object:", paste(names(p), collapse=", "), "\n")
for (n in names(p)) cat("  ", n, ":", paste(dim(p[[n]]), collapse=" x "), "\n")
cat("\nfirst row names:\n"); print(head(rownames(p$posterior.means), 3))
cat("rows:", nrow(p$posterior.means), " unique genes:",
    length(unique(sub("_.*", "", rownames(p$posterior.means)))), "\n")

d <- readRDS(paste0(M, "data/MatrixEQTLSumStats.Portable.Z.rds"))
cat("\nZ object:", paste(names(d), collapse=", "), "\n")
cat("strong.z:", paste(dim(d$strong.z), collapse=" x "), "\n")
cat("\n44 tissue names, in column order:\n")
print(colnames(d$strong.z))
cat("\nrow names match between the two files:",
    identical(rownames(d$strong.z), rownames(p$posterior.means)), "\n")

cat("\nalltissueorder.txt:\n")
writeLines(readLines(paste0(M, "data/alltissueorder.txt")))
cat("\nabbreviate.names.txt:\n")
writeLines(readLines(paste0(M, "data/abbreviate.names.txt")))
