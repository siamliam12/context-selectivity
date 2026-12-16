# Do the mash posterior and Z files line up? Row order and column order.
# Run from ~/research/main:
#   micromamba run -n rmash Rscript decomposition/scripts/mash_align.R \
#     | tee decomposition/logs/mash_align.log
M <- "decomposition/data/raw/mash/gtexresults/"
p <- readRDS(paste0(M, "output/MatrixEQTLSumStats.Portable.Z.coved.K3.P3.lite.single.expanded.V1.posterior.rds"))
d <- readRDS(paste0(M, "data/MatrixEQTLSumStats.Portable.Z.rds"))

rp <- rownames(p$posterior.means); rz <- rownames(d$strong.z)
cat("same set:", setequal(rp, rz), " identical order:", identical(rp, rz), "\n")
diff <- which(rp != rz)
cat("rows out of order:", length(diff), "\n")
if (length(diff)) { cat("first few:\n"); print(head(data.frame(posterior = rp[diff], Z = rz[diff]), 5)) }

m <- p$posterior.means
b <- d$strong.b[match(rp, rz), ]
tiss <- colnames(d$strong.z)
C <- cor(m, b, use = "pairwise.complete.obs")
own <- diag(C)
best <- apply(C, 1, max)
cat("\nPer column: its own correlation with the same tissue's raw effects,\n")
cat("and the largest correlation it has with any tissue.\n")
print(data.frame(tissue = tiss, own = round(own, 3), best = round(best, 3),
                 best_is = tiss[apply(C, 1, which.max)]), row.names = FALSE)
cat("\nlowest own correlation:", round(min(own), 3), "at", tiss[which.min(own)], "\n")
cat("columns whose own correlation is below 0.8:", sum(own < 0.8), "\n")