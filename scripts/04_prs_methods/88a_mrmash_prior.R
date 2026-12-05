# Prior covariance matrices for mr.mash-rss: canonical (mr.mashr::compute_canonical_covs: singletons, shared/equal effects,
# heterogeneity grid) plus data-driven matrices (compute_data_driven_covs on genome-wide strong signals, the strongest variant per
# LD block with max |z| > 3) when that step runs; each scaled by the grid {1e-6,1e-5,1e-4,1e-3,1e-2} (expand_covs, plus a zero matrix).
suppressMessages({library(data.table); library(mr.mashr)})
co <- commandArgs(TRUE)[1]; R <- "/path/to/project/"
TR <- if (co == "adsp") c("adspMEM", "adspEXF", "adspLAN") else c("u19Recall", "u19Language", "u19ExecVSP")
dir.create(sprintf("%sprs/mrmash_work/", R), FALSE, TRUE)
S <- lapply(TR, function(t) fread(sprintf("%sprs/sst/%s.tsv", R, t))[, .(ID, chr, pos38, a1, z = beta / beta_se, n = n_eff)])
m <- S[[1]]; setnames(m, c("z", "n", "a1"), c("z1", "n1", "a11"))
for (k in 2:length(TR)) { x <- S[[k]][, .(ID, a1, z, n)]; setnames(x, c("ID", paste0("a1", k), paste0("z", k), paste0("n", k))); m <- merge(m, x, by = "ID") }
for (k in 2:length(TR)) m[get(paste0("a1", k)) != a11, (paste0("z", k)) := -get(paste0("z", k))]
m <- m[!(chr == 19 & pos38 >= 43.9e6 & pos38 <= 45.9e6)]
blk <- fread(sprintf("%sref/blocks/berisa_eur_hg38.tsv", R)); m[, block := NA_integer_]
for (b in seq_len(nrow(blk))) m[chr == blk$chr[b] & pos38 >= blk$start[b] & pos38 < blk$end[b], block := b]
Z <- as.matrix(m[, paste0("z", seq_along(TR)), with = FALSE]); m[, zmax := apply(abs(Z), 1, max)]
top <- m[!is.na(block)][order(-zmax)][, .SD[1], by = block][zmax > 3]
Zs <- as.matrix(top[, paste0("z", seq_along(TR)), with = FALSE]); Ns <- as.matrix(top[, paste0("n", seq_along(TR)), with = FALSE])
S0 <- compute_canonical_covs(length(TR), singletons = TRUE, hetgrid = c(0, 0.25, 0.5, 0.75, 1))
dd <- tryCatch(compute_data_driven_covs(list(Bhat = Zs / sqrt(Ns), Shat = 1 / sqrt(Ns)), n_pcs = min(3, length(TR) - 1)), error = function(e) { cat("data-driven covs skipped:", conditionMessage(e), "\n"); NULL })
if (!is.null(dd)) S0 <- c(S0, dd)
G <- expand_covs(S0, c(1e-6, 1e-5, 1e-4, 1e-3, 1e-2), zeromat = TRUE)
saveRDS(G, sprintf("%sprs/mrmash_work/%s_S0.rds", R, co)); cat(co, "strong signals", nrow(top), "prior matrices", length(G), "data-driven", !is.null(dd), "\n")
