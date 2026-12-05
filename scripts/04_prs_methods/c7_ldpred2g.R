# c7_ldpred2g.R (2026-11-21, tool audit fixes 1-2): LDpred2-grid with the APOE region KEPT, same inputs / SD-QC / LD as c7_lassosum2.R.
# Grid: p = 21 values 1e-5..1 (log), h2 = LDSC h2 x {0.3, 0.7, 1, 1.4} (LDSC floor 0.01), sparse FALSE/TRUE = 168 models; the model is
# chosen later inside each CV training fold of the test cohort. Outputs prs/c7/ldpred2g_w/<name>.weights.tsv (ID A1 G1..) + .grid.tsv.
# Copy of 81_lassosum2.R for the ancestry-matched runs (outputs under prs/c7/; the original script is unchanged).
# lassosum2 (Prive, Arbel, Vilhjalmsson 2022) on HM3 variants, same inputs/QC/LD as LDpred2 (33_ldpred2.R).
# Usage: Rscript 81_lassosum2.R NAME ANC(eur|amr|eas). Grid: delta in {0.001,0.01,0.1,1} x 20 lambdas (80 models);
# the model is chosen later inside each CV training fold of the test cohort (as for the C+T threshold).
suppressMessages({library(bigsnpr); library(data.table)})
a <- commandArgs(TRUE); nm <- a[1]; anc <- a[2]
R <- "/path/to/project/"; NC <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "16"))
O <- paste0(R, "prs/c7/ldpred2g_w/"); dir.create(O, FALSE, TRUE)
ss <- fread(sprintf("%sprs/c7/sst/%s.tsv", R, nm))
info <- rbindlist(lapply(1:22, function(cc) fread(sprintf("%sldref/%s/chr%d_info.tsv", R, anc, cc))))
m <- merge(info, ss[, .(ID, a1s = a1, beta, beta_se, n_eff)], by = "ID"); m[a1s != a1, beta := -beta]; setorder(m, chr, local)
n0 <- nrow(m)  # APOE region KEPT
maf <- unlist(lapply(1:22, function(cc) { o <- snp_attach(sprintf("%sldref/%s/chr%d.rds", R, anc, cc)); x <- snp_MAF(snp_fastImputeSimple(o$genotypes, method = "mean2")); names(x) <- o$map$marker.ID; x }))
sd_ldref <- sqrt(2 * maf[m$ID] * (1 - maf[m$ID]))
binary <- grepl("AD$|^bell$|^eadb$|^finngen$|^japan$", nm)
sd_ss <- if (binary) 2 / sqrt(m$n_eff * m$beta_se^2 + m$beta^2) else {
  sdy <- sqrt(quantile(0.5 * (m$n_eff * m$beta_se^2 + m$beta^2), 0.01)); sdy / sqrt(m$n_eff * m$beta_se^2 + m$beta^2) }
bad <- is.na(sd_ldref) | sd_ss < 0.5 * sd_ldref | sd_ss > sd_ldref + 0.1 | sd_ss < 0.05 | sd_ldref < 0.05
m <- m[!bad]; cat(nm, anc, "matched after SD-QC (APOE kept)", nrow(m), "\n")
tmp <- tempfile(tmpdir = O)
for (cc in 1:22) { corr0 <- readRDS(sprintf("%sldref/%s/chr%d_corr.rds", R, anc, cc)); ii <- m[chr == cc]$local; corr0 <- corr0[ii, ii, drop = FALSE]
  if (cc == 1) corr <- as_SFBM(corr0, tmp, compact = TRUE) else corr$add_columns(corr0, nrow(corr)) }
df_beta <- m[, .(beta, beta_se, n_eff)]
# h2 from LDSC on the matched variants (floor 0.01, as in c7_ldpred2.R); grid of p x h2 x sparse
ldsc <- tryCatch(snp_ldsc(m$ld, nrow(info), chi2 = (m$beta / m$beta_se)^2, sample_size = m$n_eff, blocks = NULL), error = function(e) c(h2 = NA))
h2_ldsc <- ldsc[["h2"]]; h2_0 <- if (is.na(h2_ldsc) || h2_ldsc < 0.01) 0.01 else h2_ldsc
P <- expand.grid(p = signif(seq_log(1e-5, 1, length.out = 21), 2), h2 = signif(round(h2_0 * c(0.3, 0.7, 1, 1.4), 4), 3), sparse = c(FALSE, TRUE))
set.seed(1)
B <- snp_ldpred2_grid(corr, df_beta, P, ncores = NC, burn_in = 100, num_iter = 500)
keep <- which(colSums(B != 0, na.rm = TRUE) > 0 & is.finite(colSums(B)))
W <- data.table(ID = m$ID, A1 = m$a1, B[, keep, drop = FALSE]); setnames(W, c("ID", "A1", paste0("G", keep)))
fwrite(W, sprintf("%s%s.weights.tsv", O, nm), sep = "\t")
P$model <- paste0("G", seq_len(nrow(P))); P$n_nonzero <- colSums(B != 0, na.rm = TRUE); P$name <- nm; P$ld_anc <- anc; P$n_variants <- nrow(m); P$n_sdqc_removed <- sum(bad); P$h2_ldsc <- h2_ldsc
fwrite(P, sprintf("%s%s.grid.tsv", O, nm), sep = "\t"); file.remove(paste0(tmp, ".sbk")); cat("DONE", nm, length(keep), "of", nrow(P), "grid models\n")
