# Overlap re-check after MetaSubtract (229_metasubtract.py), same LDSC cross-trait intercept as 212_overlap_uff.R.
# For each overlapping test set t (ADSP NHW, FHS, ADNI NHW): its own AD GWAS (227 xsub: the test people) against each external GWAS before
# (uffEUR, bl26main, bl26noproxy, bl26nobb) and after subtraction (lf_<gwas>_<t>); for ADSP and ADNI also our training AD GWAS
# (adspNHW_AD, adniNHW_AD) as in 212. Intercept ~ 0 after subtraction = no remaining shared people; < 0 = over-correction.
# Inputs: prs/c7/sst_matched/<name>_eur_qc.tsv (LDpred2 QC) ; xsub GWAS matched here to ldref/eur info. Writes results/checks/overlap_ldsc_lf.tsv
suppressMessages(library(data.table))
R <- "/path/to/project/"; C <- paste0(R, "c7/"); anc <- "eur"
INFO <- rbindlist(lapply(1:22, function(cc) fread(sprintf("%sldref/%s/chr%d_info.tsv", R, anc, cc))))
M <- nrow(INFO)
rd <- function(n) fread(sprintf("%sprs/c7/sst_matched/%s_eur_qc.tsv", R, n))
xs <- function(t) { g <- fread(sprintf("%sxsub/gwas_%s.AD.glm.logistic.hybrid", C, t)); g <- g[ERRCODE == "."]
  ph <- fread(sprintf("%sxsub/%s.pheno", C, t)); neff <- 4 / (1 / sum(ph$AD == 2) + 1 / sum(ph$AD == 1))
  d <- merge(INFO[, .(ID, a1, a0, chr, pos38, ld)], g[, .(ID, A1, b = log(OR), se = `LOG(OR)_SE`)], by = "ID")
  d[, z := ifelse(A1 == a1, b / se, -b / se)]; d[, n_eff := neff]; d[is.finite(z), .(ID, chr, pos38, a1, a0, z, n_eff, ld)] }
filt <- function(d) { d <- d[!(chr == 6 & pos38 > 25e6 & pos38 < 34e6)]; d <- d[!(chr == 19 & pos38 > 43.9e6 & pos38 < 45.9e6)]; d[z^2 < max(80, median(n_eff) / 1000)] }
wls <- function(y, x, w) { X <- cbind(1, x); solve(crossprod(X, X * w), crossprod(X, y * w)) }
h2fit <- function(z, N, l) { h <- 0.1; for (it in 1:2) { w <- 1 / (pmax(l, 1) * (1 + N * h * l / M)^2); b <- wls(z^2, N * l / M, w); h <- max(min(b[2], 1), 1e-4) }; b }
gfit <- function(z1, z2, N1, N2, l) { h1 <- h2fit(z1, N1, l)[2]; h2 <- h2fit(z2, N2, l)[2]
  w <- 1 / (pmax(l, 1) * (1 + N1 * max(h1, 1e-4) * l / M) * (1 + N2 * max(h2, 1e-4) * l / M)); wls(z1 * z2, sqrt(N1 * N2) * l / M, w) }
jk <- function(f, n, nb = 200) { bl <- cut(seq_len(n), nb, labels = FALSE); full <- f(rep(TRUE, n)); ps <- sapply(1:nb, function(b) f(bl != b))
  c(full, sqrt((nb - 1) / nb * sum((ps - mean(ps))^2))) }
G <- c("uffEUR", "bl26main", "bl26noproxy", "bl26nobb"); S <- list(); out <- list()
get <- function(n) { if (is.null(S[[n]])) S[[n]] <<- if (grepl("^x_", n)) xs(sub("^x_", "", n)) else rd(n); S[[n]] }
for (t in c("adspNHW", "fhsNHW", "adniNHW")) {
  ours <- c(paste0("x_", t), list(adspNHW = "adspNHW_AD", adniNHW = "adniNHW_AD", fhsNHW = NULL)[[t]])
  for (a in ours) for (g in G) for (b in c(g, sprintf("lf_%s_%s", g, t))) {
    if (!grepl("^x_", b) && !file.exists(sprintf("%sprs/c7/sst_matched/%s_eur_qc.tsv", R, b))) next
    d <- merge(filt(get(a))[, .(ID, chr, pos38, a1, z1 = z, N1 = n_eff, ld)], filt(get(b))[, .(ID, a1b = a1, z2 = z, N2 = n_eff)], by = "ID")
    d[a1 != a1b, z2 := -z2]; setorder(d, chr, pos38)
    r <- jk(function(k) gfit(d$z1[k], d$z2[k], d$N1[k], d$N2[k], d$ld[k])[1], nrow(d)); N1 <- median(d$N1); N2 <- median(d$N2)
    out[[length(out) + 1]] <- data.table(test = t, ours = a, gwas = g, version = ifelse(b == g, "original", "subtracted"), trait2 = b, estimate = r[1], se = r[2], N1 = N1, N2 = N2,
      n_snps = nrow(d), z = r[1] / r[2], p = 2 * pnorm(-abs(r[1] / r[2])), Nshared_eff = r[1] * sqrt(N1 * N2), frac_of_ours = r[1] * sqrt(N1 * N2) / N1)
    print(out[[length(out)]]) } }
o <- rbindlist(out); fwrite(o, paste0(R, "results/checks/overlap_ldsc_lf.tsv"), sep = "\t"); print(o)
