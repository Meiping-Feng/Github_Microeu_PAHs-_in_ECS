# =============================================================================
#  SI_assembly_checks.R -- Checks of the assembly results. Run after
#  Fig7_CommunityAssembly.R, which writes the PAH cut used here.
#
#    si_specialists_equal_n  specialists with equal numbers of stations per PAH group
#    si_ncm_neutral_cores    neutral-band share of cores selected from simulated neutral communities
#    si_nst_by_group         NST within the lower- and higher-PAH groups
#    si_nst_group_tests      permutation tests of the NST difference
# =============================================================================

source(here::here("Code", "functions.R"), encoding = "UTF-8")
dir.create(here::here("results"), showWarnings = FALSE)
write_res <- function(x, name) write.csv(x, here::here("results", paste0(name, ".csv")), row.names = FALSE)

# Station split of Fig. 7A, read from the output of Fig7_CommunityAssembly.R
cut <- read.csv(here::here("results", "fig7a_specificity_occupancy.csv"))$pah_cut[1]
grp <- ifelse(EN$sum_PAH > cut, "higher", "lower")
low <- which(grp == "lower"); high <- which(grp == "higher")

# ---- A. Specialists with equal numbers of stations per group ----------------------
rel <- OTU_RARE / rowSums(OTU_RARE)
pres <- rel > 0
spec <- function(il, ih) {
  ml <- colMeans(rel[il, , drop = FALSE]); mh <- colMeans(rel[ih, , drop = FALSE])
  s <- ml + mh
  list(lower  = which(s > 0 & colMeans(pres[il, , drop = FALSE]) > 0.7 & ml / s > 0.7),
       higher = which(s > 0 & colMeans(pres[ih, , drop = FALSE]) > 0.7 & mh / s > 0.7))
}
lab <- core_trophic(colnames(OTU_RARE))
obs <- spec(low, high)
set.seed(123)
res <- do.call(rbind, lapply(seq_len(999), function(i) {
  s <- spec(low, sample(high, length(low)))
  data.frame(draw = i, group = c("all", TROPHIC),
    lower  = c(length(s$lower),  sapply(TROPHIC, function(g) sum(lab[s$lower] == g, na.rm = TRUE))),
    higher = c(length(s$higher), sapply(TROPHIC, function(g) sum(lab[s$higher] == g, na.rm = TRUE))))
}))
q <- function(x) quantile(x, c(0.5, 0.025, 0.975), names = FALSE)
eq <- do.call(rbind, lapply(c("all", TROPHIC), function(g) {
  r <- res[res$group == g, ]
  o <- function(k) if (g == "all") length(obs[[k]]) else sum(lab[obs[[k]]] == g, na.rm = TRUE)
  data.frame(group = g, n_per_group = length(low), observed_lower = o("lower"),
             observed_higher = o("higher"),
             lower_median = q(r$lower)[1], lower_lo = q(r$lower)[2], lower_hi = q(r$lower)[3],
             higher_median = q(r$higher)[1], higher_lo = q(r$higher)[2], higher_hi = q(r$higher)[3],
             prop_higher_gt_lower = mean(r$higher > r$lower))
}))
write_res(eq, "si_specialists_equal_n")

# ---- B. NCM: core departure expected from the selection criteria alone ------------
ncm <- function(spp) {
  N <- mean(rowSums(spp)); p <- colMeans(spp) / N; freq <- colMeans(spp > 0); d <- 1 / N
  fit <- minpack.lm::nlsLM(freq ~ pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE),
                           start = list(m = 0.1))
  m <- coef(fit)[["m"]]
  pred <- pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE)
  ci <- Hmisc::binconf(pred * nrow(spp), nrow(spp), method = "wilson", return.df = TRUE)
  list(m = m, N = N, p = p, part = ifelse(freq < ci$Lower, "below",
                                 ifelse(freq > ci$Upper, "above", "neutral")))
}
n_core <- length(CORE$otu)
fit <- ncm(OTU_RARE)
is_core <- colnames(OTU_RARE) %in% CORE$otu
core_stats <- function(part, core) c(in_band = 100 * mean(part[core] == "neutral"),
  above = 100 * mean(part[core] == "above"), below = 100 * mean(part[core] == "below"),
  all_in_band = 100 * mean(part == "neutral"))
observed <- core_stats(fit$part, is_core)

# Neutral communities: station counts are Dirichlet-multinomial with theta = N*m, the
# distribution underlying the Sloan model; the same occupancy ranking then picks a
# "core" of the same size.
n_st <- nrow(OTU_RARE); N <- round(fit$N)
set.seed(123)
sim <- t(replicate(200, {
  s <- t(replicate(n_st, {
    g <- rgamma(length(fit$p), shape = fit$N * fit$m * fit$p)
    drop(rmultinom(1, N, g))
  }))
  s <- s[, colSums(s) > 0, drop = FALSE]
  f <- ncm(s)
  ord <- order(-colMeans(s > 0), -colMeans(s / N))
  core <- seq_len(ncol(s)) %in% ord[seq_len(n_core)]
  core_stats(f$part, core)
}))
write_res(data.frame(measure = names(observed), observed = observed,
  sim_median = apply(sim, 2, median), sim_lo = apply(sim, 2, quantile, 0.025),
  sim_hi = apply(sim, 2, quantile, 0.975)), "si_ncm_neutral_cores")

# ---- C. NST within each PAH group -------------------------------------------------
subsets <- c("all", TROPHIC)
nst <- list(); tests <- list()
for (sub in subsets) {
  m <- if (sub == "all") CORE$rarC else CORE$rarC[, CORE$prim == sub, drop = FALSE]
  m <- m[, colSums(m) > 0, drop = FALSE]
  g <- data.frame(grp = grp, row.names = rownames(m))
  set.seed(123)
  tn <- NST::tNST(comm = m, group = g, dist.method = "bray", abundance.weighted = TRUE,
                  rand = 100, null.model = "PF", output.rand = TRUE, SES = FALSE, RC = FALSE,
                  nworker = 1)
  nst[[sub]] <- cbind(subset = sub, tn$index.grp[c("group", "size", "ST.i.bray", "NST.i.bray", "MST.i.bray")])
  set.seed(123)
  pa <- NST::nst.panova(nst.result = tn, rand = 999)
  tests[[sub]] <- cbind(subset = sub, pa)
}
write_res(do.call(rbind, nst), "si_nst_by_group")
write_res(do.call(rbind, tests), "si_nst_group_tests")
