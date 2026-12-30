# =============================================================================
#  SI_covariates.R -- PAH fractions, other environmental variables and variation
#  partitioning (Tables S5 and S6).
#
#    si_pah_env_correlations    PAHs vs environment, Spearman
#    si_partial_rda_conditions  partial RDA of HMW PAHs, original and all conditions (Table S6)
#    si_variation_partitioning  unique contributions of four variable groups (Table S6)
#    si_envfit                  envfit of every PAH measure and variable (Table S5)
#    si_partial_mantel_pah      partial Mantel of every PAH measure (Table S5)
#    si_group_pah_correlations  function-group shares vs every PAH measure (Table S5)
# =============================================================================

source(here::here("Code", "functions.R"), encoding = "UTF-8")
dir.create(here::here("results"), showWarnings = FALSE)
write_res <- function(x, name) write.csv(x, here::here("results", paste0(name, ".csv")), row.names = FALSE)
rho_p <- function(x, y) {
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value)
}

LMW_PAH  <- c("Nap", "Ace", "Acenaphthylene", "Flu", "Phe", "Ant")
CONGENERS <- c(LMW_PAH, "Fl", "Py", "BaA", "Chr", "BbF", "BkF", "BaP", "DahA", "IcdP", "BghiP")
EN$LMW <- rowSums(EN[LMW_PAH])
stopifnot(all(abs(EN$LMW + EN$HMW - EN$sum_PAH) < 1e-6))
for (v in c("LMW", "HMW", "sum_PAH")) EN[[paste0(v, "_TOC")]] <- EN[[v]] / EN$TOC_pct
PAH_ALL <- c("HMW", "sum_PAH", "LMW", "HMW_TOC", "sum_PAH_TOC", "LMW_TOC", CONGENERS)
ENV_ALL <- c("clay_pct", "silt_pct", "sand_pct", "TOC_pct", "TON_pct", "CN",
             "Depth", "Sal", "Tem", "lon", "lat")

# ---- A. Correlations between PAHs and environment ----------------------------
cr <- expand.grid(pah = c("HMW", "sum_PAH", "LMW"), variable = c(ENV_ALL, "HMW", "LMW"),
                  stringsAsFactors = FALSE)
cr <- cbind(cr, t(mapply(function(a, b) rho_p(EN[[a]], EN[[b]]), cr$pah, cr$variable)))
write_res(cr, "si_pah_env_correlations")

# ---- Community sets -----------------------------------------------------------
sets <- list(all = GENUS_RARE, core = CORE$genus)
for (g in TROPHIC) sets[[g]] <- agg_genus(CORE$rarC[, CORE$prim == g, drop = FALSE])
sets$core_function <- CORE$comp

# ---- B. Partial RDA of HMW under different conditioning sets -------------------
COND <- list(
  original     = c("lon", "lat", "TOC_pct"),
  all_measured = c("lon", "lat", "TOC_pct", "TON_pct", "clay_pct", "silt_pct", "Depth", "Sal", "Tem"))
prda <- do.call(rbind, lapply(names(sets), function(s) {
  resp <- decostand(sets[[s]], "hellinger")
  do.call(rbind, lapply(names(COND), function(k) {
    f <- as.formula(paste("resp ~ HMW + Condition(", paste(COND[[k]], collapse = " + "), ")"))
    fit <- rda(f, data = EN)
    set.seed(123)
    av <- anova(fit, permutations = 999)
    data.frame(set = s, conditions = k, F = av$F[1], p = av$`Pr(>F)`[1],
               frac_total = fit$CCA$tot.chi / fit$tot.chi,
               frac_residual = fit$CCA$tot.chi / (fit$tot.chi - fit$pCCA$tot.chi))
  }))
}))
write_res(prda, "si_partial_rda_conditions")

# ---- C. Variation partitioning -------------------------------------------------
BLOCKS <- list(PAH = "HMW", sediment = c("clay_pct", "silt_pct", "TOC_pct", "TON_pct"),
               water = c("Depth", "Sal", "Tem"), space = c("lon", "lat"))
vp <- do.call(rbind, lapply(names(sets), function(s) {
  resp <- decostand(sets[[s]], "hellinger")
  v <- varpart(resp, EN[BLOCKS$PAH], EN[BLOCKS$sediment], EN[BLOCKS$water], EN[BLOCKS$space])
  do.call(rbind, lapply(names(BLOCKS), function(b) {
    others <- unlist(BLOCKS[setdiff(names(BLOCKS), b)])
    fit <- rda(resp, EN[BLOCKS[[b]]], EN[others])
    set.seed(123)
    av <- anova(fit, permutations = 999)
    alone <- rda(resp, EN[BLOCKS[[b]]])
    data.frame(set = s, block = b,
               adjR2_alone = RsquareAdj(alone)$adj.r.squared,
               adjR2_unique = RsquareAdj(fit)$adj.r.squared,
               p_unique = av$`Pr(>F)`[1])
  }))
}))
write_res(vp, "si_variation_partitioning")

# ---- D. Full envfit table ------------------------------------------------------
ef <- do.call(rbind, lapply(c("all", "core", TROPHIC), function(s) {
  po <- pcoa_bray(sets[[s]])
  env <- EN[match(po$sites, rownames(sets[[s]])), ]
  stopifnot(nrow(po$points) == nrow(EN))
  do.call(rbind, lapply(c(PAH_ALL, ENV_ALL), function(v) {
    set.seed(123)
    e <- envfit(po$points, env[v], permutations = 999)
    data.frame(set = s, variable = v, r2 = unname(e$vectors$r), p = unname(e$vectors$pvals))
  }))
}))
write_res(ef, "si_envfit")

# ---- E. Partial Mantel for every PAH measure -----------------------------------
geo_km <- as.dist(distm(EN[, c("lon", "lat")], fun = distHaversine) / 1000)
pm <- do.call(rbind, lapply(c("all", "core", TROPHIC), function(s) {
  D <- vegdist(sets[[s]], "bray")
  do.call(rbind, lapply(PAH_ALL, function(v) {
    set.seed(123)
    m <- mantel.partial(D, dist(EN[[v]]), geo_km, method = "spearman", permutations = 999)
    data.frame(set = s, variable = v, r = m$statistic, p = m$signif)
  }))
}))
write_res(pm, "si_partial_mantel_pah")

# ---- F. Function-group shares against every PAH measure ------------------------
gs <- expand.grid(group = TROPHIC, variable = PAH_ALL, stringsAsFactors = FALSE)
gs <- cbind(gs, t(mapply(function(g, v) rho_p(CORE$comp[, g], EN[[v]]), gs$group, gs$variable)))
write_res(gs, "si_group_pah_correlations")
