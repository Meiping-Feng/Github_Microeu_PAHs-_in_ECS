# =============================================================================
#  SI_sensitivity.R -- Sensitivity of the core and mixotroph results.
#
#    si_genus_level_labels          only OTUs whose trophic mode was assigned at genus level
#    si_genus_level_niche_breadth   niche breadth of the trophic groups with these OTUs only
#    si_core_fraction               core and core-mixotroph shares of all reads (Table S4)
#    si_core_fraction_correlations  these shares vs PAHs, Spearman
#    si_mixotroph_dominance         Scrippsiella (and Alexandrium) reads removed
# =============================================================================

source(here::here("Code", "functions.R"), encoding = "UTF-8")
dir.create(here::here("results"), showWarnings = FALSE)
write_res <- function(x, name) write.csv(x, here::here("results", paste0(name, ".csv")), row.names = FALSE)
rho_p <- function(x, y) {
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value)
}

geo_km <- as.dist(distm(EN[, c("lon", "lat")], fun = distHaversine) / 1000)
genus <- taxon_of(CORE$otu, "genus")
level <- core_tab$assignment_level[match(CORE$otu, core_tab[["OTU ID"]])]
stopifnot(!anyNA(level))

# ---- A. Only OTUs whose trophic mode was assigned at genus level ----------------
keep <- level == "genus"
sens <- do.call(rbind, lapply(c("all_labels", "genus_level_only"), function(lab) {
  k <- if (lab == "all_labels") rep(TRUE, length(keep)) else keep
  rar <- CORE$rarC[, k]; prim <- CORE$prim[k]
  comp <- sapply(TROPHIC, function(g) rowSums(rar[, prim == g, drop = FALSE]) / rowSums(rar))
  resp <- decostand(comp, "hellinger")
  fit <- rda(resp ~ HMW + Condition(lon + lat + TOC_pct), data = EN)
  set.seed(123); av <- anova(fit, permutations = 999)
  do.call(rbind, lapply(TROPHIC, function(g) {
    m <- agg_genus(rar[, prim == g, drop = FALSE])
    stopifnot(all(rowSums(m) > 0))
    po <- pcoa_bray(m)
    set.seed(123); e <- envfit(po$points, EN["HMW"], permutations = 999)
    set.seed(123); pm <- mantel.partial(vegdist(m, "bray"), dist(EN$HMW), geo_km,
                                        method = "spearman", permutations = 999)
    h <- rho_p(comp[, g], EN$HMW); t <- rho_p(comp[, g], EN$sum_PAH)
    data.frame(labels = lab, group = g, n_otu = sum(prim == g),
               n_genus = length(unique(genus[k][prim == g])),
               rho_HMW = h[["rho"]], p_HMW = h[["p"]], rho_total = t[["rho"]], p_total = t[["p"]],
               envfit_r2 = unname(e$vectors$r), envfit_p = unname(e$vectors$pvals),
               mantel_r = pm$statistic, mantel_p = pm$signif,
               prda_F = av$F[1], prda_p = av$`Pr(>F)`[1])
  }))
}))
write_res(sens, "si_genus_level_labels")

# ---- B. Core read fraction per station -------------------------------------------
total <- rowSums(OTU_RARE)
core_reads <- rowSums(CORE$rarC)
mix <- CORE$prim == "mixotroph"
frac <- data.frame(Site = EN$Site, HMW = EN$HMW, sum_PAH = EN$sum_PAH,
  core_frac = core_reads / total,
  mixo_in_core = rowSums(CORE$rarC[, mix]) / core_reads,
  mixo_core_in_all = rowSums(CORE$rarC[, mix]) / total)
write_res(frac, "si_core_fraction")
fs <- expand.grid(measure = names(frac)[4:6], pah = c("HMW", "sum_PAH"), stringsAsFactors = FALSE)
fs <- cbind(fs, t(mapply(function(a, b) rho_p(frac[[a]], frac[[b]]), fs$measure, fs$pah)),
            median = vapply(fs$measure, function(a) median(frac[[a]]), numeric(1)),
            min = vapply(fs$measure, function(a) min(frac[[a]]), numeric(1)),
            max = vapply(fs$measure, function(a) max(frac[[a]]), numeric(1)))
write_res(fs, "si_core_fraction_correlations")

# ---- C. Mixotroph pattern without its two dominant genera --------------------------
drop_rho <- function(drop, denom_too = FALSE) {
  d <- mix & genus %in% drop
  num <- rowSums(CORE$rarC[, mix & !d, drop = FALSE])
  den <- if (denom_too) rowSums(CORE$rarC[, !d]) else core_reads
  rho_p(num / den, EN$HMW)
}
removed <- list(none = character(0), Scrippsiella = "Scrippsiella",
                Scrippsiella_Alexandrium = c("Scrippsiella", "Alexandrium"))
dom <- do.call(rbind, lapply(names(removed), function(n) do.call(rbind, lapply(c(FALSE, TRUE), function(dt) {
  r <- drop_rho(removed[[n]], dt)
  data.frame(removed = n, removed_from_denominator = dt, rho = r[["rho"]], p = r[["p"]])
}))))
write_res(dom, "si_mixotroph_dominance")

# ---- D. Niche breadth with genus-level labels only -----------------------------------
# Same tests as Fig. 7b.
nb <- do.call(rbind, lapply(c("all_labels", "genus_level_only"), function(lab) {
  nd <- CORE$niche[if (lab == "all_labels") rep(TRUE, length(keep)) else keep, ]
  pw <- pairwise.wilcox.test(nd$B, nd$type, p.adjust.method = "BH")$p.value
  med <- tapply(nd$B, nd$type, median)
  data.frame(labels = lab, kruskal_p = kruskal.test(B ~ type, data = nd)$p.value,
             median_autotroph = med[["autotroph"]], median_heterotroph = med[["heterotroph"]],
             median_mixotroph = med[["mixotroph"]],
             auto_hetero_p_BH = pw["heterotroph", "autotroph"])
}))
write_res(nb, "si_genus_level_niche_breadth")
