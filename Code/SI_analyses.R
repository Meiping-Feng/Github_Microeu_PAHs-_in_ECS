# =============================================================================
#  SI_analyses.R -- Supplementary figures and statistics cited in the manuscript.
#
#  Run from anywhere inside the repository:  Rscript Code/SI_analyses.R
#  Output: results/si_*.csv, figures/FigS4_partial_mantel.{pdf,png}
#
#    si_dataset_summary        OTU / genus / phylum counts; HMW share of total PAHs
#    si_pah_rings              per-station PAHs by ring number
#    si_pah_compounds          range, mean, SD and risk quotient of each PAH (Table S2)
#    si_risk_quotients         integrated risk quotient per station
#    si_environment_summary    summary of the environmental variables (Table S3)
#    si_alpha_diversity        per-station alpha diversity (Table S4)
#    si_alpha_correlations     alpha diversity vs environment, Spearman (Fig. S3)
#    si_partial_mantel         whole, core and core function groups vs environment,
#                              geography controlled (Fig. S4, figures/FigS4_partial_mantel)
#    si_partial_rda            core functional composition ~ HMW | lon + lat + TOC (reported in the text)
#    si_mixotroph_sensitivity  leave-one-station-out and without-Scrippsiella rho (reported in the text)
#    si_mixotroph_genera       read shares of Scrippsiella and Alexandrium
# =============================================================================

source(here::here("Code", "functions.R"), encoding = "UTF-8")
dir.create(here::here("results"), showWarnings = FALSE)
write_res <- function(x, name) write.csv(x, here::here("results", paste0(name, ".csv")), row.names = FALSE)
spearman <- function(x, y) {
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value)
}

## ---- Data set and PAH composition ----------------------------------------------
RINGS <- c(Nap = 2, Ace = 3, Acenaphthylene = 3, Flu = 3, Phe = 3, Ant = 3,
           Fl = 4, Py = 4, BaA = 4, Chr = 4, BbF = 5, BkF = 5, BaP = 5, DahA = 5,
           IcdP = 6, BghiP = 6)
rings <- sapply(2:6, function(r) rowSums(EN[names(RINGS)[RINGS == r]]))
colnames(rings) <- paste0("ring", 2:6)
stopifnot(all(abs(rowSums(rings) - EN$sum_PAH) < 1e-6),            # 16 compounds = total
          all(abs(rowSums(rings[, c("ring4", "ring5", "ring6")]) - EN$HMW) < 1e-6))
write_res(data.frame(Site = EN$Site, rings, sum_PAH = EN$sum_PAH, HMW = EN$HMW), "si_pah_rings")

known <- function(x) !is.na(x) & x != "norank"
hmw_pct <- 100 * EN$HMW / EN$sum_PAH
write_res(data.frame(
  otus = nrow(TAXA),
  genera = length(unique(TAXA$genus[known(TAXA$genus)])),
  phyla_silva = length(unique(TAXA$phylum_ori[known(TAXA$phylum_ori)])),
  otus_rarefied = ncol(OTU_RARE), rarefaction_depth = sum(OTU_RARE[1, ]),
  hmw_pct_mean = mean(hmw_pct), hmw_pct_min = min(hmw_pct), hmw_pct_max = max(hmw_pct)),
  "si_dataset_summary")

# Risk quotients against the negligible concentrations (NCs, ng/g) of Cao et al. (2010);
# the integrated quotient sums the individual quotients >= 1.
CQV_NC <- c(Nap = 1.4, Acenaphthylene = 1.2, Ace = 1.2, Flu = 1.2, Phe = 5.1, Ant = 1.2,
            Fl = 26, Py = 1.2, BaA = 3.6, Chr = 107, BbF = 3.6, BkF = 24, BaP = 27,
            IcdP = 59, DahA = 27, BghiP = 75)
stopifnot(setequal(names(CQV_NC), names(RINGS)))
pah <- as.matrix(EN[names(CQV_NC)])
rq  <- sweep(pah, 2, CQV_NC, "/")
write_res(data.frame(compound = names(CQV_NC), rings = RINGS[names(CQV_NC)],
                     min = apply(pah, 2, min), max = apply(pah, 2, max), mean = colMeans(pah),
                     sd = apply(pah, 2, sd), cqv_nc = CQV_NC, max_rq_nc = apply(rq, 2, max)),
          "si_pah_compounds")
write_res(data.frame(Site = EN$Site, sum_rq_nc = rowSums(rq * (rq >= 1))), "si_risk_quotients")

ENV_S3 <- c("Sal", "Tem", "Depth", "clay_pct", "silt_pct", "sand_pct", "TOC_pct", "TON_pct")
write_res(do.call(rbind, lapply(ENV_S3, function(v) data.frame(
  variable = v, min = min(EN[[v]]), median = median(EN[[v]]), mean = mean(EN[[v]]),
  max = max(EN[[v]])))), "si_environment_summary")

## ---- Alpha diversity (whole rarefied OTU table) ----------------------------------
alpha <- data.frame(
  Site = rownames(OTU_RARE),
  Richness = rowSums(OTU_RARE > 0),
  Chao1 = estimateR(OTU_RARE)["S.chao1", ],
  Shannon = diversity(OTU_RARE, "shannon"),
  Simpson = diversity(OTU_RARE, "simpson"),
  Goods_coverage = 1 - rowSums(OTU_RARE == 1) / rowSums(OTU_RARE))
alpha$Pielou <- alpha$Shannon / log(alpha$Richness)
write_res(alpha, "si_alpha_diversity")

ALPHA_TESTED <- c("Richness", "Chao1", "Shannon", "Simpson")
ENV_ALPHA <- c("sum_PAH", "HMW", "Sal", "Tem", "Depth", "TOC_pct", "TON_pct", "clay_pct", "silt_pct",
               "lon")
ac <- expand.grid(index = ALPHA_TESTED, variable = ENV_ALPHA, stringsAsFactors = FALSE)
ac <- cbind(ac, t(mapply(function(i, v) spearman(alpha[[i]], EN[[v]]), ac$index, ac$variable)))
# BH family for the PAH claim: 4 indices x 2 PAH variables
is_pah <- ac$variable %in% PAH_VARS
ac$p_BH_pah_family <- NA
ac$p_BH_pah_family[is_pah] <- p.adjust(ac$p[is_pah], "BH")
write_res(ac, "si_alpha_correlations")

## ---- Partial Mantel, whole / core / core function groups (Fig. S4) -------------
# Same settings as Fig. 3a: genus-level Bray-Curtis, Spearman, 999 permutations,
# great-circle distance partialled out. The whole and core rows reproduce
# results/fig3a_partial_mantel.csv.
ENV9 <- c(HMW = "HMW PAH", sum_PAH = "Total PAH", Depth = "Depth", Sal = "Salinity",
          Tem = "Temperature", TOC_pct = "TOC", TON_pct = "TON", clay_pct = "Clay", silt_pct = "Silt")
SETS <- c(all = "Whole community", core = "Core group", autotroph = "Core autotrophs",
          heterotroph = "Core heterotrophs", mixotroph = "Core mixotrophs")
set_comm <- list(all = GENUS_RARE, core = CORE$genus)
for (g in TROPHIC) set_comm[[g]] <- agg_genus(CORE$rarC[, CORE$prim == g, drop = FALSE])
geo_km <- as.dist(distm(EN[, c("lon", "lat")], fun = distHaversine) / 1000)
pm <- do.call(rbind, lapply(names(SETS), function(s) {
  stopifnot(all(rowSums(set_comm[[s]]) > 0))
  D <- vegdist(set_comm[[s]], "bray")
  do.call(rbind, lapply(names(ENV9), function(v) {
    set.seed(123)
    mp <- mantel.partial(D, dist(EN[[v]]), geo_km, method = "spearman", permutations = 999)
    data.frame(set = s, variable = v, r = mp$statistic, p = mp$signif)
  }))
}))
write_res(pm, "si_partial_mantel")

pm$set_lab <- factor(SETS[pm$set], levels = SETS)
pm$var_lab <- factor(ENV9[pm$variable], levels = rev(ENV9))
pm$star <- ifelse(pm$p <= 0.001, "***", ifelse(pm$p < 0.01, "**", ifelse(pm$p < 0.05, "*", "")))
pm$lab  <- sprintf("%.2f%s", pm$r, pm$star)
figS4 <- ggplot(pm, aes(set_lab, var_lab, fill = r)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = lab, fontface = ifelse(p < 0.05, "bold", "plain"),
                color = abs(r) > 0.3), size = 3.2, show.legend = FALSE) +
  annotate("rect", xmin = 0.5, xmax = length(SETS) + 0.5, ymin = length(ENV9) - 1.5,
           ymax = length(ENV9) + 0.5, fill = NA, color = "black", linewidth = 0.7) +
  scale_fill_distiller(palette = "RdBu", limits = c(-0.5, 0.5), name = "Partial\nMantel r") +
  scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 11) +
  theme(panel.border = element_rect(fill = NA, color = "black", linewidth = 0.8),
        axis.line = element_blank(), axis.text = element_text(color = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1))
save_fig(figS4, "FigS4_partial_mantel", width = 6.2, height = 5.2)

## ---- Partial RDA of core functional composition ----------------------------------
resp <- decostand(CORE$comp, "hellinger")
fit  <- rda(resp ~ HMW + Condition(lon + lat + TOC_pct), data = EN)
set.seed(123)
av <- anova(fit, permutations = 999)
write_res(data.frame(
  response = "Hellinger-transformed within-core shares of autotrophs, heterotrophs, mixotrophs",
  conditions = "lon + lat + TOC_pct",
  F = av$F[1], df = av$Df[1], df_residual = av$Df[2], p = av$`Pr(>F)`[1],
  constrained_over_total = fit$CCA$tot.chi / fit$tot.chi,
  constrained_over_conditioned_residual = fit$CCA$tot.chi / (fit$tot.chi - fit$pCCA$tot.chi),
  adj_r2 = RsquareAdj(fit)$adj.r.squared), "si_partial_rda")

## ---- Mixotroph sensitivity and genus read shares -----------------------------------
mix <- CORE$comp[, "mixotroph"]
core_genus <- taxon_of(CORE$otu, "genus")
is_mix  <- CORE$prim == "mixotroph"
is_scr  <- is_mix & core_genus %in% "Scrippsiella"
mix_wo_scr <- rowSums(CORE$rarC[, is_mix & !is_scr]) / rowSums(CORE$rarC)
loo <- vapply(seq_len(N_STATIONS), function(i) cor(mix[-i], EN$HMW[-i], method = "spearman"), numeric(1))
write_res(rbind(
  data.frame(check = "all stations", omitted = NA, rho = cor(mix, EN$HMW, method = "spearman")),
  data.frame(check = "leave one station out", omitted = EN$Site, rho = loo),
  data.frame(check = "Scrippsiella reads removed (core denominator kept)", omitted = NA,
             rho = cor(mix_wo_scr, EN$HMW, method = "spearman"))), "si_mixotroph_sensitivity")

# Shares use the rarefied core table (same basis as all core analyses).
write_res(do.call(rbind, lapply(c("Scrippsiella", "Alexandrium"), function(g) {
  idx <- is_mix & core_genus %in% g
  data.frame(genus = g,
             share_of_core_reads = sum(CORE$rarC[, idx]) / sum(CORE$rarC),
             share_of_mixotroph_reads = sum(CORE$rarC[, idx]) / sum(CORE$rarC[, is_mix]))
})), "si_mixotroph_genera")
