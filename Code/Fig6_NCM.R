# =============================================================================
#  Fig6_NCM.R -- Sloan neutral community model (Sloan et al. 2006; Burns et al.
#  2016) for the whole 18S community and its ecological function groups.
#
#  Run from anywhere inside the repository:  Rscript Code/Fig6_NCM.R
#  Output: figures/Fig6.{pdf,png}, results/fig6_ncm.csv
#
#  - Community: rarefied OTU table OTU_RARE from functions.R.
#  - Groups: autotrophs / heterotrophs / mixotrophs. Labels are the curated
#    genus-level labels of the 241 core OTUs (TROPHIC_BY_GENUS in functions.R),
#    applied to every OTU of an annotated genus; OTUs from genera without a
#    curated label are not fitted. The coverage of that extension (OTUs and read
#    share) is written to results/fig6_ncm.csv and reported in the Methods.
#  - Occurrence frequency ~ mean relative abundance; migration rate m fitted by
#    nlsLM; each OTU is Above / Neutral / Below the 95% Wilson band.
#  - Reading of the figure: the core OTUs are its point; each panel shows the
#    share of core OTUs inside the neutral band. The contrast with the share
#    of all OTUs inside the band is not drawn on the panels; it is reported
#    in results/fig6_ncm.csv and in the text.
# =============================================================================

source(here::here("Code", "functions.R"), encoding = "UTF-8")
stopifnot(requireNamespace("minpack.lm", quietly = TRUE),
          requireNamespace("Hmisc", quietly = TRUE))
dir.create(here::here("results"), showWarnings = FALSE)

SUBSETS <- c("all", TROPHIC)

## ---- Genus-level labels extended to the whole community ----------------------
# Every OTU of an annotated genus inherits that genus' curated label; OTUs of
# genera that carry no curated label stay NA and take no part in panels B-D.
otu_group <- unname(TROPHIC_BY_GENUS[taxon_of(colnames(OTU_RARE), "genus")])
COVERAGE <- local({
  reads <- colSums(OTU_RARE)
  data.frame(n_genus = length(TROPHIC_BY_GENUS),
             n_otu = sum(!is.na(otu_group)),
             pct_otu = 100 * mean(!is.na(otu_group)),
             pct_reads = 100 * sum(reads[!is.na(otu_group)]) / sum(reads))
})
message(sprintf("[Fig6] genus labels cover %d genera, %d OTUs (%.1f%%), %.1f%% of reads",
                COVERAGE$n_genus, COVERAGE$n_otu, COVERAGE$pct_otu, COVERAGE$pct_reads))

subcomm <- function(sub) {
  m <- if (sub == "all") OTU_RARE
       else OTU_RARE[, which(otu_group == sub), drop = FALSE]
  m[, colSums(m) > 0, drop = FALSE]
}

## ---- Sloan neutral model fit -----------------------------------------------
sncm_fit <- function(spp) {
  N <- mean(rowSums(spp))
  p <- colMeans(spp) / N
  freq <- colMeans(spp > 0)
  d <- 1 / N
  m.fit <- minpack.lm::nlsLM(
    freq ~ pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE),
    start = list(m = 0.1))
  m <- stats::coef(m.fit)[["m"]]
  pred <- pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE)
  band <- function(pr) Hmisc::binconf(pr * nrow(spp), nrow(spp), alpha = 0.05,
                                      method = "wilson", return.df = TRUE)
  ci <- band(pred)
  pg <- 10^seq(log10(min(p)), log10(max(p)), length.out = 200)
  pr.g <- pbeta(d, N * m * pg, N * m * (1 - pg), lower.tail = FALSE)
  ci.g <- band(pr.g)
  list(stats = data.frame(R2 = 1 - sum((freq - pred)^2) / sum((freq - mean(freq))^2),
                          m = m, Nm = N * m, richness = length(p), N = round(N)),
       df = data.frame(otu = names(p), p = p, freq = freq,
                       part = ifelse(freq < ci$Lower, "Below",
                              ifelse(freq > ci$Upper, "Above", "Neutral"))),
       curve = data.frame(p = pg, pred = pr.g, lo = ci.g$Lower, up = ci.g$Upper))
}

## ---- Fit ---------------------------------------------------------------------
pts <- list(); crv <- list(); sts <- list()
for (sub in SUBSETS) {
  fit <- sncm_fit(subcomm(sub))
  d <- fit$df; d$is_core <- d$otu %in% CORE$otu; d$subset <- sub
  pts[[sub]] <- d
  crv[[sub]] <- transform(fit$curve, subset = sub)
  sts[[sub]] <- data.frame(subset = sub, fit$stats,
                           n_above = sum(d$part == "Above"),
                           n_neutral = sum(d$part == "Neutral"),
                           n_below = sum(d$part == "Below"),
                           pct_neutral = 100 * mean(d$part == "Neutral"),
                           n_core = sum(d$is_core),
                           n_core_neutral = sum(d$is_core & d$part == "Neutral"))
}
pts <- do.call(rbind, pts); crv <- do.call(rbind, crv); sts <- do.call(rbind, sts)
sts$pct_core_neutral <- 100 * sts$n_core_neutral / sts$n_core
sts <- cbind(sts, COVERAGE[rep(1L, nrow(sts)), ], row.names = NULL)
rownames(sts) <- sts$subset
write.csv(sts, here::here("results", "fig6_ncm.csv"), row.names = FALSE)

## ---- Plot (2 x 2) ------------------------------------------------------------
pts$lp <- log10(pts$p); crv$lp <- log10(crv$p)
pts$part <- factor(pts$part, levels = c("Above", "Neutral", "Below"))

TAGS <- c(all = "A", autotroph = "B", heterotroph = "C", mixotroph = "D")
NICE <- c(all = "Whole community", autotroph = "Autotrophs",
          heterotroph = "Heterotrophs", mixotroph = "Mixotrophs")
TITLE_COL <- "#333333"
PART_COL <- c(Above = "#C0392B", Neutral = "#8A8A8A", Below = "#2166AC")
PART_LAB <- c(Above = "Above prediction", Neutral = "Neutral (fits model)",
              Below = "Below prediction")
XLIM <- range(pts$lp) + c(-0.25, 0.25); YLIM <- c(-0.03, 1.05)

CORE_LEG <- factor(c("Core OTU", "Other OTU"), levels = c("Core OTU", "Other OTU"))

build_panel <- function(sub, show_x, show_y) {
  d <- pts[pts$subset == sub, ]; c0 <- crv[crv$subset == sub, ]
  s <- sts[sub, ]
  subtxt <- parse(text = sprintf(
    "italic(R)^2 == '%.2f' * '     ' ~ italic(N)[m] == '%.0f'", s$R2, s$Nm))
  core_leg <- data.frame(lp = NA_real_, freq = NA_real_, core_lab = CORE_LEG)
  g <- ggplot() +
    geom_ribbon(data = c0, aes(lp, ymin = lo, ymax = up), fill = "#DBDBDB", alpha = 0.85) +
    geom_line(data = c0, aes(lp, pred), color = "black", linewidth = 0.55) +
    geom_point(data = d[!d$is_core, ], aes(lp, freq, color = part), size = 0.55, alpha = 0.45) +
    geom_point(data = d[d$is_core, ], aes(lp, freq, fill = part), shape = 21, color = "#1a1a1a",
               stroke = 0.3, size = 1.8, alpha = 0.95) +
    geom_point(data = core_leg, aes(lp, freq, size = core_lab), shape = 21,
               fill = "grey55", color = "#1a1a1a", stroke = 0.3) +
    scale_color_manual(values = PART_COL, labels = PART_LAB, name = NULL, drop = FALSE) +
    scale_fill_manual(values = PART_COL, guide = "none") +
    scale_size_manual(values = c(`Core OTU` = 1.8, `Other OTU` = 0.55), name = NULL) +
    annotate("label", x = XLIM[2], y = 0.02, hjust = 1, vjust = 0,
             label = sprintf("%d core OTUs\n%.0f%% in band", s$n_core, s$pct_core_neutral),
             size = 2.5, color = "grey25", fill = "white",
             label.padding = unit(0.16, "lines"), alpha = 0.85) +
    coord_cartesian(xlim = XLIM, ylim = YLIM, expand = FALSE) +
    labs(title = sprintf("%s  %s", TAGS[sub], NICE[sub]), subtitle = subtxt,
         x = if (show_x) expression(log[10] ~ "(mean relative abundance)") else NULL,
         y = if (show_y) "Occurrence frequency" else NULL) +
    guides(color = guide_legend(override.aes = list(size = 2.6, alpha = 1)),
           size = guide_legend(override.aes = list(alpha = 1))) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold", color = TITLE_COL, size = 11),
          plot.subtitle = element_text(size = 7.8, color = TITLE_COL),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = 0.25, color = "grey92"),
          axis.text = element_text(size = 8), axis.title = element_text(size = 9),
          legend.position = "bottom", legend.text = element_text(size = 8.4),
          plot.margin = margin(4, 6, 2, 4))
  if (!show_x) g <- g + theme(axis.text.x = element_text(color = "grey45"))
  if (!show_y) g <- g + theme(axis.text.y = element_text(color = "grey45"))
  g
}
panels <- lapply(seq_along(SUBSETS), function(i)
  build_panel(SUBSETS[i], show_x = i %in% c(3, 4), show_y = i %in% c(1, 3)))
fig6 <- wrap_plots(panels, ncol = 2) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_fig(fig6, "Fig6", width = 7.4, height = 6.9)
