# =============================================================================
#  Fig7_CommunityAssembly.R -- Fig. 7.
#    A  specificity-occupancy, whole community, low / high total-PAH stations
#    B  Levins niche breadth, 241 core OTUs, by genus-level trophic label
#    C  normalized stochasticity (NST), core community and its function groups
#
#  Run from anywhere inside the repository (slow: NST randomizations):
#    Rscript Code/Fig7_CommunityAssembly.R
#  Output: figures/Fig7.png, figures/Fig7.pdf
#          results/fig7a_specificity_occupancy.csv, results/fig7b_niche_breadth.csv,
#          results/fig7b_niche_tests.csv, results/fig7c_nst.csv
#
#  Trophic labels: the curated genus-level labels of the 241 core OTUs
#  (primary_trophic_mode in the core table) are the only ones used here. Panel A
#  is computed on the whole community and needs no labels; every specialist it
#  finds is a core OTU, so the specialists can be counted by the curated label.
#  Panels B and C describe the core community.
#
#  - Specificity-occupancy: occupancy = frequency within a station group;
#    specificity = the group's share of the OTU's mean relative abundance
#    (IndVal A component); specialist = both > 0.7. Computed once on the whole
#    community; specialists are then counted per function group.
#    Station groups (relative, lower vs higher total PAHs): stations are split at
#    the widest gap between consecutive ranked total PAH values, ignoring gaps
#    that would leave fewer than MIN_GROUP stations on one side; the cut is the
#    midpoint of that gap.
#  - Levins B = 1 / sum(p_i^2), p = an OTU's share in each station; groups
#    compared by Kruskal-Wallis and pairwise Wilcoxon tests (BH).
#  - NST: NST::tNST, Bray-Curtis, abundance-weighted, PF null model, rand = 100,
#    set.seed(123), all 29 stations as one group. NST > 0.5 = stochastic.
# =============================================================================

source(here::here("Code", "functions.R"), encoding = "UTF-8")
stopifnot(requireNamespace("NST", quietly = TRUE))
RES_DIR <- here::here("results")
dir.create(RES_DIR, showWarnings = FALSE)
write_res <- function(x, name) write.csv(x, file.path(RES_DIR, paste0(name, ".csv")), row.names = FALSE)

SUBSETS <- c("all", TROPHIC)
subcomm <- function(sub) {                      # core community, by curated label
  m <- if (sub == "all") CORE$rarC else CORE$rarC[, CORE$prim == sub, drop = FALSE]
  m[, colSums(m) > 0, drop = FALSE]
}

## ---- A. Specificity-occupancy ------------------------------------------------
MIN_GROUP <- 5L
pah_sorted <- sort(EN$sum_PAH)
gaps <- diff(pah_sorted)
gaps[-(MIN_GROUP:(N_STATIONS - MIN_GROUP))] <- NA      # group sizes below MIN_GROUP
N_LOW   <- which.max(gaps)
PAH_CUT <- mean(pah_sorted[c(N_LOW, N_LOW + 1L)])
GRP_LEV <- c("Lower PAH", "Higher PAH")
grp <- factor(ifelse(EN$sum_PAH > PAH_CUT, GRP_LEV[2], GRP_LEV[1]), levels = GRP_LEV)

rel     <- OTU_RARE / rowSums(OTU_RARE)
meanrel <- sapply(levels(grp), function(g) colMeans(rel[grp == g, , drop = FALSE]))
occ     <- sapply(levels(grp), function(g) colMeans(rel[grp == g, , drop = FALSE] > 0))
spc     <- meanrel / rowSums(meanrel)
so <- do.call(rbind, lapply(levels(grp), function(g)
  data.frame(otu = colnames(OTU_RARE), grp = factor(g, levels = levels(grp)),
             occupancy = occ[, g], specificity = spc[, g],
             func = core_trophic(colnames(OTU_RARE)))))
so <- so[so$occupancy > 0, ]
so$specialist <- so$occupancy > 0.7 & so$specificity > 0.7
# Specialists require > 0.7 occupancy, so all of them are core OTUs and carry a
# curated label; the counts below are therefore on the core labelling throughout.
stopifnot(!anyNA(so$func[so$specialist]))

so_sts <- do.call(rbind, lapply(SUBSETS, function(sub) {
  r <- if (sub == "all") so else so[!is.na(so$func) & so$func == sub, ]
  data.frame(subset = sub, n_otu = length(unique(r$otu)),
             n_core_otu = length(unique(r$otu[!is.na(r$func)])),
             spec_lower = sum(r$specialist & r$grp == GRP_LEV[1]),
             spec_higher = sum(r$specialist & r$grp == GRP_LEV[2]))
}))
so_sts$pah_cut <- PAH_CUT; so_sts$gap_low <- pah_sorted[N_LOW]; so_sts$gap_high <- pah_sorted[N_LOW + 1L]
so_sts$n_lower <- N_LOW; so_sts$n_higher <- N_STATIONS - N_LOW
write_res(so_sts, "fig7a_specificity_occupancy")

## ---- B. Levins niche breadth (core) ------------------------------------------
nd <- CORE$niche
kw <- kruskal.test(B ~ type, data = nd)
pw <- pairwise.wilcox.test(nd$B, nd$type, p.adjust.method = "BH")$p.value
pairs <- subset(as.data.frame(as.table(pw)), !is.na(Freq))
names(pairs) <- c("group2", "group1", "p_BH")
ni_sts <- do.call(rbind, lapply(TROPHIC, function(g) {
  b <- nd$B[nd$type == g]
  data.frame(type = g, n = length(b), B_median = median(b),
             B_q1 = quantile(b, 0.25, names = FALSE), B_q3 = quantile(b, 0.75, names = FALSE))
}))
write_res(ni_sts, "fig7b_niche_breadth")
write_res(rbind(data.frame(test = "Kruskal-Wallis", group1 = NA, group2 = NA,
                           statistic = unname(kw$statistic), p = kw$p.value),
                data.frame(test = "Wilcoxon (BH)", group1 = pairs$group1, group2 = pairs$group2,
                           statistic = NA, p = pairs$p_BH)), "fig7b_niche_tests")

## ---- C. NST (slow) ------------------------------------------------------------
mst <- do.call(rbind, lapply(SUBSETS, function(sub) {
  m <- subcomm(sub)
  message(sprintf("[tNST] %-12s %d OTUs", sub, ncol(m)))
  set.seed(123)
  tn <- NST::tNST(comm = m, group = data.frame(grp = rep("all", nrow(m)), row.names = rownames(m)),
                  dist.method = "bray", abundance.weighted = TRUE, rand = 100,
                  null.model = "PF", output.rand = FALSE, SES = FALSE, RC = FALSE, nworker = 1)
  ig <- tn$index.grp
  data.frame(subset = sub, nOTU = ncol(m), MST = ig$MST.i.bray[1],
             NST = ig$NST.i.bray[1], ST = ig$ST.i.bray[1])
}))
write_res(mst, "fig7c_nst")

## ---- Plot ----------------------------------------------------------------------
ACCENT  <- c(all = "#333333", autotroph = "#1261B5", heterotroph = "#6A2C91", mixotroph = "#FFA600")
GRP_COL <- setNames(c("#2166AC", "#B2182B"), GRP_LEV)
TITLE_COL <- "#333333"
NICE <- c(autotroph = "Autotrophs", heterotroph = "Heterotrophs", mixotroph = "Mixotrophs")
NICE_C <- c(all = "All core", NICE)
NICE_B <- c(all = "All core", NICE)
star <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))
fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p))
panel_theme <- theme_bw(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", color = TITLE_COL, size = 10.5),
        panel.grid.minor = element_blank(),
        axis.text = element_text(size = 8), axis.title = element_text(size = 9))

## A
s_all <- so_sts[so_sts$subset == "all", ]
pA <- ggplot() +
  annotate("rect", xmin = 0.7, xmax = 1.02, ymin = 0.7, ymax = 1.02,
           fill = "grey95", color = "grey45", linetype = "dashed", linewidth = 0.35) +
  geom_point(data = so[!so$specialist, ], aes(occupancy, specificity, color = grp), size = 0.5, alpha = 0.30) +
  geom_point(data = so[so$specialist, ], aes(occupancy, specificity, fill = grp),
             shape = 21, color = "#1a1a1a", stroke = 0.3, size = 1.9, alpha = 0.95) +
  scale_color_manual(values = GRP_COL, name = "Specialized to", drop = FALSE) +
  scale_fill_manual(values = GRP_COL, guide = "none") +
  annotate("text", x = 0.86, y = 0.685, label = "specialists", vjust = 1,
           size = 2.6, color = "grey35", fontface = "italic") +
  coord_cartesian(xlim = c(0, 1.02), ylim = c(0, 1.02), expand = FALSE) +
  labs(title = "A  Specificity-occupancy",
       x = "Occupancy (within-group frequency)", y = "Specificity (PAH-group fidelity)") +
  guides(color = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
  panel_theme +
  theme(legend.position = "bottom", legend.text = element_text(size = 8),
        plot.margin = margin(4, 8, 2, 4))

## B: significance brackets are drawn for every pair with BH p < 0.05
ni_plot <- rbind(transform(nd, type = "all"), nd)
ni_plot$type <- factor(ni_plot$type, levels = SUBSETS)
B_LABS <- setNames(
  paste0(NICE_B[SUBSETS], "\n", c(nrow(nd), ni_sts$n), " OTUs"),
  SUBSETS
)
ymax <- max(nd$B)
sig <- pairs[pairs$p_BH < 0.05, ]
brk <- if (nrow(sig)) data.frame(
  x1 = match(as.character(sig$group1), SUBSETS), x2 = match(as.character(sig$group2), SUBSETS),
  y = ymax * (1.04 + 0.07 * (seq_len(nrow(sig)) - 1)),
  lab = paste0("BH-adjusted p = ", fmt_p(sig$p_BH))) else NULL
pB <- ggplot(ni_plot, aes(type, B, fill = type)) +
  geom_violin(scale = "width", width = 0.85, alpha = 0.30, color = NA) +
  geom_boxplot(width = 0.16, outlier.shape = NA, alpha = 0.95, color = "grey20", linewidth = 0.35) +
  geom_jitter(aes(color = type), width = 0.12, size = 0.5, alpha = 0.40) +
  scale_x_discrete(labels = B_LABS) +
  scale_fill_manual(values = ACCENT, guide = "none") +
  scale_color_manual(values = ACCENT, guide = "none") +
  coord_cartesian(ylim = c(0, ymax * (1.16 + 0.07 * max(nrow(sig) - 1, 0))), expand = FALSE) +
  labs(title = "B  Niche breadth",
       x = NULL, y = expression("Levins niche breadth " * italic(B))) +
  panel_theme +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = 6.8, face = "bold", lineheight = 0.9),
        plot.margin = margin(4, 8, 2, 6))
if (!is.null(brk)) pB <- pB +
  geom_segment(data = brk, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = brk, aes(x = (x1 + x2) / 2, y = y + ymax * 0.04, label = lab),
            inherit.aes = FALSE, size = 2.5, vjust = 0)

## C
mst$subset <- factor(mst$subset, levels = SUBSETS)
C_LABS <- setNames(paste0(NICE_C[SUBSETS], "\n", mst$nOTU, " OTUs"), SUBSETS)
pC <- ggplot(mst, aes(subset, NST, fill = subset)) +
  annotate("rect", xmin = 0.4, xmax = 5.35, ymin = 0.5, ymax = 1.02, fill = "#B2182B", alpha = 0.05) +
  annotate("rect", xmin = 0.4, xmax = 5.35, ymin = -0.02, ymax = 0.5, fill = "#2166AC", alpha = 0.05) +
  geom_col(width = 0.50, color = "#1a1a1a", linewidth = 0.3, alpha = 0.92) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey25", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.3f", NST)), vjust = -0.6, size = 2.5,
            fontface = "bold", color = "grey15") +
  geom_text(aes(y = 0.03, label = sprintf("MST\n%.2f", MST)), vjust = 0, lineheight = 0.85,
            size = 2.1, color = "white") +
  annotate("text", x = 4.55, y = 0.545, label = "stochastic", hjust = 0, vjust = 0,
           size = 2.2, fontface = "italic", color = "#B2182B") +
  annotate("text", x = 4.55, y = 0.455, label = "deterministic", hjust = 0, vjust = 1,
           size = 2.2, fontface = "italic", color = "#2166AC") +
  scale_x_discrete(labels = C_LABS) +
  scale_fill_manual(values = ACCENT, guide = "none") +
  coord_cartesian(xlim = c(0.5, 5.35), ylim = c(0, 1.08), expand = FALSE) +
  labs(title = "C  Assembly stochasticity",
       x = NULL, y = "Normalized stochasticity ratio (NST)") +
  panel_theme +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = 6.8, face = "bold", lineheight = 0.9),
        plot.margin = margin(4, 8, 4, 6))

fig7 <- (pA | (pB / pC)) + plot_layout(widths = c(1.05, 1))
save_fig(fig7, "Fig7", width = 7.48, height = 5.2)
