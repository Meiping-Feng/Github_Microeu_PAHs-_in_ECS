# =============================================================================
#  functions.R -- shared engine for the ECS sediment microeukaryote / PAH study.
#
#  source() this file once; it reads the start data set in data/, checks it,
#  and builds every object the figure scripts use. Nothing is cached and no
#  intermediate file is read or written.
#
#  Start data (data/):
#    ENdata_MicroEU_ECS_fmp20261229.csv   29 stations x environment / PAHs
#    MicroEU_ECS_OTU_fmp0806.csv          7469 OTUs x 29 stations, raw read counts
#    TableS_OTU_metadata_functional.csv   per-OTU taxonomy and core flag
#    TableS_core_OTU241_functional.csv    the 241 core OTUs with their curated genus-level
#                                         trophic mode (the only trophic label in the data)
#
#  Objects created:
#    EN          environment table, rows in station order
#    TAXA        per-OTU metadata (the only taxonomy source)
#    OTU_RAW     stations x OTUs, raw counts
#    OTU_RARE    stations x OTUs, rarefied to the minimum depth (set.seed(123))
#    GENUS_RARE  OTU_RARE aggregated to genus (whole community)
#    CORE        core community: selection curve, rarefied core table, labels,
#                within-core trophic composition, dose-response tests, Levins B
#
#  Trophic labels are read from the core table, never assigned here:
#    primary_trophic_mode  curated at genus level for the 241 core OTUs. Scripts that
#                          need labels beyond the core (Fig. 6) extend them by genus
#                          themselves; no other trophic annotation exists in data/.
# =============================================================================

if (!requireNamespace("here", quietly = TRUE))
  stop("Package 'here' is required. Install it with install.packages('here').")
DATA_DIR <- here::here("data")
FIG_DIR  <- here::here("figures")
dir.create(FIG_DIR, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(vegan); library(ggplot2); library(patchwork); library(geosphere)
})

N_STATIONS <- 29L
TROPHIC    <- c("autotroph", "heterotroph", "mixotroph")
PAH_VARS   <- c("HMW", "sum_PAH")

save_fig <- function(plot, name, width, height) {
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), plot, width = width, height = height,
         device = grDevices::cairo_pdf)
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
  invisible(plot)
}

# ---- 1. Read and check the start data ---------------------------------------
read_data <- function(file)
  read.csv(file.path(DATA_DIR, file), check.names = FALSE, stringsAsFactors = FALSE,
           fileEncoding = "UTF-8-BOM", na.strings = "")

EN   <- read_data("ENdata_MicroEU_ECS_fmp20261229.csv")
otu  <- read_data("MicroEU_ECS_OTU_fmp0806.csv")
TAXA <- read_data("TableS_OTU_metadata_functional.csv")
core_tab <- read_data("TableS_core_OTU241_functional.csv")

stations <- setdiff(names(otu), "OTU ID")
stopifnot(
  nrow(EN) == N_STATIONS, identical(EN$Site, stations),
  !anyNA(otu[stations]), !anyDuplicated(otu[["OTU ID"]]),
  identical(sort(otu[["OTU ID"]]), sort(TAXA[["OTU ID"]])),
  all(core_tab$primary_trophic_mode %in% TROPHIC),
  setequal(core_tab[["OTU ID"]], TAXA[["OTU ID"]][TAXA$is_core]))
local({   # the core table must repeat the metadata exactly
  m <- TAXA[match(core_tab[["OTU ID"]], TAXA[["OTU ID"]]), ]
  shared <- setdiff(intersect(names(core_tab), names(m)),
                    c("occupancy", "mean_relabund", "site_reads"))
  same <- vapply(shared, function(v) identical(as.character(core_tab[[v]]),
                                               as.character(m[[v]])), logical(1))
  if (!all(same)) stop("core table and OTU metadata differ in: ", toString(shared[!same]))
})

OTU_RAW <- t(as.matrix(otu[stations]))
colnames(OTU_RAW) <- otu[["OTU ID"]]
OTU_RAW <- OTU_RAW[, colSums(OTU_RAW) > 0, drop = FALSE]
rm(otu, stations)

# ---- 2. Rarefaction and genus aggregation -----------------------------------
set.seed(123)
OTU_RARE <- vegan::rrarefy(round(OTU_RAW), min(rowSums(OTU_RAW)))
OTU_RARE <- OTU_RARE[, colSums(OTU_RARE) > 0, drop = FALSE]

taxon_of <- function(otu_ids, rank) TAXA[[rank]][match(otu_ids, TAXA[["OTU ID"]])]

# Curated trophic mode of a core OTU (NA for any OTU outside the core).
core_trophic <- function(otu_ids)
  core_tab$primary_trophic_mode[match(otu_ids, core_tab[["OTU ID"]])]

# The curated label of each annotated genus; the only genus-level trophic source.
TROPHIC_BY_GENUS <- local({
  g <- core_tab$genus
  stopifnot(!anyNA(g), g != "norank",
            all(tapply(core_tab$primary_trophic_mode, g, function(x) length(unique(x))) == 1L))
  tapply(core_tab$primary_trophic_mode, g, function(x) x[1])
})

# Sum OTU columns by genus; unclassified OTUs are pooled into one column.
agg_genus <- function(mat) {
  g <- taxon_of(colnames(mat), "genus")
  g[is.na(g) | g == "norank"] <- "g__unclassified"
  t(rowsum(t(mat), group = g))
}
GENUS_RARE <- agg_genus(OTU_RARE)

# ---- 3. Core selection (Shade & Stopnisek 2019) -----------------------------
# OTUs are ranked by occupancy (then mean relative abundance) on the unrarefied
# table and added one at a time; the explanatory value is the Pearson
# correlation between the Bray-Curtis matrix of the candidate set and that of
# the whole community. Cut-off = last OTU adding >= 2% of the maximum value.
select_core_bc <- function(counts, inc_frac = 0.02) {
  m <- counts[, colSums(counts) > 0, drop = FALSE]
  rel <- m / rowSums(m)
  occ <- colMeans(m > 0)
  mab <- colMeans(rel)
  relO <- rel[, order(-occ, -mab), drop = FALSE]

  bc_full <- as.numeric(vegan::vegdist(rel, "bray"))
  pr <- utils::combn(nrow(relO), 2L); i1 <- pr[1, ]; i2 <- pr[2, ]
  num <- den <- numeric(ncol(pr)); ev <- numeric(ncol(relO))
  for (k in seq_len(ncol(relO))) {            # incremental Bray-Curtis
    xi <- relO[i1, k]; xj <- relO[i2, k]
    num <- num + abs(xi - xj); den <- den + (xi + xj)
    ev[k] <- stats::cor(num / den, bc_full)
  }
  gain   <- c(ev[1], diff(ev))
  cutoff <- max(which(gain >= inc_frac * max(ev)))
  core_ids <- colnames(relO)[seq_len(cutoff)]
  list(cutoff = cutoff, ev_at_cutoff = ev[cutoff], core_ids = core_ids,
       curve = data.frame(rank = seq_along(ev), explanatory_value = ev),
       abundocc = data.frame(otu = colnames(rel), occupancy = occ, mean_relabund = mab,
                             is_core = colnames(rel) %in% core_ids, row.names = NULL))
}

# ---- 4. Core community --------------------------------------------------------
build_core <- function() {
  sel <- select_core_bc(OTU_RAW)
  ids <- TAXA[["OTU ID"]][TAXA$is_core]
  if (!setequal(sel$core_ids, ids))
    stop("core selection does not reproduce is_core in the OTU metadata")
  ids  <- intersect(ids, colnames(OTU_RARE))
  rarC <- OTU_RARE[, ids, drop = FALSE]
  prim <- core_trophic(ids)

  # within-core relative abundance of each trophic group
  comp <- sapply(TROPHIC, function(g) rowSums(rarC[, prim == g, drop = FALSE]) / rowSums(rarC))

  # dose-response: Spearman, BH across all group x PAH tests
  ds <- expand.grid(group = TROPHIC, pah = PAH_VARS, stringsAsFactors = FALSE)
  ds <- ds[order(match(ds$group, TROPHIC)), ]
  ct <- mapply(function(g, v) suppressWarnings(cor.test(comp[, g], EN[[v]], method = "spearman")),
               ds$group, ds$pah, SIMPLIFY = FALSE)
  ds$rho <- vapply(ct, function(x) unname(x$estimate), numeric(1))
  ds$p   <- vapply(ct, function(x) x$p.value, numeric(1))
  ds$p.adj <- p.adjust(ds$p, "BH")
  rownames(ds) <- NULL

  # Levins niche breadth per core OTU (p = the OTU's share in each station)
  p_mat <- sweep(rarC, 2, colSums(rarC), "/")
  niche <- data.frame(otu = ids, type = prim, B = 1 / colSums(p_mat^2),
                      occ_n = colSums(rarC > 0), row.names = NULL)

  list(selection = sel, otu = ids, rarC = rarC, prim = prim,
       genus = agg_genus(rarC), comp = comp, ds = ds, niche = niche)
}
CORE <- build_core()

# ---- 5. Ordination helpers -----------------------------------------------------
# Bray-Curtis PCoA of a stations x taxa table (all-zero stations/taxa removed).
pcoa_bray <- function(comm) {
  comm <- comm[rowSums(comm) > 0, colSums(comm) > 0, drop = FALSE]
  pc  <- cmdscale(vegdist(comm, "bray"), eig = TRUE, k = 2)
  eig <- pc$eig[pc$eig > 0]
  list(points = pc$points, var = round(eig[1:2] / sum(eig) * 100, 1),
       sites = rownames(comm), n_taxa = ncol(comm))
}

# Three classes of equal size by rank (low / mid / high).
bin3 <- function(x, labels = c("low", "mid", "high")) {
  factor(labels[cut(rank(x, ties.method = "first"), breaks = 3, labels = FALSE)],
         levels = labels)
}

message(sprintf("[engine] %d stations, %d OTUs rarefied to %d reads; core %d OTUs / %d genera",
                nrow(OTU_RARE), ncol(OTU_RARE), sum(OTU_RARE[1, ]),
                length(CORE$otu), ncol(CORE$genus)))
