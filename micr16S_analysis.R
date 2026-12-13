# =============================================================================
#  In vitro gut model - 16S rRNA amplicon analysis (R version)
#  Native inoculum (0 h) vs 24 h vs 48 h of cultivation
# =============================================================================
#
#  WHAT THIS SCRIPT DOES
#    Starts from the zOTU table, zOTU sequences and SINTAX taxonomy produced by the
#    command-line part of the pipeline (cutadapt + vsearch; see ../run_all.sh) and
#      1. removes off-target zOTUs (short non-16S PCR products),
#      2. alpha diversity : Chao1 (rarefied) + Friedman test + Dunn's post-hoc test
#                           with Bonferroni / Holm correction for multiple comparisons,
#      3. beta diversity  : Bray-Curtis, NMDS (vegan::metaMDS), ANOSIM with free and
#                           within-series permutations, distance of each sample to its native,
#      4. taxonomy        : genus composition and fold change vs native,
#      5. saves 5 figures (PNG + PDF), tables (TSV) and a text summary.
#    It is the R equivalent of 04_diversity_stats.py + 05_taxonomy.py.
#
#  HOW TO RUN
#    RStudio : Session > Set Working Directory > choose the 'analysis' folder,
#              open this file and click "Source".
#    Terminal: cd analysis
#              Rscript R/micr16S_analysis.R results/forward_V3 results_R/forward_V3
#    Packages: install.packages(c("vegan", "ggplot2"))
#
#  STUDY DESIGN (inferred from sample names - please confirm)
#    Series A : micr_0    (native)  micr_1.1  (24 h)  micr_2.1  (48 h)
#    Series 9 : micr_9.0  (native)  micr_9.1  (24 h)  micr_9.2  (48 h)
#    Series 10: micr_10.0 (native)  micr_10.1 (24 h)  micr_10.2 (48 h)
#    Time point = grouping factor; series = block (repeated-measures) factor.
# =============================================================================


# ---- 0. Setup ----------------------------------------------------------------
# Use UTF-8 so that special characters in labels (chi-square, en dash, arrows) render correctly
# when the script is run from a terminal whose locale is not UTF-8 (RStudio normally already is).
if (!isTRUE(l10n_info()$`UTF-8`)) invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
suppressPackageStartupMessages({
  library(vegan)    # ecology statistics: vegdist, metaMDS, anosim, estimateR, rrarefy
  library(ggplot2)  # figures
})

args        <- commandArgs(trailingOnly = TRUE)
DATASET_DIR <- if (length(args) >= 1) args[1] else "results/forward_V3"    # input folder
OUT_DIR     <- if (length(args) >= 2) args[2] else "results_R/forward_V3"  # output folder
LABEL       <- if (length(args) >= 3) args[3] else "Forward reads, V3 region (100 nt)"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

SEED     <- 42     # random seed -> reproducible rarefaction / permutations / NMDS
N_RAREFY <- 1000   # number of random rarefactions averaged for Chao1
PERMS    <- 9999   # ANOSIM permutations
PSEUDO   <- 0.01   # % pseudocount for fold changes

# Sample metadata
meta <- data.frame(
  sample = c("micr_0", "micr_1.1", "micr_2.1", "micr_9.0", "micr_9.1", "micr_9.2",
             "micr_10.0", "micr_10.1", "micr_10.2"),
  series = rep(c("Series A", "Series 9", "Series 10"), each = 3),
  time   = rep(c("Native (0 h)", "24 h", "48 h"), times = 3),
  stringsAsFactors = FALSE)
SERIES <- c("Series A", "Series 9", "Series 10")
TIMES  <- c("Native (0 h)", "24 h", "48 h")
meta$series <- factor(meta$series, levels = SERIES)
meta$time   <- factor(meta$time, levels = TIMES)
meta$id     <- sub("micr_", "", meta$sample)                   # short label, e.g. "9.1"
meta$tshort <- c("0 h", "24 h", "48 h")[as.integer(meta$time)]
rownames(meta) <- meta$sample

# Colours (validated colour-blind-safe categorical palette) and plot theme
COL   <- c("Native (0 h)" = "#2a78d6", "24 h" = "#eb6834", "48 h" = "#1baf7a")
SHAPE <- c("Series A" = 21, "Series 9" = 22, "Series 10" = 24)   # circle, square, triangle
CAT   <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
OTHER <- "#dcdbd5"
BLUES <- c("#f4f8fd", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"; GRID <- "#e1e0d9"; AXIS <- "#c3c2b7"

theme_lab <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
        axis.line        = element_line(colour = AXIS, linewidth = 0.4),
        axis.text        = element_text(colour = INK2),
        axis.title       = element_text(colour = INK2),
        plot.title       = element_text(face = "bold", colour = INK, size = 12),
        plot.subtitle    = element_text(colour = INK2, size = 9),
        plot.caption     = element_text(colour = MUTED, size = 7.5, hjust = 0),
        plot.title.position = "plot", plot.caption.position = "plot",
        legend.title = element_text(size = 9, colour = INK), legend.text = element_text(size = 9, colour = INK),
        plot.background = element_rect(fill = "white", colour = NA))

# Save a ggplot as PNG (300 dpi) and PDF. cairo_pdf is used when available so that
# symbols such as chi-square, arrows and triangles render correctly in the PDF.
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  dev <- if (capabilities("cairo")) cairo_pdf else "pdf"
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), p, width = w, height = h, device = dev, bg = "white")
}
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
log_lines <- character(0)
say <- function(...) { line <- paste0(...); cat(line, "\n"); log_lines <<- c(log_lines, line) }

# All orderings of a vector (used for the exact permutation tests)
all_perms <- function(v) {
  if (length(v) <= 1) return(matrix(v, nrow = 1))
  do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], all_perms(v[-i]))))
}


# ---- 1. Load data and remove off-target zOTUs ----------------------------------
otu <- as.matrix(read.delim(file.path(DATASET_DIR, "zotu_table.tsv"), row.names = 1, check.names = FALSE))
otu <- otu[, meta$sample]                                   # zOTUs x samples, fixed sample order

# zOTU sequences (FASTA) -> named character vector
fa   <- readLines(file.path(DATASET_DIR, "zotus.fa"))
hdr  <- grep("^>", fa)
seqs <- vapply(seq_along(hdr), function(i) {
  last <- if (i < length(hdr)) hdr[i + 1] - 1 else length(fa)
  paste(fa[(hdr[i] + 1):last], collapse = "")
}, character(1))
names(seqs) <- sub(";.*", "", sub("^>", "", fa[hdr]))

# Short non-specific products read through into the Nextera adapter or the opposite primer site.
# A real V3 or V4 sequence never contains these motifs, so such zOTUs are removed.
OFFTARGET <- paste("CTGTCTCTTATACACATCT", "AGATGTGTATAAGAGACAG",       # Nextera overhang
                   "GGATTAGATACCC", "GGGTATCTAATCC",                    # reverse-primer site
                   "CCTACGGG[ACGT]GGC[AT]GCAG", "CTGC[AT]GCC[ACGT]CCCGTAGG", sep = "|")  # 341F site
bad <- intersect(names(seqs)[grepl(OFFTARGET, seqs)], rownames(otu))
removed_pct <- 100 * sum(otu[bad, ]) / sum(otu)
otu  <- otu[setdiff(rownames(otu), bad), ]
otu  <- otu[rowSums(otu) > 0, ]
comm <- t(otu)                                              # vegan expects samples in rows

say("Dataset: ", LABEL, "  [R version]")
say(sprintf("Removed %d off-target zOTUs (%.2f%% of mapped reads)", length(bad), removed_pct))
say(sprintf("zOTUs: %d   samples: %d", ncol(comm), nrow(comm)))


# ---- 2. Alpha diversity: Chao1 + Friedman + Dunn --------------------------------
# Chao1 = observed zOTUs + F1(F1-1) / (2(F2+1)), where F1 / F2 = number of zOTUs seen once / twice
# (bias-corrected form). Richness depends on sequencing depth, so each sample is randomly subsampled
# ("rarefied") to the depth of the shallowest sample, N_RAREFY times, and Chao1 is averaged.
set.seed(SEED)
depth     <- min(rowSums(comm))
chao_runs <- replicate(N_RAREFY, estimateR(rrarefy(comm, depth))["S.chao1", ])   # samples x iterations
alpha <- data.frame(sample = meta$sample, series = meta$series, time = meta$time,
                    reads = rowSums(comm),
                    chao1_rarefied_mean = rowMeans(chao_runs),
                    chao1_rarefied_sd   = apply(chao_runs, 1, sd),
                    chao1_unrarefied    = estimateR(comm)["S.chao1", ])
write.table(alpha, file.path(OUT_DIR, "alpha_diversity_chao1.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say(sprintf("Rarefaction depth: %d reads (%d iterations averaged)", depth, N_RAREFY))

# 3 x 3 matrix: rows = series (blocks), columns = time points (groups)
chao_mat <- tapply(alpha$chao1_rarefied_mean, list(alpha$series, alpha$time), mean)

# Friedman test = non-parametric repeated-measures ANOVA on within-series ranks
fr <- friedman.test(chao_mat)

# Exact Friedman p-value: with only 3 series the chi-square approximation is rough, so we try every
# possible ordering of the time points within each series (6^3 = 216) and count how often the
# statistic is at least as large as observed.
friedman_chi2 <- function(r) {
  n <- nrow(r); k <- ncol(r)
  12 / (n * k * (k + 1)) * sum(colSums(r)^2) - 3 * n * (k + 1)
}
rk        <- t(apply(chao_mat, 1, rank))
row_perms <- lapply(seq_len(nrow(rk)), function(i) all_perms(rk[i, ]))
grid      <- expand.grid(lapply(row_perms, function(p) seq_len(nrow(p))))
null_chi2 <- apply(grid, 1, function(g)
  friedman_chi2(do.call(rbind, lapply(seq_along(g), function(i) row_perms[[i]][g[i], ]))))
fr_p_exact <- mean(null_chi2 >= friedman_chi2(rk) - 1e-9)

# Dunn's post-hoc test for Friedman: z-test on differences in mean ranks,
# p-values corrected for the 3 comparisons (Bonferroni = primary, Holm = alternative).
# Same procedure as GraphPad Prism "Friedman + Dunn's multiple comparisons".
dunn_friedman <- function(mat) {
  n  <- nrow(mat); k <- ncol(mat)
  mr <- colMeans(t(apply(mat, 1, rank)))          # mean within-series rank of each time point
  se <- sqrt(k * (k + 1) / (6 * n))               # standard error of a mean-rank difference
  pr <- combn(k, 2)
  res <- data.frame(group1 = colnames(mat)[pr[1, ]], group2 = colnames(mat)[pr[2, ]],
                    mean_rank1 = mr[pr[1, ]], mean_rank2 = mr[pr[2, ]])
  res$z            <- (res$mean_rank2 - res$mean_rank1) / se
  res$p_raw        <- 2 * pnorm(-abs(res$z))
  res$p_bonferroni <- p.adjust(res$p_raw, "bonferroni")
  res$p_holm       <- p.adjust(res$p_raw, "holm")
  res
}
dunn <- dunn_friedman(chao_mat)
write.table(dunn, file.path(OUT_DIR, "chao1_posthoc_dunn.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Sensitivity check: paired Wilcoxon signed-rank tests + Holm (with n = 3 the smallest p is 0.25)
wil <- do.call(rbind, lapply(list(c(1, 2), c(1, 3), c(2, 3)), function(ij) {
  w <- suppressWarnings(wilcox.test(chao_mat[, ij[1]], chao_mat[, ij[2]], paired = TRUE, exact = TRUE))
  data.frame(group1 = TIMES[ij[1]], group2 = TIMES[ij[2]], V = unname(w$statistic), p_raw = w$p.value)
}))
wil$p_holm <- p.adjust(wil$p_raw, "holm")

say("\n=== Chao1 (rarefied, mean of iterations) ===")
say(paste(capture.output(print(round(chao_mat, 1))), collapse = "\n"))
say(sprintf("Friedman test: chi2(%d) = %.3f, asymptotic p = %.4f, exact p = %.4f",
            fr$parameter, fr$statistic, fr$p.value, fr_p_exact))
say("Post-hoc: Dunn's test on Friedman mean ranks")
say(paste(capture.output(print(format(dunn, digits = 4), row.names = FALSE)), collapse = "\n"))
say("Sensitivity: paired Wilcoxon signed-rank (exact) + Holm")
say(paste(capture.output(print(format(wil, digits = 4), row.names = FALSE)), collapse = "\n"))


# ---- 3. Beta diversity: Bray-Curtis, ANOSIM, NMDS ---------------------------------
# Bray-Curtis dissimilarity on relative abundances (0 = identical, 1 = nothing shared)
rel     <- comm / rowSums(comm)
bc      <- vegdist(rel, method = "bray")
bc_rare <- vegdist(rrarefy(comm, depth), method = "bray")      # sensitivity: rarefied counts
bc_mat  <- as.matrix(bc)
write.table(round(bc_mat, 4), file.path(OUT_DIR, "bray_curtis_matrix.tsv"), sep = "\t", quote = FALSE)

# ANOSIM: R = (mean rank of between-group distances - mean rank of within-group distances) / (n(n-1)/4).
# R ~ 1 = samples much more similar within groups; R ~ 0 = no grouping.
set.seed(SEED)
an      <- anosim(bc, meta$time,   permutations = PERMS)        # time point, free permutations
an_rare <- anosim(bc_rare, meta$time, permutations = PERMS)     # same on rarefied data
an_ser  <- anosim(bc, meta$series, permutations = PERMS)        # series (donor/run) effect

# Paired design: shuffle time labels only WITHIN each series. All 3! x 3! x 3! = 216 relabelings are
# listed explicitly (the identity is left out because vegan adds the observed value itself).
blocks_idx  <- split(seq_len(nrow(meta)), meta$series)
block_perms <- lapply(blocks_idx, all_perms)
bgrid       <- expand.grid(lapply(block_perms, function(p) seq_len(nrow(p))))
perm_mat    <- t(apply(bgrid, 1, function(r) {
  idx <- seq_len(nrow(meta))
  for (b in seq_along(blocks_idx)) idx[blocks_idx[[b]]] <- block_perms[[b]][r[b], ]
  idx
}))
perm_mat <- perm_mat[!apply(perm_mat, 1, function(p) all(p == seq_len(nrow(meta)))), ]
an_str   <- anosim(bc, meta$time, permutations = perm_mat)

say("\n=== Beta diversity: Bray-Curtis on relative abundances ===")
say(sprintf("ANOSIM, time point (%d free permutations): R = %.3f, p = %.4f", PERMS, an$statistic, an$signif))
say(sprintf("ANOSIM, time point, permutations within series (exact, %d): R = %.3f, p = %.4f",
            nrow(perm_mat) + 1, an_str$statistic, an_str$signif))
say(sprintf("ANOSIM on rarefied counts: R = %.3f, p = %.4f", an_rare$statistic, an_rare$signif))
say(sprintf("ANOSIM, series: R = %.3f, p = %.4f", an_ser$statistic, an_ser$signif))

# How far each cultivated sample moved from its own native sample
pick <- function(ser, t) meta$sample[meta$series == ser & meta$time == t]
to_nat <- do.call(rbind, lapply(SERIES, function(ser) data.frame(
  series        = ser,
  native_vs_24h = bc_mat[pick(ser, TIMES[1]), pick(ser, TIMES[2])],
  native_vs_48h = bc_mat[pick(ser, TIMES[1]), pick(ser, TIMES[3])],
  h24_vs_48h    = bc_mat[pick(ser, TIMES[2]), pick(ser, TIMES[3])])))
natives        <- meta$sample[meta$time == TIMES[1]]
between_native <- combn(natives, 2, function(x) bc_mat[x[1], x[2]])
write.table(to_nat, file.path(OUT_DIR, "bray_curtis_to_native.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say("\nBray-Curtis dissimilarity within each series:")
say(paste(capture.output(print(format(to_nat, digits = 3), row.names = FALSE)), collapse = "\n"))
say(sprintf("Mean native->24 h = %.3f, native->48 h = %.3f; between native samples of different series = %.3f (%.3f-%.3f)",
            mean(to_nat$native_vs_24h), mean(to_nat$native_vs_48h), mean(between_native),
            min(between_native), max(between_native)))

# NMDS: 2-D map in which the rank order of distances matches the Bray-Curtis ranks as closely as possible.
# Stress < 0.1 = good, < 0.2 = usable. metaMDS tries many random starts and rotates to principal axes.
set.seed(SEED)
nmds <- metaMDS(bc, k = 2, trymax = 200, autotransform = FALSE, trace = 0)
pts  <- data.frame(meta, NMDS1 = scores(nmds, display = "sites")[, 1],
                   NMDS2 = scores(nmds, display = "sites")[, 2])
write.table(pts[, c("sample", "series", "time", "NMDS1", "NMDS2")], file.path(OUT_DIR, "nmds_coordinates.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
say(sprintf("NMDS stress = %.3f", nmds$stress))


# ---- 4. Taxonomy: genus composition and change vs native ---------------------------
# SINTAX output, column 4 = ranks whose bootstrap confidence passed 0.8, e.g. "d:Bacteria,p:Bacillota,..."
sx <- read.delim(file.path(DATASET_DIR, "sintax.tsv"), header = FALSE, quote = "", fill = TRUE,
                 col.names = c("query", "full", "strand", "assigned"), stringsAsFactors = FALSE)
RANKS <- c(d = "domain", p = "phylum", c = "class", o = "order", f = "family", g = "genus")
tax <- t(vapply(sx$assigned, function(a) {
  out <- setNames(rep("", 6), RANKS)
  if (!is.na(a) && nzchar(a)) for (x in strsplit(a, ",")[[1]]) {
    kv <- strsplit(x, ":", fixed = TRUE)[[1]]
    if (length(kv) == 2 && kv[1] %in% names(RANKS)) out[RANKS[[kv[1]]]] <- kv[2]
  }
  out
}, character(6), USE.NAMES = FALSE))
rownames(tax) <- sub(";.*", "", sx$query)
colnames(tax) <- unname(RANKS)
tax <- tax[rownames(otu), , drop = FALSE]

# Plot label = genus, or the lowest confidently assigned rank + "(unclassified)"
pretty_name <- function(x) trimws(gsub("_", " ", x))
lab <- apply(tax, 1, function(r) {
  if (nzchar(r[["genus"]])) return(pretty_name(r[["genus"]]))
  for (rk in c("family", "order", "class", "phylum")) if (nzchar(r[[rk]])) return(paste0(pretty_name(r[[rk]]), " (unclassified)"))
  "Unassigned"
})
ra     <- sweep(otu, 2, colSums(otu), "/") * 100            # % relative abundance, zOTUs x samples
genus  <- rowsum(ra, lab)                                    # sum zOTUs with the same genus label
phylum <- rowsum(ra, ifelse(nzchar(tax[, "phylum"]), pretty_name(tax[, "phylum"]), "Unassigned"))
write.table(round(genus[order(-rowMeans(genus)), ], 4), file.path(OUT_DIR, "genus_relative_abundance_percent.tsv"),
            sep = "\t", quote = FALSE)
write.table(round(phylum[order(-rowMeans(phylum)), ], 3), file.path(OUT_DIR, "phylum_relative_abundance_percent.tsv"),
            sep = "\t", quote = FALSE)

# log2 fold change 48 h (and 24 h) vs native within each series; > 1 means more than doubled
lfc <- function(t) sapply(SERIES, function(ser)
  log2((genus[, pick(ser, t)] + PSEUDO) / (genus[, pick(ser, TIMES[1])] + PSEUDO)))
lfc24 <- lfc(TIMES[2]); lfc48 <- lfc(TIMES[3])
change <- data.frame(genus = rownames(genus),
                     mean_lfc24 = rowMeans(lfc24), n_up24 = rowSums(lfc24 > 1), n_down24 = rowSums(lfc24 < -1),
                     mean_lfc48 = rowMeans(lfc48), n_up48 = rowSums(lfc48 > 1), n_down48 = rowSums(lfc48 < -1),
                     mean_ra_native = rowMeans(genus[, meta$sample[meta$time == TIMES[1]]]),
                     mean_ra_48h    = rowMeans(genus[, meta$sample[meta$time == TIMES[3]]]),
                     mean_ra_all    = rowMeans(genus))
change <- change[order(-change$mean_lfc48), ]
write.table(change, file.path(OUT_DIR, "genus_change_vs_native.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

common <- change[change$mean_ra_all >= 0.5, ]
say("\n=== Taxonomy (SINTAX, SILVA 138.2, confidence >= 0.8) ===")
say(sprintf("Reads classified to genus: %.1f%%", 100 * sum(otu[nzchar(tax[, "genus"]), ]) / sum(otu)))
say("Genera (mean >= 0.5%) >2-fold UP at 48 h in all 3 series: ",
    paste(common$genus[common$n_up48 == 3], collapse = ", "))
say("Genera (mean >= 0.5%) >2-fold DOWN at 48 h in all 3 series: ",
    paste(common$genus[common$n_down48 == 3], collapse = ", "))
writeLines(log_lines, file.path(OUT_DIR, "stats_summary.txt"))

# Key numbers in one small table (used to compare with the Python version)
key <- data.frame(stat = c("zotus", "friedman_chi2", "friedman_p", "friedman_p_exact", "anosim_time_R",
                           "anosim_time_p", "anosim_time_p_within_series", "anosim_series_R", "anosim_series_p",
                           "nmds_stress", "bc_native_24h_mean", "bc_native_48h_mean"),
                  value = c(ncol(comm), fr$statistic, fr$p.value, fr_p_exact, an$statistic, an$signif,
                            an_str$signif, an_ser$statistic, an_ser$signif, nmds$stress,
                            mean(to_nat$native_vs_24h), mean(to_nat$native_vs_48h)))
write.table(key, file.path(OUT_DIR, "key_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)


# ---- 5. Figures --------------------------------------------------------------------
shape_legend <- guide_legend(override.aes = list(fill = "white", colour = INK2, size = 3, stroke = 0.9))
fill_legend  <- guide_legend(override.aes = list(shape = 21, colour = "white", size = 3.5))

# Figure 1 - NMDS + ANOSIM ------------------------------------------------------------
# NMDS is rank-based; with 9 samples the most similar pairs can land on the same spot.
# Such points are drawn slightly apart (left = earlier, right = later time point).
dodge <- 0.035 * diff(range(pts$NMDS1))
pts$x <- pts$NMDS1; pts$y <- pts$NMDS2; pts$hj <- 0; dodged_pairs <- character(0)
for (pr in combn(nrow(pts), 2, simplify = FALSE)) {
  i <- pr[1]; j <- pr[2]
  if (sqrt((pts$NMDS1[i] - pts$NMDS1[j])^2 + (pts$NMDS2[i] - pts$NMDS2[j])^2) < dodge) {
    if (as.integer(pts$time[i]) > as.integer(pts$time[j])) { tmp <- i; i <- j; j <- tmp }
    pts$x[i] <- pts$x[i] - dodge; pts$x[j] <- pts$x[j] + dodge
    pts$hj[i] <- 1; dodged_pairs <- c(dodged_pairs, paste0(pts$id[i], "/", pts$id[j]))
  }
}
# trajectory arrows native -> 24 h -> 48 h, shortened so they stop at the markers
arr <- do.call(rbind, lapply(SERIES, function(ser) {
  p <- pts[pts$series == ser, ][order(pts$time[pts$series == ser]), ]
  data.frame(x = p$x[1:2], y = p$y[1:2], xend = p$x[2:3], yend = p$y[2:3])
}))
len <- sqrt((arr$xend - arr$x)^2 + (arr$yend - arr$y)^2)
arr <- arr[len > 3 * dodge, ]; len <- len[len > 3 * dodge]
sh  <- 0.045 * diff(range(pts$NMDS1))
arr <- transform(arr, x = x + (xend - x) * sh / len, y = y + (yend - y) * sh / len,
                 xend = xend - (xend - x) * sh / len, yend = yend - (yend - y) * sh / len)
cap1 <- paste0(LABEL, ". Arrows follow each series native → 24 h → 48 h. ANOSIM: ", format(PERMS, big.mark = ","),
               " permutations.",
               if (length(dodged_pairs)) paste0("\nSamples ", paste(dodged_pairs, collapse = ", "),
                                                " share one NMDS position per pair (most similar samples); ",
                                                "drawn side by side for visibility.") else "")
stat1 <- sprintf("ANOSIM (time point): R = %.2f, %s\nwithin-series permutations: %s\nANOSIM (series): R = %.2f, %s",
                 an$statistic, fmt_p(an$signif), fmt_p(an_str$signif), an_ser$statistic, fmt_p(an_ser$signif))
p1 <- ggplot(pts, aes(x, y)) +
  geom_segment(data = arr, aes(x = x, y = y, xend = xend, yend = yend), colour = AXIS, linewidth = 0.5,
               arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
  geom_point(aes(fill = time, shape = series), size = 4, colour = "white", stroke = 0.8) +
  geom_text(aes(label = id, hjust = hj), nudge_y = 0.035 * diff(range(pts$NMDS2)), size = 3, colour = INK2,
            data = transform(pts, x = x + ifelse(hj == 1, -1, 1) * 0.02 * diff(range(pts$NMDS1)))) +
  annotate("text", x = Inf, y = -Inf, hjust = 1.02, vjust = -0.3, label = stat1, size = 3.1, colour = INK,
           lineheight = 1.1) +
  scale_fill_manual(values = COL, name = "Time point", guide = fill_legend) +
  scale_shape_manual(values = SHAPE, name = "Series", guide = shape_legend) +
  scale_x_continuous(expand = expansion(mult = 0.12)) + scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(x = "NMDS1", y = "NMDS2", title = "Community composition: native vs. 24 h vs. 48 h",
       subtitle = sprintf("NMDS on Bray–Curtis dissimilarity (zOTU level) · stress = %.3f", nmds$stress),
       caption = cap1) +
  coord_cartesian(clip = "off") + theme_lab
save_fig(p1, "fig1_nmds_anosim", 7, 5.6)

# Figure 2 - Chao1 + Friedman + Dunn ------------------------------------------------------
a2 <- alpha; a2$xi <- as.integer(a2$time)
med <- data.frame(xi = 1:3, m = apply(chao_mat, 2, median))
yr  <- range(chao_mat); span <- diff(yr); step <- 0.13 * span; top <- yr[2] + 0.12 * span
br  <- dunn[order(abs(dunn$z)), ]
br$i <- match(br$group1, TIMES); br$j <- match(br$group2, TIMES); br$yb <- top + (seq_len(nrow(br)) - 1) * step
p2 <- ggplot(a2, aes(xi, chao1_rarefied_mean)) +
  geom_line(aes(group = series), colour = AXIS, linewidth = 0.6) +
  geom_segment(data = med, aes(x = xi - 0.18, xend = xi + 0.18, y = m, yend = m), inherit.aes = FALSE,
               colour = INK, linewidth = 1.1, lineend = "round") +
  geom_point(aes(fill = time, shape = series), size = 4, colour = "white", stroke = 0.8) +
  geom_text(data = a2[a2$time == TIMES[3], ], aes(x = 3.27, label = series), hjust = 0, size = 3, colour = INK2) +
  geom_segment(data = br, aes(x = i, xend = j, y = yb, yend = yb), inherit.aes = FALSE, colour = INK2, linewidth = 0.4) +
  geom_segment(data = br, aes(x = i, xend = i, y = yb, yend = yb - 0.025 * span), inherit.aes = FALSE, colour = INK2, linewidth = 0.4) +
  geom_segment(data = br, aes(x = j, xend = j, y = yb, yend = yb - 0.025 * span), inherit.aes = FALSE, colour = INK2, linewidth = 0.4) +
  geom_text(data = br, aes(x = (i + j) / 2, y = yb + 0.012 * span, label = sprintf("p = %.3f", p_bonferroni)),
            inherit.aes = FALSE, vjust = 0, size = 3, colour = INK) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_shape_manual(values = SHAPE, name = "Series", guide = shape_legend) +
  scale_x_continuous(breaks = 1:3, labels = TIMES, limits = c(0.55, 3.85)) +
  scale_y_continuous(limits = c(yr[1] - 0.25 * span, top + 3.1 * step)) +
  labs(x = NULL, y = sprintf("Chao1 richness estimate (rarefied to %s reads)", format(depth, big.mark = ",")),
       title = "Richness (Chao1) across cultivation time",
       subtitle = sprintf("Friedman χ²(2) = %.2f, asymptotic %s, exact %s", fr$statistic, fmt_p(fr$p.value),
                          fmt_p(fr_p_exact)),
       caption = paste0(LABEL, ". Lines join samples of one series; black bar = median.\n",
                        "Brackets: Dunn's post-hoc test, Bonferroni-adjusted p.")) +
  theme_lab + theme(panel.grid.major.x = element_blank(), legend.position = "none")
save_fig(p2, "fig2_chao1_friedman", 6, 5.6)

# Figure 3 - distance to own native sample -------------------------------------------------
d3 <- rbind(data.frame(series = to_nat$series, xi = 1, time = "24 h", d = to_nat$native_vs_24h),
            data.frame(series = to_nat$series, xi = 2, time = "48 h", d = to_nat$native_vs_48h))
d3$series <- factor(d3$series, levels = SERIES); d3$time <- factor(d3$time, levels = TIMES)
p3 <- ggplot(d3, aes(xi, d)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = min(between_native), ymax = max(between_native), fill = "#f0efec") +
  annotate("text", x = 2.45, y = mean(range(between_native)), label = "between-series\nnative samples",
           hjust = 0, size = 2.8, colour = MUTED, lineheight = 0.95) +
  geom_line(aes(group = series), colour = AXIS, linewidth = 0.6) +
  geom_point(aes(fill = time, shape = series), size = 4, colour = "white", stroke = 0.8) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_shape_manual(values = SHAPE, name = "Series", guide = shape_legend) +
  scale_x_continuous(breaks = 1:2, labels = c("Native → 24 h", "Native → 48 h"), limits = c(0.6, 3.1)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = "Bray–Curtis dissimilarity to own native sample", title = "Shift from the native community",
       subtitle = "0 = identical composition, 1 = no shared zOTUs") +
  theme_lab + theme(panel.grid.major.x = element_blank(), legend.position = "inside",
                    legend.position.inside = c(0.88, 0.86))
save_fig(p3, "fig3_bray_curtis_to_native", 5.6, 4.9)

# Figure 4 - genus composition (top 8 + Other) ---------------------------------------------
top8 <- names(sort(rowMeans(genus), decreasing = TRUE))[1:8]
comp <- rbind(genus[top8, ], Other = 100 - colSums(genus[top8, ]))
c4 <- data.frame(taxon = rep(rownames(comp), times = ncol(comp)), sample = rep(colnames(comp), each = nrow(comp)),
                 value = as.vector(comp))
c4 <- merge(c4, meta[, c("sample", "series", "time", "id", "tshort")], by = "sample")
other_lab <- sprintf("Other (%d taxa)", nrow(genus) - 8)
c4$taxon <- factor(ifelse(c4$taxon == "Other", other_lab, c4$taxon), levels = c(other_lab, rev(top8)))
c4$xlab  <- factor(paste0(c4$id, "\n", c4$tshort), levels = unique(paste0(meta$id, "\n", meta$tshort)))
p4 <- ggplot(c4, aes(xlab, value, fill = taxon)) +
  geom_col(width = 0.8, colour = "white", linewidth = 0.35) +    # stacking: first level (Other) on top
  facet_grid(. ~ series, scales = "free_x", space = "free_x", switch = "x") +
  scale_fill_manual(values = c(setNames(OTHER, other_lab), setNames(CAT, top8)), name = "Genus") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 100.01)) +
  labs(x = NULL, y = "Relative abundance (%)", title = "Genus-level composition: native vs. 24 h vs. 48 h",
       subtitle = "Top 8 genera by mean relative abundance · SINTAX, SILVA 138.2, confidence ≥ 0.8",
       caption = paste0(LABEL, ". Legend order matches stacking order (top to bottom). ",
                        "'(unclassified)' = genus not assigned with confidence.")) +
  theme_lab + theme(panel.grid.major.x = element_blank(), strip.placement = "outside",
                    strip.text = element_text(face = "bold", colour = INK, size = 9.5), panel.spacing = unit(6, "mm"))
save_fig(p4, "fig4_genus_composition", 9, 5.4)

# Figure 5 - heatmap of the 25 most abundant genera, sorted by change native -> 48 h ---------
top25 <- names(sort(rowMeans(genus), decreasing = TRUE))[1:25]
ord   <- change$genus[change$genus %in% top25]                   # already sorted by mean_lfc48
h5 <- data.frame(genus = rep(top25, times = ncol(genus)), sample = rep(colnames(genus), each = 25),
                 value = as.vector(genus[top25, ]))
h5 <- merge(h5, meta[, c("sample", "series", "id", "tshort")], by = "sample")
h5$genus <- factor(h5$genus, levels = rev(ord))
h5$col   <- factor(paste0(h5$id, "\n", h5$tshort), levels = unique(paste0(meta$id, "\n", meta$tshort)))
vmax  <- max(50, max(h5$value))
ramp  <- colorRamp(BLUES[-1])
cellc <- function(v) { t <- (log10(pmax(v, 0.01)) + 2) / (log10(vmax) + 2); ramp(pmin(pmax(t, 0), 1)) / 255 }
lum   <- function(rgb) { c <- ifelse(rgb <= 0.03928, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4); 0.2126 * c[, 1] + 0.7152 * c[, 2] + 0.0722 * c[, 3] }
L     <- ifelse(h5$value >= 0.01, lum(cellc(h5$value)), 0.93)
h5$ink   <- ifelse(1.05 / (L + 0.05) > (L + 0.05) / 0.0535, "white", INK)   # white or black, whichever contrasts more
h5$txt   <- ifelse(h5$value >= 0.1, sprintf("%.1f", h5$value), ifelse(h5$value > 0, "<0.1", "0"))
h5$fillv <- ifelse(h5$value >= 0.01, h5$value, NA)
# change column (drawn as an extra facet)
cg <- change[match(ord, change$genus), ]
cg$txt <- with(cg, paste0(ifelse(mean_lfc48 > 1, "▲ ", ifelse(mean_lfc48 < -1, "▼ ", "– ")),
                          ifelse(mean_lfc48 >= 0, sprintf("×%.1f", 2^mean_lfc48), sprintf("÷%.1f", 2^-mean_lfc48)),
                          "  ", ifelse(mean_lfc48 > 0, paste0(n_up48, "/3 up"), paste0(n_down48, "/3 down"))))
cg$strong <- abs(cg$mean_lfc48) > 1
c5 <- data.frame(genus = factor(cg$genus, levels = rev(ord)), txt = cg$txt, strong = cg$strong,
                 series = "48 h vs native", col = factor(" ", levels = " "))
h5$series <- factor(h5$series, levels = c(SERIES, "48 h vs native"))
c5$series <- factor(c5$series, levels = c(SERIES, "48 h vs native"))
p5 <- ggplot(h5, aes(col, genus)) +
  geom_tile(aes(fill = fillv), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = txt, colour = ink), size = 2.4) +
  geom_text(data = c5, aes(x = col, y = genus, label = txt, colour = ifelse(strong, INK, MUTED)),
            inherit.aes = FALSE, hjust = 0, nudge_x = -0.45, size = 2.7) +
  geom_blank(data = data.frame(col = factor("  "), genus = factor(ord[1], levels = rev(ord)),
                               series = factor("48 h vs native", levels = c(SERIES, "48 h vs native"))),
             aes(x = col, y = genus), inherit.aes = FALSE) +                 # widens the change column
  facet_grid(. ~ series, scales = "free_x", space = "free_x") +
  scale_colour_identity() +
  scale_fill_gradientn(colours = BLUES[-1], transform = "log10", limits = c(0.01, vmax), na.value = BLUES[1],
                       breaks = c(0.01, 0.1, 1, 10), labels = c("0.01", "0.1", "1", "10"),
                       name = "Relative abundance (%), log scale; numbers in cells = %") +
  scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "Top 25 genera, sorted from most enriched to most depleted after 48 h",
       caption = paste0(LABEL, ". SINTAX, SILVA 138.2, confidence ≥ 0.8. Fold change uses a 0.01 % pseudocount; ",
                        "'up/down' counts series with > 2-fold change. Descriptive only (n = 3).")) +
  guides(fill = guide_colourbar(theme = theme(legend.key.width = unit(8, "cm"), legend.key.height = unit(3, "mm"),
                                               legend.title.position = "bottom"))) +
  coord_cartesian(clip = "off") +
  theme_lab + theme(panel.grid.major = element_blank(), axis.line = element_blank(),
                    strip.text = element_text(face = "bold", colour = INK, size = 9.5),
                    axis.text.y = element_text(size = 8.5, colour = INK2), axis.text.x.top = element_text(size = 8),
                    legend.position = "bottom", legend.title = element_text(size = 8.5, colour = INK2),

                    panel.spacing = unit(4, "mm"))
save_fig(p5, "fig5_genus_heatmap", 9.6, 9.6)

cat("\nDone. Outputs written to", normalizePath(OUT_DIR), "\n")
