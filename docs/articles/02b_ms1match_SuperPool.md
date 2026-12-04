# 2b. MS1Match workflow: SuperPool (MS1 + MS2)

## Overview

This tutorial walks through the full **MS1Match** workflow on the
**SuperPool** dataset, a pooled sample of MSMLS standards, measured with
MS1 and MS2. It follows the same steps as vignette 2a on a larger
compound set. It covers:

1.  Peak picking with `xcms` (feature table + `MsExperiment` object);
    see vignette *1. Preprocessing raw files with xcms*
2.  Building per-feature consensus MS2 spectra
3.  Importing the reference library and preparing adduct/neutral-loss
    tables
4.  Running the MS1Match pipeline: direct library match → Phase 1 and
    Phase 2 annotation → ISF (in-source fragment) annotation → joined
    tier assignment
5.  Summarizing annotation tiers (table + plot)
6.  Exporting results (CSV, figures)

Package objects that take a long time to (re)compute (peak picking, MS2
consensus building) are loaded from cached `.rds` files for time
efficiency. The corresponding “from scratch” code is kept, so it can be
re-run on a new dataset by pointing `files_dir` at the raw files.

``` r

library(xcms)
library(MsExperiment)
library(BiocParallel)
library(S4Vectors)
library(Spectra)
library(MsBackendMgf)
library(dplyr)
library(MS1Match)
```

## 1. Peak picking with xcms

[`runxcmsFT()`](https://ruibings.github.io/MS1Match_Rpackage/reference/runxcmsFT.md)
is a wrapper around the standard `xcms` workflow. It takes raw file
paths plus the three standard `xcms` parameter objects (`CentWaveParam`,
`PeakDensityParam`, `ObiwarpParam`) and returns a list with the aligned
feature table (`ft`) and the underlying `MsExperiment` object (`x_exp`).

``` r

# Not run by default
# Requires access to the raw .mzML/.mzXML files.

cwp <- CentWaveParam(
  peakwidth          = c(5, 30),
  ppm                = 5,
  snthresh           = 10,
  mzdiff             = 0.001,
  prefilter          = c(3, 1000),
  noise              = 500,
  verboseBetaColumns = TRUE
)

pdp <- PeakDensityParam(
  sampleGroups = c(rep("3ul", 4), rep("3ul_ms2", 4)),
  bw           = 5,
  minFraction  = 0.5,
  binSize      = 0.01
)

obi <- ObiwarpParam(binSize = 0.5)

out <- runxcmsFT(
  files_dir    = system.file(
    "extdata", "mixture_pool", "MS1_MS2",
    package = "MS1Match"
  ),
  sample_name  = c("3ul_1", "3ul_2", "3ul_3", "3ul_4",
                    "3ul_ms2_1", "3ul_ms2_2", "3ul_ms2_3", "3ul_ms2_4"),
  sample_group = c(rep("3ul", 4), rep("3ul_ms2", 4)),
  cwp          = cwp,
  pdp          = pdp,
  obi          = obi,
  BPPARAM      = SnowParam(workers = 4)
)

# saveRDS(out, "SuperPool_MS1MS2_result.rds")
```

For this tutorial we load a precomputed run without access to the raw
files, then apply a retention-time window (60–1200 s) to drop features
outside the analytically useful range.

``` r

out <- readRDS(system.file("extdata", "RDS_files", "SuperPool", "SuperPool_MS1MS2_result.rds", package = "MS1Match"))
pool_FT <- out$ft
x_exp   <- out$result$x_exp

pool_FT_sub <- pool_FT %>% filter(rtmed >= 60 & rtmed <= 1200)

head(pool_FT_sub)
```

    ##   feature_name     mzmed     mzmin     mzmax    rtmed  rtmin    rtmax npeaks
    ## 1       FT0324 128.01916 128.01905 128.01941 60.13449 50.568 60.55100      8
    ## 2       FT0144 110.00864 110.00859 110.00879 60.17269 51.175 60.51436      6
    ## 3       FT0194 115.96401 115.96395 115.96404 60.17599 60.093 60.50846      3
    ## 4       FT0599 151.03519 151.03505 151.03892 60.17599 51.175 62.51200      7
    ## 5       FT0083  99.51217  99.51207  99.51225 60.25239 50.568 60.51436      7
    ## 6       FT0149 111.00992 111.00983 111.01004 60.25239 51.175 60.51436      5
    ##   3ul 3ul_ms2      peakidx ms_level
    ## 1   4       4 36, 4784....        1
    ## 2   4       2 62, 4808....        1
    ## 3   3       0 4768, 91....        1
    ## 4   4       3 38, 4786....        1
    ## 5   4       3 31, 4779....        1
    ## 6   4       1 24, 4781....        1
    ##   IROA_hm351_SuperPool_3ul_MS_GE1_01_55491.d.mzXML
    ## 1                                         8971.625
    ## 2                                        49787.684
    ## 3                                         3260.027
    ## 4                                         7413.975
    ## 5                                         6402.141
    ## 6                                         7094.429
    ##   IROA_hm351_SuperPool_3ul_MS_GE1_01_55493.d.mzXML
    ## 1                                         9597.613
    ## 2                                        52244.931
    ## 3                                         3699.297
    ## 4                                         8257.155
    ## 5                                         6277.326
    ## 6                                         8046.126
    ##   IROA_hm351_SuperPool_3ul_MS_GE1_01_55495.d.mzXML
    ## 1                                        10753.941
    ## 2                                        62503.791
    ## 3                                         3305.708
    ## 4                                         9526.005
    ## 5                                         6163.766
    ## 6                                         8978.829
    ##   IROA_hm351_SuperPool_3ul_MS_GE1_01_55497.d.mzXML
    ## 1                                        12014.144
    ## 2                                        68238.259
    ## 3                                         3853.268
    ## 4                                        10324.279
    ## 5                                         6023.707
    ## 6                                         9743.923
    ##   IROA_hm351_SuperPool_3ul_MSMS_GE1_01_55492.d.mzXML
    ## 1                                          15741.421
    ## 2                                          18752.154
    ## 3                                           5948.822
    ## 4                                           3601.019
    ## 5                                           5482.303
    ## 6                                           5206.957
    ##   IROA_hm351_SuperPool_3ul_MSMS_GE1_01_55494.d.mzXML
    ## 1                                           16583.45
    ## 2                                           59905.95
    ## 3                                                 NA
    ## 4                                           57185.07
    ## 5                                           12705.35
    ## 6                                                 NA
    ##   IROA_hm351_SuperPool_3ul_MSMS_GE1_01_55496.d.mzXML
    ## 1                                           20442.96
    ## 2                                           69471.85
    ## 3                                                 NA
    ## 4                                           12579.69
    ## 5                                           12034.95
    ## 6                                                 NA
    ##   IROA_hm351_SuperPool_3ul_MSMS_GE1_01_55498.d.mzXML intensity_median
    ## 1                                           21963.29        13877.783
    ## 2                                           80047.29        61204.870
    ## 3                                                 NA         3699.297
    ## 4                                           13001.93         9925.142
    ## 5                                           13486.37         6339.733
    ## 6                                           12769.64         8512.477
    ##   intensity_mean
    ## 1      14508.555
    ## 2      57618.988
    ## 3       4013.424
    ## 4      15236.140
    ## 5       8571.989
    ## 6       8639.984

## 2. MS2 processing

Building per-feature consensus MS2 spectra is a three-step process:
extract candidate MS2 scans for each feature
([`get_ms2_peaks()`](https://ruibings.github.io/MS1Match_Rpackage/reference/get_ms2_peaks.md),
a wrapper around
[`xcms::chromPeakSpectra()`](https://rdrr.io/pkg/xcms/man/chromPeakSpectra.html)),
collapse repeated scans of the same feature into one consensus spectrum
([`combineSpectra()`](https://rdrr.io/pkg/Spectra/man/combineSpectra.html)),
then convert the result into the named list format the annotator expects
([`read_ms2_consensus()`](https://ruibings.github.io/MS1Match_Rpackage/reference/read_ms2_consensus.md)).

``` r

# Not run by default — requires the raw MSMS files and the XcmsExperiment
# object from the previous step.

# Step 2a — extract MS2 peaks with feature_name assignment
ms2_peaks <- get_ms2_peaks(x_exp, expand_rt = 10, expand_mz = 0.02)

# Step 2b — build one consensus spectrum per feature
ms2_consensus <- combineSpectra(
  ms2_peaks,
  FUN          = combinePeaksData,
  ppm          = 20,
  peaks        = "intersect",
  minProp      = 0.50,
  intensityFun = median,
  mzFun        = median,
  f            = factor(ms2_peaks$feature_name)
)

# saveRDS(ms2_consensus, "ms2_consensus_SuperPool.rds")
```

In this tutorial we just load the cached result.

``` r

ms2_consensus <- readRDS(system.file("extdata", "RDS_files", "SuperPool", "ms2_consensus_SuperPool.rds", package = "MS1Match"))
ms2_list <- read_ms2_consensus(ms2_consensus, feature_table = pool_FT_sub)
```

## 3. Reference library and lookup tables

Alongside the MS2 list we load two tables — an adduct table (covering up
to 4M multimers) and a neutral-loss table — plus the in-house CBIO
library, restricted to compounds targeted in this pool.

``` r

# ── Adduct / neutral loss tables  ────────────────────────────────
adduct_table <- read.csv(
  system.file("extdata", "Adducts", "adducts_with_4M.csv", package = "MS1Match")
)

neutral_loss_table <- read.csv(
  system.file("extdata", "Neutral loss", "neutral loss database.csv", package = "MS1Match"),
  check.names = TRUE
)

# ── In-house library, restricted to compounds targeted in this pool ──
CBIO_library <- import_msp(
  file_path = system.file(
    "extdata", "CBIO", "CBIO_Standards.msp",
    package = "MS1Match"
  ),
  ionPolarity   = "pos",
  spectrum_type = "MS1",
  filter        = list(field = "Comments", pattern = "MSMLS"),
  dedup_by      = "name_only"
)
```

    ## [parser] Parsed:          1811
    ## [parser] Filtered:        1309
    ## [parser] Pre-dedup total: 502
    ## [parser] Duplicates:      6
    ## [parser] Building result: 496 compounds...
    ## [parser] Done.

``` r

length(CBIO_library)
```

    ## [1] 400

``` r

CBIO_target <- read.csv(system.file(
  "extdata", "mixture_pool", "Pool_traget_list", "Pool_traget_list.csv",
  package = "MS1Match"
))

CBIO_library_target <- CBIO_library[
  which(sapply(CBIO_library, function(x) x$Name) %in% CBIO_target$CNAME_CBIO)
]
```

## 4. MS1Match Pipeline: library match and annotation

This is the core MS1Match pipeline, run in four steps:

1.  **[`createDirectLibMatch()`](https://ruibings.github.io/MS1Match_Rpackage/reference/createDirectLibMatch.md) +
    [`libAnnotate()`](https://ruibings.github.io/MS1Match_Rpackage/reference/libAnnotate.md)**
    — match features against the library reference within a
    retention-time and ppm window, scored with cosine similarity and
    mirror plots.
2.  **[`createPeakAnnotationFromLibraryMatch()`](https://ruibings.github.io/MS1Match_Rpackage/reference/createPeakAnnotationFromLibraryMatch.md) +
    [`annotateLibMatch()`](https://ruibings.github.io/MS1Match_Rpackage/reference/annotateLibMatch.md)**
    — annotate features from the library matches, resolving adducts and
    neutral losses to assign Phase 1 tiers (Tier 1a–Tier 2), with an
    optional Phase 2 expansion for lower-confidence, \[M+H\]⁺-relative
    matches. `cutoff_MH` applies for all tiers.
3.  **[`createPeakAnnotationISF()`](https://ruibings.github.io/MS1Match_Rpackage/reference/createPeakAnnotationISF.md) +
    `annotateISF()`** — attribute in-source fragments to their confirmed
    parent (Tier 1a anchor) using the MS2 consensus spectra, within
    `ppm_isf`/`rt_isf_threshold` tolerances.
4.  **[`join_annotation_results()`](https://ruibings.github.io/MS1Match_Rpackage/reference/join_annotation_results.md)**
    — merge everything into one tier-resolved, cross-compound-aware
    annotation table.

``` r

DirectLibMatch_MS1_pool_obj <- createDirectLibMatch(
  FT = pool_FT_sub,
  compounds_list = CBIO_library_target,
  rt_thr_compound = 120,
  rt_thr_coelution = 5,
  ppm = 10,
  ms_level = "MS1",
  polarity = "pos"
)

direct_match_pool_MS1_obj <- libAnnotate(
  DirectLibMatch_MS1_pool_obj,
  compute_cosine = TRUE,
  ppm = 20,
  BPPARAM = SerialParam()
)

# Accessing MS1 Matching Results
direct_match_pool_res_MS1 <- results(direct_match_pool_MS1_obj)

# ──  Create annotation object ───────────────────────────────────────────────
PeakAnnotation_obj_MS1 <- createPeakAnnotationFromLibraryMatch(
  library_matches    = direct_match_pool_res_MS1,
  adducts_df         = adduct_table,
  neutral_loss_table = neutral_loss_table,
  FT                 = pool_FT_sub,
  polarity           = "positive",
  ppm                = 30
)

# ──  Run lib-match annotation (Phase 1 + optional Phase 2 expansion) ────────
pool_annotate_res_ms1 <- annotateLibMatch(
  PeakAnnotation_obj_MS1,
  cutoff_MH = TRUE
)

# ── Create ISF annotation object ──────────────────────────────────────────
PeakAnnotation_ISF_obj <- createPeakAnnotationISF(
  phase1_result    = pool_annotate_res_ms1,
  ms2_list         = ms2_list,
  FT               = pool_FT_sub,
  ppm_isf          = 10,
  rt_isf_threshold = 30.0
)

# ── Run ISF / MS2 fragment annotation ─────────────────────────────────────
isf_result <- annotateISF(PeakAnnotation_ISF_obj)

# ──  Join: resolves tiers───────
anno_result <- join_annotation_results(
  FT              = pool_FT_sub,
  direct_lib_list = direct_match_pool_res_MS1,
  lib_anno_list   = pool_annotate_res_ms1,
  isf_result      = isf_result,
  include_phase2  = TRUE
)
```

Vignette 3 starts from an `anno_result` like this one. The package ships
a copy as `extdata/RDS_files/SuperPool/anno_result_SuperPool.rds`; for
your own data, save it:

``` r

saveRDS(anno_result, "anno_result_SuperPool.rds")
```

## 5. Exporting the annotation tables

All tables from
[`join_annotation_results()`](https://ruibings.github.io/MS1Match_Rpackage/reference/join_annotation_results.md)
are exported to a single folder.

``` r

export_dir <- paste0("anno_export_SuperPool_MS1MS2_", format(Sys.Date(), "%Y%m%d"))
dir.create(export_dir, showWarnings = FALSE)

# Full: all features (with annotation or not), all FT columns + annotation columns
exportFeatureTable(anno_result$export_full_table,
                   file.path(export_dir, "anno_full_table_SuperPool_MS1MS2.csv"), na = "")

# Reduced: all features (with annotation or not), only ID (name/mz/rt) + annotation columns
write.csv(anno_result$export_reduced_table,
          file.path(export_dir, "anno_reduced_table_SuperPool_MS1MS2.csv"),
          na = "", row.names = FALSE)

# Reduced anno: reduced table, annotated features only (Compound_name not NA)
write.csv(anno_result$export_reduced_anno_table,
          file.path(export_dir, "anno_reduced_anno_table_SuperPool_MS1MS2.csv"),
          na = "", row.names = FALSE)

# Summary: one row per feature x compound x Lib_group
write.csv(anno_result$export_feature_compound_summary,
          file.path(export_dir, "anno_feature_compound_summary_SuperPool_MS1MS2.csv"),
          na = "", row.names = FALSE)

# Match: annotation evidence before FT join
write.csv(anno_result$export_match_table,
          file.path(export_dir, "anno_match_table_SuperPool_MS1MS2.csv"),
          na = "", row.names = FALSE)
```

## 6. Tier distribution: plot and per-compound tables

This section builds the summary figure: a stacked bar chart of
annotation tiers, split into Phase 1 (blue, direct annotation) and Phase
2 (green, expanded annotation), with per-tier percentages of all feature
assignments. Tier 2 (unexplained features) is further split into
below/above `[M+H]+`(in-source fragments vs. higher adducts/multimers).

``` r

library(ggplot2)
library(RColorBrewer)

# ── Input ─────────────────────────────────────────────────────────────────────
dat_all <- anno_result$export_feature_compound_summary %>% data.frame()

dat_all$cutoff_to_MH[dat_all$reference_tier != "Tier2_Unexplained"] <- NA_character_

# ── plot_tier ─────────────────────────────────────────────────────────────────
is_tier2 <- !is.na(dat_all$reference_tier) &
            dat_all$reference_tier == "Tier2_Unexplained"
dat_all$plot_tier <- dat_all$reference_tier
dat_all$plot_tier[is_tier2] <- paste0("Tier2_", dat_all$cutoff_to_MH[is_tier2])

# ── Phase split ───────────────────────────────────────────────────────────────
dat_p1 <- dat_all[!is.na(dat_all$annotation_phase) &
                    dat_all$annotation_phase == "Phase1", ]
dat_p2 <- dat_all[!is.na(dat_all$annotation_phase) &
                    grepl("Phase2", dat_all$annotation_phase), ]

# ── Colour palettes ───────────────────────────────────────────────────────────
.p1_blues <- RColorBrewer::brewer.pal(9, "Blues")
.greens   <- RColorBrewer::brewer.pal(9, "Greens")

tier_colors <- c(
  "Tier1a_AnnoMatch"       = .p1_blues[9],
  "Tier1b_Isotope"         = .p1_blues[7],
  "Tier1c_MS2Fragment"     = .p1_blues[5],
  "Tier1d_NeutralLoss"     = .p1_blues[3],
  "Tier2_below_MH"         = "#FCC66D",
  "Tier2_above_MH"         = "#EF9F27",
  "Tier1a_exp_AnnoMatch"   = .greens[8],
  "Tier1b_exp_Isotope"     = .greens[6],
  "Tier1c_MS2Fragment_exp" = .greens[4],
  "Tier1d_exp_NeutralLoss" = .greens[2]
)

tier_labels <- c(
  "Tier1a_AnnoMatch"       = "Tier1a       annotation",
  "Tier1b_Isotope"         = "Tier1b       isotope",
  "Tier1c_MS2Fragment"     = "Tier1c       MS2 fragment",
  "Tier1d_NeutralLoss"     = "Tier1d       neutral loss",
  "Tier2_below_MH"         = "Tier2        below [M+H]+",
  "Tier2_above_MH"         = "Tier2        above [M+H]+",
  "Tier1a_exp_AnnoMatch"   = "Tier1a(exp)  annotation",
  "Tier1b_exp_Isotope"     = "Tier1b(exp)  isotope",
  "Tier1c_MS2Fragment_exp" = "Tier1c(exp)  MS2 fragment",
  "Tier1d_exp_NeutralLoss" = "Tier1d(exp)  neutral loss"
)

p1_stack <- c("Tier1a_AnnoMatch", "Tier1b_Isotope",
              "Tier1c_MS2Fragment", "Tier1d_NeutralLoss",
              "Tier2_below_MH",     "Tier2_above_MH")

p2_stack <- c("Tier1a_exp_AnnoMatch", "Tier1b_exp_Isotope",
              "Tier1c_MS2Fragment_exp", "Tier1d_exp_NeutralLoss")

p1_xlevels <- c("Tier1a_AnnoMatch", "Tier1b_Isotope",
                "Tier1c_MS2Fragment", "Tier1d_NeutralLoss", "Tier2")
p2_xlevels <- c("Tier1a_exp_AnnoMatch", "Tier1b_exp_Isotope",
                "Tier1c_MS2Fragment_exp", "Tier1d_exp_NeutralLoss")

all_xlevels <- c(p1_xlevels, p2_xlevels)

all_xlabels <- c(
  "Tier1a_AnnoMatch"       = "Tier1a\nannotation",
  "Tier1b_Isotope"         = "Tier1b\nisotope",
  "Tier1c_MS2Fragment"     = "Tier1c\nMS2 frag",
  "Tier1d_NeutralLoss"     = "Tier1d\nneutral loss",
  "Tier2"                  = "Tier2\nunexpl.",
  "Tier1a_exp_AnnoMatch"   = "Tier1a(exp)\nannotation",
  "Tier1b_exp_Isotope"     = "Tier1b(exp)\nisotope",
  "Tier1c_MS2Fragment_exp" = "Tier1c(exp)\nMS2 frag",
  "Tier1d_exp_NeutralLoss" = "Tier1d(exp)\nneutral loss"
)

# ── Helper: build summary df ──────────────────────────────────────────────────
build_summary <- function(dat, stack_levels, x_levels) {
  dat$plot_tier <- factor(dat$plot_tier, levels = stack_levels)
  x_pos_chr <- as.character(dat$plot_tier)
  x_pos_chr[grepl("^Tier2", x_pos_chr)] <- "Tier2"
  dat$x_pos <- factor(x_pos_chr, levels = x_levels)
  overall <- as.data.frame(
    table(x_pos = dat$x_pos, plot_tier = dat$plot_tier),
    stringsAsFactors = FALSE
  )
  overall$x_pos     <- factor(overall$x_pos,     levels = all_xlevels)
  overall$plot_tier <- factor(overall$plot_tier, levels = names(tier_colors))
  overall
}

n_grand    <- nrow(dat_all)
overall_p1 <- build_summary(dat_p1, p1_stack, p1_xlevels)
overall_p2 <- build_summary(dat_p2, p2_stack, p2_xlevels)
overall    <- rbind(overall_p1, overall_p2)
overall$pct <- overall$Freq / n_grand * 100

active_tiers   <- intersect(names(tier_colors),
                            as.character(unique(overall$plot_tier[overall$Freq > 0])))
active_xlevels <- intersect(all_xlevels,
                            as.character(unique(overall$x_pos[overall$Freq > 0])))

overall <- overall[overall$Freq > 0, ]
overall$plot_tier <- factor(overall$plot_tier, levels = active_tiers)
overall$x_pos     <- factor(overall$x_pos,     levels = active_xlevels)

totals       <- aggregate(pct ~ x_pos, data = overall, FUN = sum)
totals$x_pos <- factor(totals$x_pos, levels = active_xlevels)

active_p1_x        <- intersect(p1_xlevels, active_xlevels)
active_p2_x        <- intersect(p2_xlevels, active_xlevels)
n_p1_active        <- length(active_p1_x)
n_p2_active        <- length(active_p2_x)
phase_split_active <- n_p1_active + 0.5
p2_xmid_active     <- if (n_p2_active > 0) phase_split_active + n_p2_active / 2 else NA_real_

# ── plot ──────────────────────────────────────────────────────────────────────
p <- ggplot(overall, aes(x = x_pos, y = pct, fill = plot_tier)) +
  annotate("rect",
           xmin = 0.5, xmax = phase_split_active,
           ymin = -Inf, ymax = Inf,
           fill = "#F0F4FA", alpha = 0.5) +
  {if (n_p2_active > 0)
    annotate("rect",
             xmin = phase_split_active,
             xmax = phase_split_active + n_p2_active,
             ymin = -Inf, ymax = Inf,
             fill = "#F0FAF4", alpha = 0.5)} +
  {if (n_p2_active > 0)
    annotate("segment",
             x = phase_split_active, xend = phase_split_active,
             y = 0, yend = Inf,
             linetype = "dashed", colour = "grey60", linewidth = 0.4)} +
  annotate("text", x = (n_p1_active + 1) / 2, y = Inf,
           label = "Phase 1",
           vjust = 2, size = 3.5, colour = "grey40", fontface = "bold") +
  {if (n_p2_active > 0 && !is.na(p2_xmid_active))
    annotate("text", x = p2_xmid_active, y = Inf,
             label = "Phase 2",
             vjust = 2, size = 3.5, colour = "grey40", fontface = "bold")} +
  geom_col(width = 0.6) +
  geom_text(data = totals[totals$pct > 0, ],
            aes(x = x_pos, y = pct, label = sprintf("%.1f%%", pct), fill = NULL),
            vjust = -0.4, size = 3.0, colour = "grey30") +
  scale_fill_manual(values = tier_colors[active_tiers],
                    labels = tier_labels[active_tiers],
                    name   = NULL) +
  scale_x_discrete(labels = all_xlabels[active_xlevels]) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)),
                     labels = function(x) paste0(x, "%")) +
  coord_cartesian(clip = "off") +
  labs(
    title = "Annotation tier distribution — Phase 1 & Phase 2",
    x     = NULL,
    y     = "% of all feature assignments (Phase 1 + Phase 2)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position    = "right",
    legend.key.size    = unit(0.4, "cm"),
    legend.text        = element_text(size = 8.5),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(size = 7),
    plot.title         = element_text(size = 12, face = "bold"),
    plot.margin        = margin(t = 15, r = 10, b = 5, l = 5)
  )

print(p)
```

![](02b_ms1match_SuperPool_files/figure-html/tier-distribution-plot-1.png)

``` r

# ── Phase 1 per-compound summary ──────────────────────────────────────
tier_cols_p1 <- c("Tier1a_AnnoMatch", "Tier1b_Isotope",
                  "Tier1c_MS2Fragment", "Tier1d_NeutralLoss",
                  "Tier2_below_MH",     "Tier2_above_MH")

per_cpd <- do.call(rbind, lapply(
  split(dat_p1, dat_p1$Compound_name),
  function(df) {
    n_total <- nrow(df)
    counts  <- table(factor(df$plot_tier, levels = tier_cols_p1))
    data.frame(
      Compound_name   = df$Compound_name[1],
      n_total         = n_total,
      n_Tier1a        = as.integer(counts["Tier1a_AnnoMatch"]),
      n_Tier1b        = as.integer(counts["Tier1b_Isotope"]),
      n_Tier1c_MS2    = as.integer(counts["Tier1c_MS2Fragment"]),
      n_Tier1d        = as.integer(counts["Tier1d_NeutralLoss"]),
      n_Tier2_below   = as.integer(counts["Tier2_below_MH"]),
      n_Tier2_above   = as.integer(counts["Tier2_above_MH"]),
      pct_Tier1a      = round(counts["Tier1a_AnnoMatch"] / n_total * 100, 1),
      pct_Tier1b      = round(counts["Tier1b_Isotope"]     / n_total * 100, 1),
      pct_Tier1c_MS2  = round(counts["Tier1c_MS2Fragment"] / n_total * 100, 1),
      pct_Tier1d      = round(counts["Tier1d_NeutralLoss"] / n_total * 100, 1),
      pct_Tier2_below = round(counts["Tier2_below_MH"]     / n_total * 100, 1),
      pct_Tier2_above = round(counts["Tier2_above_MH"]     / n_total * 100, 1),
      stringsAsFactors = FALSE, row.names = NULL
    )
  }
))

# ── Phase 2 per-compound summary ──────────────────────────────────────
tier_cols_p2 <- c("Tier1a_exp_AnnoMatch", "Tier1b_exp_Isotope",
                  "Tier1c_MS2Fragment_exp", "Tier1d_exp_NeutralLoss")

per_cpd_p2 <- do.call(rbind, lapply(
  split(dat_p2, dat_p2$Compound_name),
  function(df) {
    n_total <- nrow(df)
    counts  <- table(factor(df$plot_tier, levels = tier_cols_p2))
    data.frame(
      Compound_name      = df$Compound_name[1],
      n_total            = n_total,
      n_Tier1a_exp       = as.integer(counts["Tier1a_exp_AnnoMatch"]),
      n_Tier1b_exp       = as.integer(counts["Tier1b_exp_Isotope"]),
      n_Tier1c_MS2_exp   = as.integer(counts["Tier1c_MS2Fragment_exp"]),
      n_Tier1d_exp       = as.integer(counts["Tier1d_exp_NeutralLoss"]),
      pct_Tier1a_exp     = round(counts["Tier1a_exp_AnnoMatch"] / n_total * 100, 1),
      pct_Tier1b_exp     = round(counts["Tier1b_exp_Isotope"]     / n_total * 100, 1),
      pct_Tier1c_MS2_exp = round(counts["Tier1c_MS2Fragment_exp"] / n_total * 100, 1),
      pct_Tier1d_exp     = round(counts["Tier1d_exp_NeutralLoss"] / n_total * 100, 1),
      stringsAsFactors = FALSE, row.names = NULL
    )
  }
))

per_cpd    <- per_cpd[order(per_cpd$n_total,       decreasing = TRUE), ]
per_cpd_p2 <- per_cpd_p2[order(per_cpd_p2$n_total, decreasing = TRUE), ]
rownames(per_cpd)    <- NULL
rownames(per_cpd_p2) <- NULL

cat("\n── Phase 1 per-compound summary ──\n")
```

    ## 
    ## ── Phase 1 per-compound summary ──

``` r

print(per_cpd,    row.names = FALSE)
```

    ##                                                           Compound_name n_total
    ##                                                            Glycocholate      19
    ##                                                            Dethiobiotin      18
    ##                                                               Melatonin      16
    ##                                                N-Acetyl-L-phenylalanine      15
    ##                                                            Azelaic acid      14
    ##                                             Deoxycorticosterone acetate      13
    ##                                                  N-Acetyl-D-Tryptophane      13
    ##                                            Omega-hydroxydodecanoic acid      13
    ##                                                      Selenomethionine_2      13
    ##                                                               Cortisone      12
    ##                                                       L-Tryptophanamide      12
    ##                                                               Lipoamide      12
    ##                                                  N-Acetyl-DL-Methionine      12
    ##                                                      N-Acetyl-L-Leucine      12
    ##                                                      N-Methyltryptamine      12
    ##                                                             Adipic acid      11
    ##                                                                  Biotin      11
    ##                                                   10-Hydroxydecanoate_2      10
    ##                                                              L-Anserine      10
    ##                                                      Selenomethionine_1      10
    ##                                                            Suberic acid      10
    ##                                                                Cortisol       9
    ##                                                            D-Tryptophan       9
    ##                                                              L-Arginine       9
    ##                                                            L-Histidinol       9
    ##                                                            L-Kynurenine       9
    ##                                                Rac-glycerol 1-myristate       9
    ##                                                   2-MethylGlutaric acid       8
    ##                                           Alpha-D-Galactose 1-phosphate       8
    ##                                                               Carnosine       8
    ##                                                            L-Tryptophan       8
    ##                                                  N-Acetyl-D-Mannosamine       8
    ##                                                   N-Amidino-L-Aspartate       8
    ##                                                N(Pi)-methyl-L-Histidine       8
    ##                                        N6-(Delta-2-isopentenyl)-Adenine       8
    ##                                                  Thiamine monophosphate       8
    ##                                                              Tryptamine       8
    ##                                             2-Quinoline-carboxylic acid       7
    ##                                                       3-Methylhistamine       7
    ##                                                     Alpha-amino-adipate       7
    ##                                             Alpha-D-Glucose-1-phosphate       7
    ##                                                   D-Mannose 6-phosphate       7
    ##                                                    D-Pantothenic acid_2       7
    ##                                                      Indole-3-acetamide       7
    ##                                                             L-Histidine       7
    ##                                                 Mono-methyl-Glutarate_2       7
    ##                                                N-Acetyl-D-Galactosamine       7
    ##                                                       N-Acetylserotonin       7
    ##                 1-Methyl-6;7-dihydroxy-1;2;3;4-tetrahydroisoquinoline_2       6
    ##                                         3,4-Dihydroxy-L-phenylalanine_2       6
    ##                                                 5'-Methylthio-adenosine       6
    ##                                                     Cortisol 21-acetate       6
    ##                                                       D-(+)-Glucosamine       6
    ##                                                           Deoxycytidine       6
    ##                                                               Hippurate       6
    ##                                                        Indole-3-acetate       6
    ##                                                      Indole-3-ethanol_1       6
    ##                                                 Methyl Indole-3-acetate       6
    ##                                                 N-Alpha-acetyl-L-Lysine       6
    ##                            N(E),N(E),N(E)-Trimethyllysine hydrochloride       6
    ##                                                          Phosphocholine       6
    ##                                                            Pyridoxamine       6
    ##                                                       1-Naphthylamine_2       5
    ##                                         3-Amino-4-hydroxybenzoic acid_2       5
    ##                                                   3,5-Diiodo-L-Tyrosine       5
    ##                                                    4-Guanidinobutanoate       5
    ##                                                                Caffeate       5
    ##                                            Cytidine 5'-diphosphocholine       5
    ##                                                     D-(+)-Galactosamine       5
    ##                                                 D-Glucosamine-6-sulfate       5
    ##                                                           D-Mannosamine       5
    ##                                                              D-Sorbitol       5
    ##                                                   Dimethylbenzimidazole       5
    ##                                                              Galactitol       5
    ##                                                              Homoserine       5
    ##                                                        L-Allo-Threonine       5
    ##                                                        Lauroylcarnitine       5
    ##                                                     N-Acetylneuraminate       5
    ##                                                      N-Acetylputrescine       5
    ##                                                    N-Methyl-L-Glutamate       5
    ##                                                         Rosmarinic acid       5
    ##                                        S-(5'-Adenosyl)-L-Homocysteine_2       5
    ##                                                                 Sucrose       5
    ##                                                      Taurolitho cholate       5
    ##                                                          Theophylline_1       5
    ##                                                                Thiamine       5
    ##                                                  Thiamine pyrophosphate       5
    ##                                                              Tyramine_2       5
    ##                              Uridine 5'-Diphospho-N-acetylgalactosamine       5
    ##                                Uridine 5'-Diphospho-N-acetylglucosamine       5
    ##                                                       1-Methyladenosine       4
    ##                                         3-Amino-4-hydroxybenzoic acid_1       4
    ##                                             3-Hydroxy-3-methylglutarate       4
    ##                                                  3-Hydroxy-anthranilate       4
    ##                                                     3-Methyl-2-oxindole       4
    ##                                                  4-Acetamidobutanoate_2       4
    ##                                                      4-Aminobutanoate_2       4
    ##                                                             Adenosine_2       4
    ##                                                                     CMP       4
    ##                                                                Creatine       4
    ##                                                                Cytidine       4
    ##                                                         D-(+)-Trehalose       4
    ##                                                          Deoxycarnitine       4
    ##                                                     DL-5-hydroxy-Lysine       4
    ##                                              Formyl-L-Methionyl Peptide       4
    ##                                                    Glycerol 2-phosphate       4
    ##                                                               Inosine_2       4
    ##                                                           L-Aspartate_2       4
    ##                                                L-Methionine sulfoximine       4
    ##                                                             L-Threonine       4
    ##                                                               Melibiose       4
    ##                                             N-Acetyl-DL-Glutamic acid_2       4
    ##                                                      N-Acetyl-L-Alanine       4
    ##                                                N-Acetyl-L-Aspartic acid       4
    ##                                             N-Alpha-acetyl-L-Asparagine       4
    ##                                                N-Methyl-D-Aspartic acid       4
    ##                                                                     NAD       4
    ##                                                       O-Acetyl-L-Serine       4
    ##                                                              Palatinose       4
    ##                                                          Paraxanthine_1       4
    ##                                                            Riboflavin_2       4
    ##                                        S-(5'-Adenosyl)-L-Homocysteine_1       4
    ##                                             SN-glycero-3-phosphocholine       4
    ##                                                 SN-glycerol 3-phosphate       4
    ##                                                           Sphinganine_1       4
    ##                                                           Sphinganine_2       4
    ##                                                Thiopurine S-methylether       4
    ##                 1-Methyl-6;7-dihydroxy-1;2;3;4-tetrahydroisoquinoline_1       3
    ##                                                       1-Naphthylamine_1       3
    ##                                                   1-Oleoyl-rac-glycerol       3
    ##                              1;2-Didecanoyl-SN-glycero-3-phosphocholine       3
    ##                                            2-Hydroxyphenylacetic acid_1       3
    ##                                                     2'-Deoxyadenosine_2       3
    ##                                                     2'-Deoxyadenosine_3       3
    ##                                                     2'-Deoxyadenosine_4       3
    ##                                       2'-Deoxycytidine 5'-monophosphate       3
    ##                                      2'-Deoxyguanosine 5'-monophosphate       3
    ##                                          2';4'-Dihydroxy-acetophenone_1       3
    ##                                         3-Amino-5-hydroxybenzoic acid_1       3
    ##                                         3-Amino-5-hydroxybenzoic acid_2       3
    ##                                                  3-Hydroxy-Kynurenine_2       3
    ##                                                    3-Methoxy-tyramine_1       3
    ##                                                    3-Methoxy-tyramine_2       3
    ##                                                      3-Nitro-L-Tyrosine       3
    ##                                                                  3'-CMP       3
    ##                                                       4-Aminobenzoate_2       3
    ##                                   4-Hydroxy-2-quinoline carboxylic acid       3
    ##                                                     4-Hydroxy-L-Proline       3
    ##                                               4-Imidazole-acetic acid_3       3
    ##                                                   5-Aminolevulinic acid       3
    ##                                                     5-Aminopentanoate_1       3
    ##                                                5-Hydroxy-indole-acetate       3
    ##                                                5-Hydroxy-L-Tryptophan_2       3
    ##                                                       5-Oxo-L-Proline_2       3
    ##                                                     5'-Deoxyadenosine_2       3
    ##                                                     5'-Deoxyadenosine_3       3
    ##                                                           Acetylcholine       3
    ##                                                               Adenine_5       3
    ##                                  Adenosine 2';3'-Cyclic monophosphate_1       3
    ##                                  Adenosine 3';5'-Cyclic monophosphate_1       3
    ##                                              Adenosine 5'-monophosphate       3
    ##                                                             Adenosine_1       3
    ##                                                                Caffeine       3
    ##                                                 Cis-4-hydroxy-D-Proline       3
    ##                                                          Corticosterone       3
    ##                                                              Creatinine       3
    ##                                                              Cytosine_3       3
    ##                                                           D-Aspartate_2       3
    ##                                                             D-Ornithine       3
    ##                                                                  DAMP_1       3
    ##                                                            Deoxyuridine       3
    ##                                                          Diethanolamine       3
    ##                                                             Epinephrine       3
    ##                                                   Ethyl 3-Indoleacetate       3
    ##                                              Guanosine 5'-monophosphate       3
    ##                                                               Histamine       3
    ##                                              Inosine 5'-monophosphate_2       3
    ##                                                  Inosine 5'-phosphate_2       3
    ##                                                            L-Asparagine       3
    ##                                                             L-Carnitine       3
    ##                                                         L-Glutamic acid       3
    ##                                                             L-Glutamine       3
    ##                                                            L-Methionine       3
    ##                                                             L-Ornithine       3
    ##                                                         L-Phenylalanine       3
    ##                                            LL-2;6-Diaminoheptane-dioate       3
    ##                                                              Lumichrome       3
    ##                                                      N-Acetyl-DL-Serine       3
    ##                                                       N1-Acetylspermine       3
    ##                                                      O-Phospho-L-Serine       3
    ##                                                    Phenylethanolamine_2       3
    ##                                                        Picolinic acid_2       3
    ##                                                            Pyridoxine_1       3
    ##                                                Reichstein`S Substance S       3
    ##                                                     S-Hexyl-Glutathione       3
    ##                                                               Thymidine       3
    ##                                                  Trans-4-hydroxyproline       3
    ##                                                              Tyramine_3       3
    ##                                            2-Amino-2-methylpropanoate_2       2
    ##                                       2-Aminoethyl dihydrogen phosphate       2
    ##                                                         2-Aminophenol_2       2
    ##                                            2-Hydroxyphenylacetic acid_2       2
    ##                                                 2;3-Dihydroxybenzoate_1       2
    ##                                                 2;3-Dihydroxybenzoate_2       2
    ##                                                 2;5-Dihydroxybenozate_1       2
    ##                                                 2;5-Dihydroxybenozate_2       2
    ##                                                     2'-Deoxyadenosine_1       2
    ##                                                       2'-Deoxyguanosine       2
    ##                                          2';4'-Dihydroxy-acetophenone_2       2
    ##                                                  3-Amino-isobutanoate_2       2
    ##                                                       3-Hydroxybenzoate       2
    ##                                                  3-Methoxy-L-Tyrosine_2       2
    ##                                                     3-Sulfino-L-Alanine       2
    ##                                                     3-Ureido-propionate       2
    ##                                                3,3',5'-Triiodothyronine       2
    ##                                         3,4-Dihydroxy-L-phenylalanine_1       2
    ##                                                 3;4-Dihydroxybenzoate_1       2
    ##                                                 3;4-Dihydroxybenzoate_2       2
    ##                                                 3;5-Di-iodo-L-Thyronine       2
    ##                                                      3';5'-Cyclic AMP_1       2
    ##                                                      3';5'-Cyclic AMP_2       2
    ##                                                             4-Coumarate       2
    ##                                                       4-Hydroxybenzoate       2
    ##                                                4-Hydroxyphenylacetate_1       2
    ##                                                4-Hydroxyphenylacetate_2       2
    ##                                                          4-Pyridoxate_1       2
    ##  5-Aminoimidazole-4-carboxamide-1-beta-D-Ribofuranosyl 5'-monophosphate       2
    ##                                                5-Hydroxy-L-Tryptophan_1       2
    ##                                                       5-Oxo-D-Proline_2       2
    ##                                                       5-Oxo-L-Proline_1       2
    ##                                                     5'-Deoxyadenosine_1       2
    ##                                  Adenosine 2';3'-Cyclic monophosphate_2       2
    ##                                  Adenosine 3';5'-Cyclic monophosphate_2       2
    ##                                                        Agmatine sulfate       2
    ##                                                               Allantoin       2
    ##                                                            Beta-Alanine       2
    ##                                                               Betaine_1       2
    ##                                                                 Choline       2
    ##                                                             Citrullline       2
    ##                                                    D-Pantothenic acid_1       2
    ##                                                      DL-normetanephrine       2
    ##                                                              Dopamine_1       2
    ##                                                              Dopamine_2       2
    ##                                                  Ethanolamine phosphate       2
    ##                                                       Guanidino-acetate       2
    ##                                                             Guanosine_1       2
    ##                                                             Hypotaurine       2
    ##                                                          Hypoxanthine_2       2
    ##                                                          Hypoxanthine_4       2
    ##                                                      Indole-3-ethanol_3       2
    ##                                                               Inosine_1       2
    ##                                                                L-Cystin       2
    ##                                                            L-Isoleucine       2
    ##                                                           L-Norvaline_1       2
    ##                                                        L-Pipecolic acid       2
    ##                                                            L-Tyrosine_1       2
    ##                                                              L-Valine_1       2
    ##                                                              L-Valine_2       2
    ##                                                                 Leucine       2
    ##                                                 Mono-methyl-Glutarate_1       2
    ##                                             N-Acetyl-DL-Glutamic acid_1       2
    ##                                                         N-Acetylglycine       2
    ##                                            Nicotinamide mono-nucleotide       2
    ##                                                          Nicotinamide_2       2
    ##                                                            Nicotinate_2       2
    ##                                                              Norleucine       2
    ##                                                     O-Phospho-DL-Serine       2
    ##                                                        Ophtalmic acid_2       2
    ##                                                    Phenylethanolamine_1       2
    ##                                                              Pipecolate       2
    ##                                                                  Pterin       2
    ##                                              Pyridine-2;3-Dicarboxylate       2
    ##                                                                 Quinate       2
    ##                                                Resorcinol monoacetate_1       2
    ##                                                Resorcinol monoacetate_2       2
    ##                                                          Salicylamide_2       2
    ##                                                             Serotonin_1       2
    ##                                                             Serotonin_2       2
    ##                                                           Theobromine_1       2
    ##                                                               Thymine_3       2
    ##                                         Thyrotropin releasing hormone_1       2
    ##                                         Thyrotropin releasing hormone_2       2
    ##                                                              Tyramine_1       2
    ##                                                               Uridine_1       2
    ##                                                               Uridine_2       2
    ##                                                 Uridine-5-monophosphate       2
    ##                                                               Urocanate       2
    ##                                                            Xanthosine_1       2
    ##                                                     (S)-Dihydro-orotate       1
    ##                                                            (S)-Nicotine       1
    ##                                       1-Aminocyclopropane-1-carboxylate       1
    ##                                                   10-Hydroxydecanoate_1       1
    ##                                            2-Amino-2-methylpropanoate_1       1
    ##                                                         2-Aminophenol_1       1
    ##                                            2-Hydroxyphenylacetic acid_3       1
    ##                                                 2;3-Dihydroxybenzoate_3       1
    ##                                                2;4-Dihydroxypteridine_1       1
    ##                                                2;4-Dihydroxypteridine_2       1
    ##                                                 2;5-Dihydroxybenozate_3       1
    ##                                             3-(4-Hydroxyphenyl)pyruvate       1
    ##                                                  3-Amino-isobutanoate_1       1
    ##                                                  3-Hydroxy-Kynurenine_1       1
    ##                                                 3-Hydroxybenzaldehyde_1       1
    ##                                                 3-Hydroxybenzaldehyde_2       1
    ##                                                 3-Hydroxybenzaldehyde_3       1
    ##                                                  3-Methoxy-L-Tyrosine_1       1
    ##                                                         3-Methyladenine       1
    ##                                                 3;4-Dihydroxybenzoate_3       1
    ##                                                  4-Acetamidobutanoate_1       1
    ##                                                       4-Aminobenzoate_1       1
    ##                                                      4-Aminobutanoate_1       1
    ##                                               4-Hydroxy-L-phenylglycine       1
    ##                                                 4-Hydroxybenzaldehyde_1       1
    ##                                                 4-Hydroxybenzaldehyde_2       1
    ##                                                 4-Hydroxybenzaldehyde_3       1
    ##                                               4-Imidazole-acetic acid_1       1
    ##                                               4-Imidazole-acetic acid_2       1
    ##                                                          4-Pyridoxate_2       1
    ##                                              4-Quinolinecarboxylic acid       1
    ##                                                     5-Aminopentanoate_2       1
    ##                                           5-Methylcytosine hydrocloride       1
    ##                                                       5-Oxo-D-Proline_1       1
    ##                                                         5-Valerolactone       1
    ##                                                      5;6-Dihydro-Uracil       1
    ##                                                    6-Hydroxy-Nicotinate       1
    ##                                                               Adenine_1       1
    ##                                                               Adenine_2       1
    ##                                                               Adenine_3       1
    ##                                                               Adenine_4       1
    ##                                                 Aniline-2-sulfonic acid       1
    ##                                                          Anthranilate_1       1
    ##                                                          Anthranilate_2       1
    ##                                                              Benzoate_1       1
    ##                                                              Benzoate_2       1
    ##                                                            Benzoic acid       1
    ##                                                               Betaine_2       1
    ##                                                              Biliverdin       1
    ##                                                              Cytosine_1       1
    ##                                                              Cytosine_2       1
    ##                                                               D-Alanine       1
    ##                                                           D-Aspartate_1       1
    ##                                                                  DAMP_2       1
    ##                                                                Ferulate       1
    ##                                                              Folic acid       1
    ##                                                                  Glycin       1
    ##                                                                Guaiacol       1
    ##                                                               Guanine_1       1
    ##                                                               Guanine_2       1
    ##                                                               Guanine_3       1
    ##                                  Guanosine 3';5'-Cyclic monophosphate_1       1
    ##                                  Guanosine 3';5'-Cyclic monophosphate_2       1
    ##                                                             Guanosine_2       1
    ##                                                          Hypoxanthine_1       1
    ##                                                          Hypoxanthine_3       1
    ##                                                   Indole-3-acetaldehyde       1
    ##                                                      Indole-3-ethanol_2       1
    ##                                              Inosine 5'-monophosphate_1       1
    ##                                                  Inosine 5'-phosphate_1       1
    ##                                                                L-Alanin       1
    ##                                                           L-Aspartate_1       1
    ##                                                          L-Cysteic acid       1
    ##                                              L-Homocysteine thiolactone       1
    ##                                                                L-Lysine       1
    ##                                                           L-Norvaline_2       1
    ##                                                               L-Proline       1
    ##                                                                L-Serine       1
    ##                                                            L-Tyrosine_2       1
    ##                                                        Methyl Vanillate       1
    ##                                                  N-Acetyl-D-Glucosamine       1
    ##                                                          Nicotinamide_1       1
    ##                                                            Nicotinate_1       1
    ##                                                               Nonanoate       1
    ##                                                         Noradrenaline_1       1
    ##                                                         Noradrenaline_2       1
    ##                                                 O-Succinyl-L-Homoserine       1
    ##                                                            Octopamine_1       1
    ##                                                            Octopamine_2       1
    ##                                                        Ophtalmic acid_1       1
    ##                                                          Paraxanthine_2       1
    ##                                                    Phenylethanolamine_3       1
    ##                                                        Picolinic acid_1       1
    ##                                                                Purine_1       1
    ##                                                                Purine_2       1
    ##                                                               Pyridoxal       1
    ##                                                            Pyridoxine_2       1
    ##                                                            PyroCatechol       1
    ##                                                   Pyrrole-2-carboxylate       1
    ##                                                               Retinoate       1
    ##                                                            Riboflavin_1       1
    ##                                                          Salicylamide_1       1
    ##                                                               Sarcosine       1
    ##                                                                 Taurine       1
    ##                                                           Theobromine_2       1
    ##                                                          Theophylline_2       1
    ##                                              Thymidine 5'-monophosphate       1
    ##                                                               Thymine_1       1
    ##                                                               Thymine_2       1
    ##                                                               Thyroxine       1
    ##                                                            Trigonelline       1
    ##                                                                Uracil_1       1
    ##                                                                Uracil_2       1
    ##                                                                Xanthine       1
    ##                                                            Xanthosine_2       1
    ##  n_Tier1a n_Tier1b n_Tier1c_MS2 n_Tier1d n_Tier2_below n_Tier2_above pct_Tier1a
    ##         8        9            1        0             1             0       42.1
    ##         8        8            1        0             0             1       44.4
    ##         4        6            5        1             0             0       25.0
    ##         6        6            3        0             0             0       40.0
    ##         8        5            1        0             0             0       57.1
    ##         5        7            0        0             1             0       38.5
    ##         6        3            4        0             0             0       46.2
    ##         7        5            1        0             0             0       53.8
    ##         3        3            3        1             3             0       23.1
    ##         5        6            0        0             1             0       41.7
    ##         4        3            5        0             0             0       33.3
    ##         3        3            4        1             0             1       25.0
    ##         4        2            4        0             0             2       33.3
    ##         6        4            2        0             0             0       50.0
    ##         1        4            7        0             0             0        8.3
    ##         8        1            0        1             0             1       72.7
    ##         6        4            0        0             0             1       54.5
    ##         4        4            2        0             0             0       40.0
    ##         2        1            0        3             4             0       20.0
    ##         3        1            0        2             3             1       30.0
    ##         6        2            0        1             0             1       60.0
    ##         3        5            0        0             1             0       33.3
    ##         3        3            3        0             0             0       33.3
    ##         2        1            1        3             2             0       22.2
    ##         4        1            2        0             2             0       44.4
    ##         2        2            5        0             0             0       22.2
    ##         4        4            0        0             1             0       44.4
    ##         7        1            0        0             0             0       87.5
    ##         2        0            0        4             2             0       25.0
    ##         3        1            0        2             2             0       37.5
    ##         2        3            3        0             0             0       25.0
    ##         4        1            3        0             0             0       50.0
    ##         3        1            4        0             0             0       37.5
    ##         3        1            0        1             3             0       37.5
    ##         1        4            3        0             0             0       12.5
    ##         2        0            0        1             5             0       25.0
    ##         2        3            3        0             0             0       25.0
    ##         3        3            1        0             0             0       42.9
    ##         2        1            2        0             2             0       28.6
    ##         3        1            1        2             0             0       42.9
    ##         2        0            0        3             2             0       28.6
    ##         2        0            0        2             3             0       28.6
    ##         5        2            0        0             0             0       71.4
    ##         3        3            1        0             0             0       42.9
    ##         2        1            0        2             2             0       28.6
    ##         6        1            0        0             0             0       85.7
    ##         4        1            2        0             0             0       57.1
    ##         4        2            1        0             0             0       57.1
    ##         2        1            3        0             0             0       33.3
    ##         3        1            0        2             0             0       50.0
    ##         1        3            2        0             0             0       16.7
    ##         3        3            0        0             0             0       50.0
    ##         3        0            1        1             1             0       50.0
    ##         2        3            0        0             1             0       33.3
    ##         2        3            1        0             0             0       33.3
    ##         3        3            0        0             0             0       50.0
    ##         2        2            0        0             2             0       33.3
    ##         2        3            1        0             0             0       33.3
    ##         1        1            3        0             1             0       16.7
    ##         1        1            0        0             4             0       16.7
    ##         1        1            0        1             2             1       16.7
    ##         4        0            0        0             2             0       66.7
    ##         1        1            3        0             0             0       20.0
    ##         1        1            0        3             0             0       20.0
    ##         3        2            0        0             0             0       60.0
    ##         1        2            0        0             2             0       20.0
    ##         3        2            0        0             0             0       60.0
    ##         2        1            0        0             2             0       40.0
    ##         4        0            1        0             0             0       80.0
    ##         2        0            0        1             2             0       40.0
    ##         3        0            1        0             1             0       60.0
    ##         4        0            0        1             0             0       80.0
    ##         1        2            2        0             0             0       20.0
    ##         4        0            0        1             0             0       80.0
    ##         2        1            0        1             1             0       40.0
    ##         2        1            0        1             1             0       40.0
    ##         2        2            1        0             0             0       40.0
    ##         4        1            0        0             0             0       80.0
    ##         2        2            0        0             1             0       40.0
    ##         2        1            1        1             0             0       40.0
    ##         3        1            0        0             1             0       60.0
    ##         2        2            0        0             1             0       40.0
    ##         3        0            0        2             0             0       60.0
    ##         4        1            0        0             0             0       80.0
    ##         2        2            1        0             0             0       40.0
    ##         3        1            1        0             0             0       60.0
    ##         2        0            0        1             2             0       40.0
    ##         2        2            1        0             0             0       40.0
    ##         1        1            0        2             1             0       20.0
    ##         1        1            0        1             2             0       20.0
    ##         2        2            0        0             0             0       50.0
    ##         1        1            0        1             1             0       25.0
    ##         3        0            0        1             0             0       75.0
    ##         2        2            0        0             0             0       50.0
    ##         2        1            1        0             0             0       50.0
    ##         3        0            1        0             0             0       75.0
    ##         3        0            0        0             1             0       75.0
    ##         1        1            1        0             1             0       25.0
    ##         1        1            0        1             1             0       25.0
    ##         2        1            1        0             0             0       50.0
    ##         1        2            0        1             0             0       25.0
    ##         3        0            0        1             0             0       75.0
    ##         1        1            1        1             0             0       25.0
    ##         2        0            0        1             1             0       50.0
    ##         3        0            1        0             0             0       75.0
    ##         1        0            0        0             3             0       25.0
    ##         2        1            1        0             0             0       50.0
    ##         2        0            0        1             1             0       50.0
    ##         1        0            1        0             2             0       25.0
    ##         2        2            0        0             0             0       50.0
    ##         3        0            0        1             0             0       75.0
    ##         4        0            0        0             0             0      100.0
    ##         2        0            1        0             0             1       50.0
    ##         3        0            1        0             0             0       75.0
    ##         3        0            0        0             1             0       75.0
    ##         2        1            1        0             0             0       50.0
    ##         2        0            0        0             2             0       50.0
    ##         2        1            1        0             0             0       50.0
    ##         2        0            0        1             1             0       50.0
    ##         1        2            1        0             0             0       25.0
    ##         2        2            0        0             0             0       50.0
    ##         2        0            0        0             2             0       50.0
    ##         1        0            0        1             2             0       25.0
    ##         1        0            0        0             3             0       25.0
    ##         3        1            0        0             0             0       75.0
    ##         2        2            0        0             0             0       50.0
    ##         1        1            1        0             0             1       25.0
    ##         2        1            0        0             0             0       66.7
    ##         1        1            0        0             1             0       33.3
    ##         2        0            0        0             1             0       66.7
    ##         1        2            0        0             0             0       33.3
    ##         3        0            0        0             0             0      100.0
    ##         1        1            1        0             0             0       33.3
    ##         1        1            1        0             0             0       33.3
    ##         1        1            1        0             0             0       33.3
    ##         1        1            0        0             1             0       33.3
    ##         1        1            0        0             1             0       33.3
    ##         3        0            0        0             0             0      100.0
    ##         1        1            0        1             0             0       33.3
    ##         1        1            0        1             0             0       33.3
    ##         2        0            1        0             0             0       66.7
    ##         2        1            0        0             0             0       66.7
    ##         2        1            0        0             0             0       66.7
    ##         2        1            0        0             0             0       66.7
    ##         1        1            0        0             1             0       33.3
    ##         2        1            0        0             0             0       66.7
    ##         1        1            1        0             0             0       33.3
    ##         3        0            0        0             0             0      100.0
    ##         1        2            0        0             0             0       33.3
    ##         3        0            0        0             0             0      100.0
    ##         2        1            0        0             0             0       66.7
    ##         2        1            0        0             0             0       66.7
    ##         2        0            0        1             0             0       66.7
    ##         2        0            0        0             1             0       66.7
    ##         1        1            1        0             0             0       33.3
    ##         1        1            1        0             0             0       33.3
    ##         1        1            1        0             0             0       33.3
    ##         2        0            0        0             0             1       66.7
    ##         1        1            1        0             0             0       33.3
    ##         1        1            1        0             0             0       33.3
    ##         1        1            0        0             1             0       33.3
    ##         1        1            1        0             0             0       33.3
    ##         1        1            1        0             0             0       33.3
    ##         2        0            0        0             1             0       66.7
    ##         3        0            0        0             0             0      100.0
    ##         1        1            0        0             1             0       33.3
    ##         2        1            0        0             0             0       66.7
    ##         2        0            0        0             1             0       66.7
    ##         3        0            0        0             0             0      100.0
    ##         1        0            0        1             1             0       33.3
    ##         2        0            1        0             0             0       66.7
    ##         2        1            0        0             0             0       66.7
    ##         1        0            0        1             1             0       33.3
    ##         2        0            1        0             0             0       66.7
    ##         1        0            0        0             2             0       33.3
    ##         2        0            0        0             1             0       66.7
    ##         1        0            0        0             2             0       33.3
    ##         1        0            0        0             2             0       33.3
    ##         1        0            0        1             1             0       33.3
    ##         1        1            1        0             0             0       33.3
    ##         2        1            0        0             0             0       66.7
    ##         1        0            0        1             1             0       33.3
    ##         3        0            0        0             0             0      100.0
    ##         3        0            0        0             0             0      100.0
    ##         2        1            0        0             0             0       66.7
    ##         2        0            0        1             0             0       66.7
    ##         2        1            0        0             0             0       66.7
    ##         2        1            0        0             0             0       66.7
    ##         1        1            1        0             0             0       33.3
    ##         1        0            0        1             1             0       33.3
    ##         1        1            1        0             0             0       33.3
    ##         1        1            1        0             0             0       33.3
    ##         2        1            0        0             0             0       66.7
    ##         2        1            0        0             0             0       66.7
    ##         1        2            0        0             0             0       33.3
    ##         2        0            1        0             0             0       66.7
    ##         2        0            0        0             1             0       66.7
    ##         2        1            0        0             0             0       66.7
    ##         2        0            0        0             0             0      100.0
    ##         1        0            0        0             1             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         1        0            1        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         1        0            0        0             1             0       50.0
    ##         1        0            0        1             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         1        0            0        1             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         1        1            0        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         1        0            0        1             0             0       50.0
    ##         1        0            0        0             1             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         1        0            0        0             1             0       50.0
    ##         1        0            1        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         1        0            0        1             0             0       50.0
    ##         1        0            0        0             0             1       50.0
    ##         1        1            0        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         1        0            0        1             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         1        0            0        0             1             0       50.0
    ##         1        0            0        0             1             0       50.0
    ##         1        0            0        0             0             1       50.0
    ##         1        0            1        0             0             0       50.0
    ##         1        0            0        0             1             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         1        1            0        0             0             0       50.0
    ##         1        0            1        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         1        1            0        0             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         1        1            0        0             0             0       50.0
    ##         1        0            0        0             0             1       50.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         1        0            0        0             1             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         1        0            0        1             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         1        0            1        0             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         1        0            0        0             1             0       50.0
    ##         1        0            0        0             1             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         1        1            0        0             0             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         2        0            0        0             0             0      100.0
    ##         1        1            0        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         1        1            0        0             0             0       50.0
    ##         1        0            1        0             0             0       50.0
    ##         1        0            0        1             0             0       50.0
    ##         1        0            0        1             0             0       50.0
    ##         1        0            0        0             1             0       50.0
    ##         2        0            0        0             0             0      100.0
    ##         1        0            1        0             0             0       50.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         0        0            0        1             0             0        0.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         0        0            0        1             0             0        0.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##         1        0            0        0             0             0      100.0
    ##  pct_Tier1b pct_Tier1c_MS2 pct_Tier1d pct_Tier2_below pct_Tier2_above
    ##        47.4            5.3        0.0             5.3             0.0
    ##        44.4            5.6        0.0             0.0             5.6
    ##        37.5           31.2        6.2             0.0             0.0
    ##        40.0           20.0        0.0             0.0             0.0
    ##        35.7            7.1        0.0             0.0             0.0
    ##        53.8            0.0        0.0             7.7             0.0
    ##        23.1           30.8        0.0             0.0             0.0
    ##        38.5            7.7        0.0             0.0             0.0
    ##        23.1           23.1        7.7            23.1             0.0
    ##        50.0            0.0        0.0             8.3             0.0
    ##        25.0           41.7        0.0             0.0             0.0
    ##        25.0           33.3        8.3             0.0             8.3
    ##        16.7           33.3        0.0             0.0            16.7
    ##        33.3           16.7        0.0             0.0             0.0
    ##        33.3           58.3        0.0             0.0             0.0
    ##         9.1            0.0        9.1             0.0             9.1
    ##        36.4            0.0        0.0             0.0             9.1
    ##        40.0           20.0        0.0             0.0             0.0
    ##        10.0            0.0       30.0            40.0             0.0
    ##        10.0            0.0       20.0            30.0            10.0
    ##        20.0            0.0       10.0             0.0            10.0
    ##        55.6            0.0        0.0            11.1             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##        11.1           11.1       33.3            22.2             0.0
    ##        11.1           22.2        0.0            22.2             0.0
    ##        22.2           55.6        0.0             0.0             0.0
    ##        44.4            0.0        0.0            11.1             0.0
    ##        12.5            0.0        0.0             0.0             0.0
    ##         0.0            0.0       50.0            25.0             0.0
    ##        12.5            0.0       25.0            25.0             0.0
    ##        37.5           37.5        0.0             0.0             0.0
    ##        12.5           37.5        0.0             0.0             0.0
    ##        12.5           50.0        0.0             0.0             0.0
    ##        12.5            0.0       12.5            37.5             0.0
    ##        50.0           37.5        0.0             0.0             0.0
    ##         0.0            0.0       12.5            62.5             0.0
    ##        37.5           37.5        0.0             0.0             0.0
    ##        42.9           14.3        0.0             0.0             0.0
    ##        14.3           28.6        0.0            28.6             0.0
    ##        14.3           14.3       28.6             0.0             0.0
    ##         0.0            0.0       42.9            28.6             0.0
    ##         0.0            0.0       28.6            42.9             0.0
    ##        28.6            0.0        0.0             0.0             0.0
    ##        42.9           14.3        0.0             0.0             0.0
    ##        14.3            0.0       28.6            28.6             0.0
    ##        14.3            0.0        0.0             0.0             0.0
    ##        14.3           28.6        0.0             0.0             0.0
    ##        28.6           14.3        0.0             0.0             0.0
    ##        16.7           50.0        0.0             0.0             0.0
    ##        16.7            0.0       33.3             0.0             0.0
    ##        50.0           33.3        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0           16.7       16.7            16.7             0.0
    ##        50.0            0.0        0.0            16.7             0.0
    ##        50.0           16.7        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        33.3            0.0        0.0            33.3             0.0
    ##        50.0           16.7        0.0             0.0             0.0
    ##        16.7           50.0        0.0            16.7             0.0
    ##        16.7            0.0        0.0            66.7             0.0
    ##        16.7            0.0       16.7            33.3            16.7
    ##         0.0            0.0        0.0            33.3             0.0
    ##        20.0           60.0        0.0             0.0             0.0
    ##        20.0            0.0       60.0             0.0             0.0
    ##        40.0            0.0        0.0             0.0             0.0
    ##        40.0            0.0        0.0            40.0             0.0
    ##        40.0            0.0        0.0             0.0             0.0
    ##        20.0            0.0        0.0            40.0             0.0
    ##         0.0           20.0        0.0             0.0             0.0
    ##         0.0            0.0       20.0            40.0             0.0
    ##         0.0           20.0        0.0            20.0             0.0
    ##         0.0            0.0       20.0             0.0             0.0
    ##        40.0           40.0        0.0             0.0             0.0
    ##         0.0            0.0       20.0             0.0             0.0
    ##        20.0            0.0       20.0            20.0             0.0
    ##        20.0            0.0       20.0            20.0             0.0
    ##        40.0           20.0        0.0             0.0             0.0
    ##        20.0            0.0        0.0             0.0             0.0
    ##        40.0            0.0        0.0            20.0             0.0
    ##        20.0           20.0       20.0             0.0             0.0
    ##        20.0            0.0        0.0            20.0             0.0
    ##        40.0            0.0        0.0            20.0             0.0
    ##         0.0            0.0       40.0             0.0             0.0
    ##        20.0            0.0        0.0             0.0             0.0
    ##        40.0           20.0        0.0             0.0             0.0
    ##        20.0           20.0        0.0             0.0             0.0
    ##         0.0            0.0       20.0            40.0             0.0
    ##        40.0           20.0        0.0             0.0             0.0
    ##        20.0            0.0       40.0            20.0             0.0
    ##        20.0            0.0       20.0            40.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        25.0            0.0       25.0            25.0             0.0
    ##         0.0            0.0       25.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        25.0           25.0        0.0             0.0             0.0
    ##         0.0           25.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            25.0             0.0
    ##        25.0           25.0        0.0            25.0             0.0
    ##        25.0            0.0       25.0            25.0             0.0
    ##        25.0           25.0        0.0             0.0             0.0
    ##        50.0            0.0       25.0             0.0             0.0
    ##         0.0            0.0       25.0             0.0             0.0
    ##        25.0           25.0       25.0             0.0             0.0
    ##         0.0            0.0       25.0            25.0             0.0
    ##         0.0           25.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            75.0             0.0
    ##        25.0           25.0        0.0             0.0             0.0
    ##         0.0            0.0       25.0            25.0             0.0
    ##         0.0           25.0        0.0            50.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0       25.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0           25.0        0.0             0.0            25.0
    ##         0.0           25.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            25.0             0.0
    ##        25.0           25.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##        25.0           25.0        0.0             0.0             0.0
    ##         0.0            0.0       25.0            25.0             0.0
    ##        50.0           25.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##         0.0            0.0       25.0            50.0             0.0
    ##         0.0            0.0        0.0            75.0             0.0
    ##        25.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        25.0           25.0        0.0             0.0            25.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##        33.3            0.0        0.0            33.3             0.0
    ##         0.0            0.0        0.0            33.3             0.0
    ##        66.7            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##        33.3            0.0        0.0            33.3             0.0
    ##        33.3            0.0        0.0            33.3             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        33.3            0.0       33.3             0.0             0.0
    ##        33.3            0.0       33.3             0.0             0.0
    ##         0.0           33.3        0.0             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##        33.3            0.0        0.0            33.3             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        66.7            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##         0.0            0.0       33.3             0.0             0.0
    ##         0.0            0.0        0.0            33.3             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0            33.3
    ##        33.3           33.3        0.0             0.0             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##        33.3            0.0        0.0            33.3             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##         0.0            0.0        0.0            33.3             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        33.3            0.0        0.0            33.3             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            33.3             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0       33.3            33.3             0.0
    ##         0.0           33.3        0.0             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##         0.0            0.0       33.3            33.3             0.0
    ##         0.0           33.3        0.0             0.0             0.0
    ##         0.0            0.0        0.0            66.7             0.0
    ##         0.0            0.0        0.0            33.3             0.0
    ##         0.0            0.0        0.0            66.7             0.0
    ##         0.0            0.0        0.0            66.7             0.0
    ##         0.0            0.0       33.3            33.3             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##         0.0            0.0       33.3            33.3             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##         0.0            0.0       33.3             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##         0.0            0.0       33.3            33.3             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##        33.3           33.3        0.0             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##        66.7            0.0        0.0             0.0             0.0
    ##         0.0           33.3        0.0             0.0             0.0
    ##         0.0            0.0        0.0            33.3             0.0
    ##        33.3            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0           50.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##         0.0            0.0       50.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0       50.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0       50.0             0.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##         0.0           50.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0       50.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0            50.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0       50.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##         0.0            0.0        0.0             0.0            50.0
    ##         0.0           50.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0           50.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0            50.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0       50.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0           50.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##        50.0            0.0        0.0             0.0             0.0
    ##         0.0           50.0        0.0             0.0             0.0
    ##         0.0            0.0       50.0             0.0             0.0
    ##         0.0            0.0       50.0             0.0             0.0
    ##         0.0            0.0        0.0            50.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0           50.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0      100.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0      100.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0
    ##         0.0            0.0        0.0             0.0             0.0

``` r

cat("\n── Phase 2 per-compound summary ──\n")
```

    ## 
    ## ── Phase 2 per-compound summary ──

``` r

print(per_cpd_p2, row.names = FALSE)
```

    ##                                            Compound_name n_total n_Tier1a_exp
    ##                                             Dethiobiotin      10            4
    ##                                                Melatonin       9            2
    ##                                                 Cortisol       8            4
    ##                                             Glycocholate       8            4
    ##                                        N-Acetylserotonin       8            3
    ##                             Omega-hydroxydodecanoic acid       7            2
    ##                                    1-Oleoyl-rac-glycerol       6            3
    ##                                             Azelaic acid       6            3
    ##                              Deoxycorticosterone acetate       5            3
    ##                                                 Ferulate       5            3
    ##                                                Lipoamide       5            3
    ##                                 N-Acetyl-D-Galactosamine       5            1
    ##                                   N-Acetyl-D-Mannosamine       5            1
    ##                                 N-Acetyl-L-phenylalanine       4            3
    ##                         N6-(Delta-2-isopentenyl)-Adenine       4            2
    ##               1;2-Didecanoyl-SN-glycero-3-phosphocholine       3            1
    ##                                        3-Methylhistamine       3            0
    ##                                    3,5-Diiodo-L-Tyrosine       3            2
    ##                                                Cortisone       3            0
    ##                                       Indole-3-acetamide       3            3
    ##                                               L-Anserine       3            1
    ##                                   N-Acetyl-D-Tryptophane       3            2
    ##                                       N-Acetyl-L-Leucine       3            2
    ##                                             Pyridoxamine       3            0
    ##                                            Sphinganine_1       3            2
    ##                                       Taurolitho cholate       3            0
    ##               Uridine 5'-Diphospho-N-acetylgalactosamine       3            0
    ##                 Uridine 5'-Diphospho-N-acetylglucosamine       3            0
    ##                                    10-Hydroxydecanoate_1       2            2
    ##                        2-Aminoethyl dihydrogen phosphate       2            2
    ##                                    2-MethylGlutaric acid       2            1
    ##                                   3-Hydroxy-Kynurenine_2       2            0
    ##                                      5-Aminopentanoate_1       2            2
    ##                                  5'-Methylthio-adenosine       2            1
    ##                                              Adipic acid       2            1
    ##                                             Beta-Alanine       2            2
    ##                                      D-(+)-Galactosamine       2            0
    ##                                                Hippurate       2            2
    ##                                              L-Histidine       2            2
    ##                                             L-Histidinol       2            0
    ##                                             L-Methionine       2            0
    ##                                         L-Pipecolic acid       2            1
    ##                                               L-Valine_1       2            2
    ##                                   N-Acetyl-D-Glucosamine       2            1
    ##                                 N(Pi)-methyl-L-Histidine       2            1
    ##                                     Phenylethanolamine_1       2            1
    ##                                                Retinoate       2            2
    ##                                             Riboflavin_1       2            1
    ##                                          Rosmarinic acid       2            1
    ##                                              Serotonin_1       2            0
    ##                                 Thiopurine S-methylether       2            1
    ##  1-Methyl-6;7-dihydroxy-1;2;3;4-tetrahydroisoquinoline_1       1            0
    ##  1-Methyl-6;7-dihydroxy-1;2;3;4-tetrahydroisoquinoline_2       1            0
    ##                             2-Hydroxyphenylacetic acid_2       1            0
    ##                             2-Hydroxyphenylacetic acid_3       1            0
    ##                              2-Quinoline-carboxylic acid       1            1
    ##                                      2'-Deoxyadenosine_1       1            0
    ##                           2';4'-Dihydroxy-acetophenone_2       1            0
    ##                              3-(4-Hydroxyphenyl)pyruvate       1            1
    ##                                  3-Hydroxybenzaldehyde_1       1            1
    ##                                      3-Methyl-2-oxindole       1            1
    ##                                          3-Methyladenine       1            0
    ##                                      3-Ureido-propionate       1            0
    ##                                   4-Acetamidobutanoate_1       1            0
    ##                                 4-Hydroxyphenylacetate_2       1            0
    ##                                           4-Pyridoxate_1       1            0
    ##                                           4-Pyridoxate_2       1            0
    ##                                 5-Hydroxy-indole-acetate       1            1
    ##                                        5-Oxo-D-Proline_1       1            1
    ##                                        5-Oxo-L-Proline_1       1            1
    ##                                          5-Valerolactone       1            1
    ##                                      5'-Deoxyadenosine_1       1            0
    ##                                     6-Hydroxy-Nicotinate       1            0
    ##                                            Acetylcholine       1            0
    ##                                                Adenine_3       1            0
    ##                   Adenosine 2';3'-Cyclic monophosphate_1       1            0
    ##                   Adenosine 3';5'-Cyclic monophosphate_1       1            0
    ##                            Alpha-D-Galactose 1-phosphate       1            1
    ##                              Alpha-D-Glucose-1-phosphate       1            1
    ##                                           Anthranilate_1       1            0
    ##                                                 Caffeate       1            1
    ##                                                Carnosine       1            0
    ##                                                  Choline       1            1
    ##                                           Corticosterone       1            0
    ##                                        D-(+)-Glucosamine       1            0
    ##                                            D-Mannosamine       1            0
    ##                                    D-Mannose 6-phosphate       1            1
    ##                                               D-Sorbitol       1            0
    ##                                             D-Tryptophan       1            1
    ##                                           Deoxycarnitine       1            0
    ##                                            Deoxycytidine       1            1
    ##                                    Dimethylbenzimidazole       1            1
    ##                                      DL-5-hydroxy-Lysine       1            0
    ##                                                Guanine_1       1            1
    ##                                           Hypoxanthine_1       1            0
    ##                                         Indole-3-acetate       1            1
    ##                                               L-Arginine       1            1
    ##                                             L-Asparagine       1            0
    ##                               L-Homocysteine thiolactone       1            0
    ##                                              L-Ornithine       1            1
    ##                                          L-Phenylalanine       1            0
    ##                                             L-Tryptophan       1            1
    ##                                        L-Tryptophanamide       1            1
    ##                             LL-2;6-Diaminoheptane-dioate       1            1
    ##                                               Lumichrome       1            0
    ##                                                Melibiose       1            1
    ##                                  Methyl Indole-3-acetate       1            1
    ##                                         Methyl Vanillate       1            1
    ##                                  Mono-methyl-Glutarate_1       1            1
    ##                                  Mono-methyl-Glutarate_2       1            0
    ##                                   N-Acetyl-DL-Methionine       1            1
    ##                                       N-Acetyl-L-Alanine       1            0
    ##                                 N-Acetyl-L-Aspartic acid       1            0
    ##                                          N-Acetylglycine       1            0
    ##                                          Noradrenaline_2       1            0
    ##                                      O-Phospho-DL-Serine       1            1
    ##                                       O-Phospho-L-Serine       1            1
    ##                                               Palatinose       1            1
    ##                                               Pipecolate       1            0
    ##                                             Pyridoxine_2       1            0
    ##                                                  Quinate       1            0
    ##                                 Rac-glycerol 1-myristate       1            1
    ##                                 Reichstein`S Substance S       1            0
    ##                                 Resorcinol monoacetate_2       1            0
    ##                                      S-Hexyl-Glutathione       1            1
    ##                                           Salicylamide_1       1            0
    ##                                                Sarcosine       1            1
    ##                                            Sphinganine_2       1            0
    ##                                             Suberic acid       1            1
    ##                                                  Sucrose       1            1
    ##                                                 Thiamine       1            0
    ##                                               Tyramine_1       1            0
    ##  n_Tier1b_exp n_Tier1c_MS2_exp n_Tier1d_exp pct_Tier1a_exp pct_Tier1b_exp
    ##             4                2            0           40.0           40.0
    ##             5                2            0           22.2           55.6
    ##             4                0            0           50.0           50.0
    ##             2                2            0           50.0           25.0
    ##             2                3            0           37.5           25.0
    ##             2                3            0           28.6           28.6
    ##             3                0            0           50.0           50.0
    ##             2                1            0           50.0           33.3
    ##             2                0            0           60.0           40.0
    ##             2                0            0           60.0           40.0
    ##             1                1            0           60.0           20.0
    ##             1                3            0           20.0           20.0
    ##             1                3            0           20.0           20.0
    ##             1                0            0           75.0           25.0
    ##             0                2            0           50.0            0.0
    ##             2                0            0           33.3           66.7
    ##             3                0            0            0.0          100.0
    ##             1                0            0           66.7           33.3
    ##             3                0            0            0.0          100.0
    ##             0                0            0          100.0            0.0
    ##             1                1            0           33.3           33.3
    ##             0                1            0           66.7            0.0
    ##             1                0            0           66.7           33.3
    ##             3                0            0            0.0          100.0
    ##             1                0            0           66.7           33.3
    ##             0                3            0            0.0            0.0
    ##             0                3            0            0.0            0.0
    ##             0                3            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                1            0           50.0            0.0
    ##             0                2            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                1            0           50.0            0.0
    ##             0                1            0           50.0            0.0
    ##             0                0            0          100.0            0.0
    ##             1                1            0            0.0           50.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             2                0            0            0.0          100.0
    ##             1                1            0            0.0           50.0
    ##             1                0            0           50.0           50.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0           50.0           50.0
    ##             0                1            0           50.0            0.0
    ##             1                0            0           50.0           50.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0           50.0           50.0
    ##             1                0            0           50.0           50.0
    ##             1                1            0            0.0           50.0
    ##             0                1            0           50.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                1            0            0.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                1            0            0.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                1            0            0.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                1            0            0.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                1            0            0.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                1            0            0.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             1                0            0            0.0          100.0
    ##             0                0            0          100.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             1                0            0            0.0          100.0
    ##             1                0            0            0.0          100.0
    ##             0                1            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                1            0            0.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                1            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                0            0          100.0            0.0
    ##             0                1            0            0.0            0.0
    ##             0                0            0          100.0            0.0
    ##             0                0            0          100.0            0.0
    ##             1                0            0            0.0          100.0
    ##             0                1            0            0.0            0.0
    ##  pct_Tier1c_MS2_exp pct_Tier1d_exp
    ##                20.0              0
    ##                22.2              0
    ##                 0.0              0
    ##                25.0              0
    ##                37.5              0
    ##                42.9              0
    ##                 0.0              0
    ##                16.7              0
    ##                 0.0              0
    ##                 0.0              0
    ##                20.0              0
    ##                60.0              0
    ##                60.0              0
    ##                 0.0              0
    ##                50.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                33.3              0
    ##                33.3              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0
    ##               100.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                50.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                50.0              0
    ##                50.0              0
    ##                 0.0              0
    ##                50.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                50.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                50.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                50.0              0
    ##                50.0              0
    ##                 0.0              0
    ##               100.0              0
    ##               100.0              0
    ##               100.0              0
    ##                 0.0              0
    ##               100.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0
    ##                 0.0              0
    ##               100.0              0
    ##               100.0              0
    ##               100.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0
    ##               100.0              0
    ##                 0.0              0
    ##               100.0              0
    ##               100.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##                 0.0              0
    ##               100.0              0

## 7. Exporting the figure

The tier-distribution plot is exported in three formats — PDF and SVG as
vector formats for publication figures, PNG as a raster preview — at a
fixed 180 x 120 mm size.

``` r

fig_width_mm  <- 180
fig_height_mm <- 120
fig_dpi       <- 600
fig_base      <- "SuperPool_tier_distribution"

ggplot2::ggsave(paste0(fig_base, ".pdf"),
                plot   = p,
                width  = fig_width_mm,
                height = fig_height_mm,
                units  = "mm",
                device = cairo_pdf)

ggplot2::ggsave(paste0(fig_base, ".png"),
                plot   = p,
                width  = fig_width_mm,
                height = fig_height_mm,
                units  = "mm",
                dpi    = fig_dpi)

ggplot2::ggsave(paste0(fig_base, ".svg"),
                plot   = p,
                width  = fig_width_mm,
                height = fig_height_mm,
                units  = "mm",
                device = svglite::svglite)

message("Exported: ", fig_base, ".pdf / .png / .svg")
```

## 8. Exporting the per-compound summary to Excel

`export_tier_summary_xlsx()` writes the Phase 1 and Phase 2 per-compound
tables from Section 6 to two styled sheets in one workbook. The header
colours follow the blue / green Phase 1 / Phase 2 convention of the
plot.

``` r

library(openxlsx)

export_tier_summary_xlsx <- function(per_cpd, per_cpd_p2,
                                      file = "annotation_tier_summary.xlsx") {
  if (!requireNamespace("openxlsx", quietly = TRUE))
    stop("Please install openxlsx:  install.packages('openxlsx')")

  wb <- openxlsx::createWorkbook()

  add_styled_sheet <- function(wb, sheet_name, df, header_colour) {
    openxlsx::addWorksheet(wb, sheet_name)
    openxlsx::writeData(wb, sheet_name, df, startRow = 1, startCol = 1,
                        headerStyle = openxlsx::createStyle(
                          fontName     = "Arial",
                          fontSize     = 10,
                          fontColour   = "#FFFFFF",
                          fgFill       = header_colour,
                          halign       = "CENTER",
                          valign       = "CENTER",
                          textDecoration = "bold",
                          border       = "Bottom",
                          borderColour = "#D0D0D0"
                        ))

    body_style <- openxlsx::createStyle(
      fontName = "Arial", fontSize = 10,
      border   = "Bottom", borderColour = "#D0D0D0"
    )
    if (nrow(df) > 0)
      openxlsx::addStyle(wb, sheet_name, body_style,
                         rows  = 2:(nrow(df) + 1),
                         cols  = 1:ncol(df),
                         gridExpand = TRUE)

    num_cols <- which(sapply(df, is.numeric))
    if (length(num_cols) > 0 && nrow(df) > 0) {
      num_style <- openxlsx::createStyle(
        fontName = "Arial", fontSize = 10, halign = "CENTER",
        border   = "Bottom", borderColour = "#D0D0D0"
      )
      openxlsx::addStyle(wb, sheet_name, num_style,
                         rows  = 2:(nrow(df) + 1),
                         cols  = num_cols,
                         gridExpand = TRUE)
    }

    openxlsx::setColWidths(wb, sheet_name, cols = 1:ncol(df), widths = "auto")
    openxlsx::freezePane(wb,  sheet_name, firstRow = TRUE)
  }

  add_styled_sheet(wb, "Phase1_per_compound", per_cpd,    "#2F6496")  # dark blue
  add_styled_sheet(wb, "Phase2_per_compound", per_cpd_p2, "#2E7D4F")  # dark green

  openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
  message("Saved: ", file)
  invisible(file)
}

export_tier_summary_xlsx(per_cpd, per_cpd_p2,
                         file = "SuperPool_annotation_tier_summary.xlsx")
```

Final look at the two per-compound summary tables:

``` r

per_cpd
```

    ##                                                              Compound_name
    ## 1                                                             Glycocholate
    ## 2                                                             Dethiobiotin
    ## 3                                                                Melatonin
    ## 4                                                 N-Acetyl-L-phenylalanine
    ## 5                                                             Azelaic acid
    ## 6                                              Deoxycorticosterone acetate
    ## 7                                                   N-Acetyl-D-Tryptophane
    ## 8                                             Omega-hydroxydodecanoic acid
    ## 9                                                       Selenomethionine_2
    ## 10                                                               Cortisone
    ## 11                                                       L-Tryptophanamide
    ## 12                                                               Lipoamide
    ## 13                                                  N-Acetyl-DL-Methionine
    ## 14                                                      N-Acetyl-L-Leucine
    ## 15                                                      N-Methyltryptamine
    ## 16                                                             Adipic acid
    ## 17                                                                  Biotin
    ## 18                                                   10-Hydroxydecanoate_2
    ## 19                                                              L-Anserine
    ## 20                                                      Selenomethionine_1
    ## 21                                                            Suberic acid
    ## 22                                                                Cortisol
    ## 23                                                            D-Tryptophan
    ## 24                                                              L-Arginine
    ## 25                                                            L-Histidinol
    ## 26                                                            L-Kynurenine
    ## 27                                                Rac-glycerol 1-myristate
    ## 28                                                   2-MethylGlutaric acid
    ## 29                                           Alpha-D-Galactose 1-phosphate
    ## 30                                                               Carnosine
    ## 31                                                            L-Tryptophan
    ## 32                                                  N-Acetyl-D-Mannosamine
    ## 33                                                   N-Amidino-L-Aspartate
    ## 34                                                N(Pi)-methyl-L-Histidine
    ## 35                                        N6-(Delta-2-isopentenyl)-Adenine
    ## 36                                                  Thiamine monophosphate
    ## 37                                                              Tryptamine
    ## 38                                             2-Quinoline-carboxylic acid
    ## 39                                                       3-Methylhistamine
    ## 40                                                     Alpha-amino-adipate
    ## 41                                             Alpha-D-Glucose-1-phosphate
    ## 42                                                   D-Mannose 6-phosphate
    ## 43                                                    D-Pantothenic acid_2
    ## 44                                                      Indole-3-acetamide
    ## 45                                                             L-Histidine
    ## 46                                                 Mono-methyl-Glutarate_2
    ## 47                                                N-Acetyl-D-Galactosamine
    ## 48                                                       N-Acetylserotonin
    ## 49                 1-Methyl-6;7-dihydroxy-1;2;3;4-tetrahydroisoquinoline_2
    ## 50                                         3,4-Dihydroxy-L-phenylalanine_2
    ## 51                                                 5'-Methylthio-adenosine
    ## 52                                                     Cortisol 21-acetate
    ## 53                                                       D-(+)-Glucosamine
    ## 54                                                           Deoxycytidine
    ## 55                                                               Hippurate
    ## 56                                                        Indole-3-acetate
    ## 57                                                      Indole-3-ethanol_1
    ## 58                                                 Methyl Indole-3-acetate
    ## 59                                                 N-Alpha-acetyl-L-Lysine
    ## 60                            N(E),N(E),N(E)-Trimethyllysine hydrochloride
    ## 61                                                          Phosphocholine
    ## 62                                                            Pyridoxamine
    ## 63                                                       1-Naphthylamine_2
    ## 64                                         3-Amino-4-hydroxybenzoic acid_2
    ## 65                                                   3,5-Diiodo-L-Tyrosine
    ## 66                                                    4-Guanidinobutanoate
    ## 67                                                                Caffeate
    ## 68                                            Cytidine 5'-diphosphocholine
    ## 69                                                     D-(+)-Galactosamine
    ## 70                                                 D-Glucosamine-6-sulfate
    ## 71                                                           D-Mannosamine
    ## 72                                                              D-Sorbitol
    ## 73                                                   Dimethylbenzimidazole
    ## 74                                                              Galactitol
    ## 75                                                              Homoserine
    ## 76                                                        L-Allo-Threonine
    ## 77                                                        Lauroylcarnitine
    ## 78                                                     N-Acetylneuraminate
    ## 79                                                      N-Acetylputrescine
    ## 80                                                    N-Methyl-L-Glutamate
    ## 81                                                         Rosmarinic acid
    ## 82                                        S-(5'-Adenosyl)-L-Homocysteine_2
    ## 83                                                                 Sucrose
    ## 84                                                      Taurolitho cholate
    ## 85                                                          Theophylline_1
    ## 86                                                                Thiamine
    ## 87                                                  Thiamine pyrophosphate
    ## 88                                                              Tyramine_2
    ## 89                              Uridine 5'-Diphospho-N-acetylgalactosamine
    ## 90                                Uridine 5'-Diphospho-N-acetylglucosamine
    ## 91                                                       1-Methyladenosine
    ## 92                                         3-Amino-4-hydroxybenzoic acid_1
    ## 93                                             3-Hydroxy-3-methylglutarate
    ## 94                                                  3-Hydroxy-anthranilate
    ## 95                                                     3-Methyl-2-oxindole
    ## 96                                                  4-Acetamidobutanoate_2
    ## 97                                                      4-Aminobutanoate_2
    ## 98                                                             Adenosine_2
    ## 99                                                                     CMP
    ## 100                                                               Creatine
    ## 101                                                               Cytidine
    ## 102                                                        D-(+)-Trehalose
    ## 103                                                         Deoxycarnitine
    ## 104                                                    DL-5-hydroxy-Lysine
    ## 105                                             Formyl-L-Methionyl Peptide
    ## 106                                                   Glycerol 2-phosphate
    ## 107                                                              Inosine_2
    ## 108                                                          L-Aspartate_2
    ## 109                                               L-Methionine sulfoximine
    ## 110                                                            L-Threonine
    ## 111                                                              Melibiose
    ## 112                                            N-Acetyl-DL-Glutamic acid_2
    ## 113                                                     N-Acetyl-L-Alanine
    ## 114                                               N-Acetyl-L-Aspartic acid
    ## 115                                            N-Alpha-acetyl-L-Asparagine
    ## 116                                               N-Methyl-D-Aspartic acid
    ## 117                                                                    NAD
    ## 118                                                      O-Acetyl-L-Serine
    ## 119                                                             Palatinose
    ## 120                                                         Paraxanthine_1
    ## 121                                                           Riboflavin_2
    ## 122                                       S-(5'-Adenosyl)-L-Homocysteine_1
    ## 123                                            SN-glycero-3-phosphocholine
    ## 124                                                SN-glycerol 3-phosphate
    ## 125                                                          Sphinganine_1
    ## 126                                                          Sphinganine_2
    ## 127                                               Thiopurine S-methylether
    ## 128                1-Methyl-6;7-dihydroxy-1;2;3;4-tetrahydroisoquinoline_1
    ## 129                                                      1-Naphthylamine_1
    ## 130                                                  1-Oleoyl-rac-glycerol
    ## 131                             1;2-Didecanoyl-SN-glycero-3-phosphocholine
    ## 132                                           2-Hydroxyphenylacetic acid_1
    ## 133                                                    2'-Deoxyadenosine_2
    ## 134                                                    2'-Deoxyadenosine_3
    ## 135                                                    2'-Deoxyadenosine_4
    ## 136                                      2'-Deoxycytidine 5'-monophosphate
    ## 137                                     2'-Deoxyguanosine 5'-monophosphate
    ## 138                                         2';4'-Dihydroxy-acetophenone_1
    ## 139                                        3-Amino-5-hydroxybenzoic acid_1
    ## 140                                        3-Amino-5-hydroxybenzoic acid_2
    ## 141                                                 3-Hydroxy-Kynurenine_2
    ## 142                                                   3-Methoxy-tyramine_1
    ## 143                                                   3-Methoxy-tyramine_2
    ## 144                                                     3-Nitro-L-Tyrosine
    ## 145                                                                 3'-CMP
    ## 146                                                      4-Aminobenzoate_2
    ## 147                                  4-Hydroxy-2-quinoline carboxylic acid
    ## 148                                                    4-Hydroxy-L-Proline
    ## 149                                              4-Imidazole-acetic acid_3
    ## 150                                                  5-Aminolevulinic acid
    ## 151                                                    5-Aminopentanoate_1
    ## 152                                               5-Hydroxy-indole-acetate
    ## 153                                               5-Hydroxy-L-Tryptophan_2
    ## 154                                                      5-Oxo-L-Proline_2
    ## 155                                                    5'-Deoxyadenosine_2
    ## 156                                                    5'-Deoxyadenosine_3
    ## 157                                                          Acetylcholine
    ## 158                                                              Adenine_5
    ## 159                                 Adenosine 2';3'-Cyclic monophosphate_1
    ## 160                                 Adenosine 3';5'-Cyclic monophosphate_1
    ## 161                                             Adenosine 5'-monophosphate
    ## 162                                                            Adenosine_1
    ## 163                                                               Caffeine
    ## 164                                                Cis-4-hydroxy-D-Proline
    ## 165                                                         Corticosterone
    ## 166                                                             Creatinine
    ## 167                                                             Cytosine_3
    ## 168                                                          D-Aspartate_2
    ## 169                                                            D-Ornithine
    ## 170                                                                 DAMP_1
    ## 171                                                           Deoxyuridine
    ## 172                                                         Diethanolamine
    ## 173                                                            Epinephrine
    ## 174                                                  Ethyl 3-Indoleacetate
    ## 175                                             Guanosine 5'-monophosphate
    ## 176                                                              Histamine
    ## 177                                             Inosine 5'-monophosphate_2
    ## 178                                                 Inosine 5'-phosphate_2
    ## 179                                                           L-Asparagine
    ## 180                                                            L-Carnitine
    ## 181                                                        L-Glutamic acid
    ## 182                                                            L-Glutamine
    ## 183                                                           L-Methionine
    ## 184                                                            L-Ornithine
    ## 185                                                        L-Phenylalanine
    ## 186                                           LL-2;6-Diaminoheptane-dioate
    ## 187                                                             Lumichrome
    ## 188                                                     N-Acetyl-DL-Serine
    ## 189                                                      N1-Acetylspermine
    ## 190                                                     O-Phospho-L-Serine
    ## 191                                                   Phenylethanolamine_2
    ## 192                                                       Picolinic acid_2
    ## 193                                                           Pyridoxine_1
    ## 194                                               Reichstein`S Substance S
    ## 195                                                    S-Hexyl-Glutathione
    ## 196                                                              Thymidine
    ## 197                                                 Trans-4-hydroxyproline
    ## 198                                                             Tyramine_3
    ## 199                                           2-Amino-2-methylpropanoate_2
    ## 200                                      2-Aminoethyl dihydrogen phosphate
    ## 201                                                        2-Aminophenol_2
    ## 202                                           2-Hydroxyphenylacetic acid_2
    ## 203                                                2;3-Dihydroxybenzoate_1
    ## 204                                                2;3-Dihydroxybenzoate_2
    ## 205                                                2;5-Dihydroxybenozate_1
    ## 206                                                2;5-Dihydroxybenozate_2
    ## 207                                                    2'-Deoxyadenosine_1
    ## 208                                                      2'-Deoxyguanosine
    ## 209                                         2';4'-Dihydroxy-acetophenone_2
    ## 210                                                 3-Amino-isobutanoate_2
    ## 211                                                      3-Hydroxybenzoate
    ## 212                                                 3-Methoxy-L-Tyrosine_2
    ## 213                                                    3-Sulfino-L-Alanine
    ## 214                                                    3-Ureido-propionate
    ## 215                                               3,3',5'-Triiodothyronine
    ## 216                                        3,4-Dihydroxy-L-phenylalanine_1
    ## 217                                                3;4-Dihydroxybenzoate_1
    ## 218                                                3;4-Dihydroxybenzoate_2
    ## 219                                                3;5-Di-iodo-L-Thyronine
    ## 220                                                     3';5'-Cyclic AMP_1
    ## 221                                                     3';5'-Cyclic AMP_2
    ## 222                                                            4-Coumarate
    ## 223                                                      4-Hydroxybenzoate
    ## 224                                               4-Hydroxyphenylacetate_1
    ## 225                                               4-Hydroxyphenylacetate_2
    ## 226                                                         4-Pyridoxate_1
    ## 227 5-Aminoimidazole-4-carboxamide-1-beta-D-Ribofuranosyl 5'-monophosphate
    ## 228                                               5-Hydroxy-L-Tryptophan_1
    ## 229                                                      5-Oxo-D-Proline_2
    ## 230                                                      5-Oxo-L-Proline_1
    ## 231                                                    5'-Deoxyadenosine_1
    ## 232                                 Adenosine 2';3'-Cyclic monophosphate_2
    ## 233                                 Adenosine 3';5'-Cyclic monophosphate_2
    ## 234                                                       Agmatine sulfate
    ## 235                                                              Allantoin
    ## 236                                                           Beta-Alanine
    ## 237                                                              Betaine_1
    ## 238                                                                Choline
    ## 239                                                            Citrullline
    ## 240                                                   D-Pantothenic acid_1
    ## 241                                                     DL-normetanephrine
    ## 242                                                             Dopamine_1
    ## 243                                                             Dopamine_2
    ## 244                                                 Ethanolamine phosphate
    ## 245                                                      Guanidino-acetate
    ## 246                                                            Guanosine_1
    ## 247                                                            Hypotaurine
    ## 248                                                         Hypoxanthine_2
    ## 249                                                         Hypoxanthine_4
    ## 250                                                     Indole-3-ethanol_3
    ## 251                                                              Inosine_1
    ## 252                                                               L-Cystin
    ## 253                                                           L-Isoleucine
    ## 254                                                          L-Norvaline_1
    ## 255                                                       L-Pipecolic acid
    ## 256                                                           L-Tyrosine_1
    ## 257                                                             L-Valine_1
    ## 258                                                             L-Valine_2
    ## 259                                                                Leucine
    ## 260                                                Mono-methyl-Glutarate_1
    ## 261                                            N-Acetyl-DL-Glutamic acid_1
    ## 262                                                        N-Acetylglycine
    ## 263                                           Nicotinamide mono-nucleotide
    ## 264                                                         Nicotinamide_2
    ## 265                                                           Nicotinate_2
    ## 266                                                             Norleucine
    ## 267                                                    O-Phospho-DL-Serine
    ## 268                                                       Ophtalmic acid_2
    ## 269                                                   Phenylethanolamine_1
    ## 270                                                             Pipecolate
    ## 271                                                                 Pterin
    ## 272                                             Pyridine-2;3-Dicarboxylate
    ## 273                                                                Quinate
    ## 274                                               Resorcinol monoacetate_1
    ## 275                                               Resorcinol monoacetate_2
    ## 276                                                         Salicylamide_2
    ## 277                                                            Serotonin_1
    ## 278                                                            Serotonin_2
    ## 279                                                          Theobromine_1
    ## 280                                                              Thymine_3
    ## 281                                        Thyrotropin releasing hormone_1
    ## 282                                        Thyrotropin releasing hormone_2
    ## 283                                                             Tyramine_1
    ## 284                                                              Uridine_1
    ## 285                                                              Uridine_2
    ## 286                                                Uridine-5-monophosphate
    ## 287                                                              Urocanate
    ## 288                                                           Xanthosine_1
    ## 289                                                    (S)-Dihydro-orotate
    ## 290                                                           (S)-Nicotine
    ## 291                                      1-Aminocyclopropane-1-carboxylate
    ## 292                                                  10-Hydroxydecanoate_1
    ## 293                                           2-Amino-2-methylpropanoate_1
    ## 294                                                        2-Aminophenol_1
    ## 295                                           2-Hydroxyphenylacetic acid_3
    ## 296                                                2;3-Dihydroxybenzoate_3
    ## 297                                               2;4-Dihydroxypteridine_1
    ## 298                                               2;4-Dihydroxypteridine_2
    ## 299                                                2;5-Dihydroxybenozate_3
    ## 300                                            3-(4-Hydroxyphenyl)pyruvate
    ## 301                                                 3-Amino-isobutanoate_1
    ## 302                                                 3-Hydroxy-Kynurenine_1
    ## 303                                                3-Hydroxybenzaldehyde_1
    ## 304                                                3-Hydroxybenzaldehyde_2
    ## 305                                                3-Hydroxybenzaldehyde_3
    ## 306                                                 3-Methoxy-L-Tyrosine_1
    ## 307                                                        3-Methyladenine
    ## 308                                                3;4-Dihydroxybenzoate_3
    ## 309                                                 4-Acetamidobutanoate_1
    ## 310                                                      4-Aminobenzoate_1
    ## 311                                                     4-Aminobutanoate_1
    ## 312                                              4-Hydroxy-L-phenylglycine
    ## 313                                                4-Hydroxybenzaldehyde_1
    ## 314                                                4-Hydroxybenzaldehyde_2
    ## 315                                                4-Hydroxybenzaldehyde_3
    ## 316                                              4-Imidazole-acetic acid_1
    ## 317                                              4-Imidazole-acetic acid_2
    ## 318                                                         4-Pyridoxate_2
    ## 319                                             4-Quinolinecarboxylic acid
    ## 320                                                    5-Aminopentanoate_2
    ## 321                                          5-Methylcytosine hydrocloride
    ## 322                                                      5-Oxo-D-Proline_1
    ## 323                                                        5-Valerolactone
    ## 324                                                     5;6-Dihydro-Uracil
    ## 325                                                   6-Hydroxy-Nicotinate
    ## 326                                                              Adenine_1
    ## 327                                                              Adenine_2
    ## 328                                                              Adenine_3
    ## 329                                                              Adenine_4
    ## 330                                                Aniline-2-sulfonic acid
    ## 331                                                         Anthranilate_1
    ## 332                                                         Anthranilate_2
    ## 333                                                             Benzoate_1
    ## 334                                                             Benzoate_2
    ## 335                                                           Benzoic acid
    ## 336                                                              Betaine_2
    ## 337                                                             Biliverdin
    ## 338                                                             Cytosine_1
    ## 339                                                             Cytosine_2
    ## 340                                                              D-Alanine
    ## 341                                                          D-Aspartate_1
    ## 342                                                                 DAMP_2
    ## 343                                                               Ferulate
    ## 344                                                             Folic acid
    ## 345                                                                 Glycin
    ## 346                                                               Guaiacol
    ## 347                                                              Guanine_1
    ## 348                                                              Guanine_2
    ## 349                                                              Guanine_3
    ## 350                                 Guanosine 3';5'-Cyclic monophosphate_1
    ## 351                                 Guanosine 3';5'-Cyclic monophosphate_2
    ## 352                                                            Guanosine_2
    ## 353                                                         Hypoxanthine_1
    ## 354                                                         Hypoxanthine_3
    ## 355                                                  Indole-3-acetaldehyde
    ## 356                                                     Indole-3-ethanol_2
    ## 357                                             Inosine 5'-monophosphate_1
    ## 358                                                 Inosine 5'-phosphate_1
    ## 359                                                               L-Alanin
    ## 360                                                          L-Aspartate_1
    ## 361                                                         L-Cysteic acid
    ## 362                                             L-Homocysteine thiolactone
    ## 363                                                               L-Lysine
    ## 364                                                          L-Norvaline_2
    ## 365                                                              L-Proline
    ## 366                                                               L-Serine
    ## 367                                                           L-Tyrosine_2
    ## 368                                                       Methyl Vanillate
    ## 369                                                 N-Acetyl-D-Glucosamine
    ## 370                                                         Nicotinamide_1
    ## 371                                                           Nicotinate_1
    ## 372                                                              Nonanoate
    ## 373                                                        Noradrenaline_1
    ## 374                                                        Noradrenaline_2
    ## 375                                                O-Succinyl-L-Homoserine
    ## 376                                                           Octopamine_1
    ## 377                                                           Octopamine_2
    ## 378                                                       Ophtalmic acid_1
    ## 379                                                         Paraxanthine_2
    ## 380                                                   Phenylethanolamine_3
    ## 381                                                       Picolinic acid_1
    ## 382                                                               Purine_1
    ## 383                                                               Purine_2
    ## 384                                                              Pyridoxal
    ## 385                                                           Pyridoxine_2
    ## 386                                                           PyroCatechol
    ## 387                                                  Pyrrole-2-carboxylate
    ## 388                                                              Retinoate
    ## 389                                                           Riboflavin_1
    ## 390                                                         Salicylamide_1
    ## 391                                                              Sarcosine
    ## 392                                                                Taurine
    ## 393                                                          Theobromine_2
    ## 394                                                         Theophylline_2
    ## 395                                             Thymidine 5'-monophosphate
    ## 396                                                              Thymine_1
    ## 397                                                              Thymine_2
    ## 398                                                              Thyroxine
    ## 399                                                           Trigonelline
    ## 400                                                               Uracil_1
    ## 401                                                               Uracil_2
    ## 402                                                               Xanthine
    ## 403                                                           Xanthosine_2
    ##     n_total n_Tier1a n_Tier1b n_Tier1c_MS2 n_Tier1d n_Tier2_below n_Tier2_above
    ## 1        19        8        9            1        0             1             0
    ## 2        18        8        8            1        0             0             1
    ## 3        16        4        6            5        1             0             0
    ## 4        15        6        6            3        0             0             0
    ## 5        14        8        5            1        0             0             0
    ## 6        13        5        7            0        0             1             0
    ## 7        13        6        3            4        0             0             0
    ## 8        13        7        5            1        0             0             0
    ## 9        13        3        3            3        1             3             0
    ## 10       12        5        6            0        0             1             0
    ## 11       12        4        3            5        0             0             0
    ## 12       12        3        3            4        1             0             1
    ## 13       12        4        2            4        0             0             2
    ## 14       12        6        4            2        0             0             0
    ## 15       12        1        4            7        0             0             0
    ## 16       11        8        1            0        1             0             1
    ## 17       11        6        4            0        0             0             1
    ## 18       10        4        4            2        0             0             0
    ## 19       10        2        1            0        3             4             0
    ## 20       10        3        1            0        2             3             1
    ## 21       10        6        2            0        1             0             1
    ## 22        9        3        5            0        0             1             0
    ## 23        9        3        3            3        0             0             0
    ## 24        9        2        1            1        3             2             0
    ## 25        9        4        1            2        0             2             0
    ## 26        9        2        2            5        0             0             0
    ## 27        9        4        4            0        0             1             0
    ## 28        8        7        1            0        0             0             0
    ## 29        8        2        0            0        4             2             0
    ## 30        8        3        1            0        2             2             0
    ## 31        8        2        3            3        0             0             0
    ## 32        8        4        1            3        0             0             0
    ## 33        8        3        1            4        0             0             0
    ## 34        8        3        1            0        1             3             0
    ## 35        8        1        4            3        0             0             0
    ## 36        8        2        0            0        1             5             0
    ## 37        8        2        3            3        0             0             0
    ## 38        7        3        3            1        0             0             0
    ## 39        7        2        1            2        0             2             0
    ## 40        7        3        1            1        2             0             0
    ## 41        7        2        0            0        3             2             0
    ## 42        7        2        0            0        2             3             0
    ## 43        7        5        2            0        0             0             0
    ## 44        7        3        3            1        0             0             0
    ## 45        7        2        1            0        2             2             0
    ## 46        7        6        1            0        0             0             0
    ## 47        7        4        1            2        0             0             0
    ## 48        7        4        2            1        0             0             0
    ## 49        6        2        1            3        0             0             0
    ## 50        6        3        1            0        2             0             0
    ## 51        6        1        3            2        0             0             0
    ## 52        6        3        3            0        0             0             0
    ## 53        6        3        0            1        1             1             0
    ## 54        6        2        3            0        0             1             0
    ## 55        6        2        3            1        0             0             0
    ## 56        6        3        3            0        0             0             0
    ## 57        6        2        2            0        0             2             0
    ## 58        6        2        3            1        0             0             0
    ## 59        6        1        1            3        0             1             0
    ## 60        6        1        1            0        0             4             0
    ## 61        6        1        1            0        1             2             1
    ## 62        6        4        0            0        0             2             0
    ## 63        5        1        1            3        0             0             0
    ## 64        5        1        1            0        3             0             0
    ## 65        5        3        2            0        0             0             0
    ## 66        5        1        2            0        0             2             0
    ## 67        5        3        2            0        0             0             0
    ## 68        5        2        1            0        0             2             0
    ## 69        5        4        0            1        0             0             0
    ## 70        5        2        0            0        1             2             0
    ## 71        5        3        0            1        0             1             0
    ## 72        5        4        0            0        1             0             0
    ## 73        5        1        2            2        0             0             0
    ## 74        5        4        0            0        1             0             0
    ## 75        5        2        1            0        1             1             0
    ## 76        5        2        1            0        1             1             0
    ## 77        5        2        2            1        0             0             0
    ## 78        5        4        1            0        0             0             0
    ## 79        5        2        2            0        0             1             0
    ## 80        5        2        1            1        1             0             0
    ## 81        5        3        1            0        0             1             0
    ## 82        5        2        2            0        0             1             0
    ## 83        5        3        0            0        2             0             0
    ## 84        5        4        1            0        0             0             0
    ## 85        5        2        2            1        0             0             0
    ## 86        5        3        1            1        0             0             0
    ## 87        5        2        0            0        1             2             0
    ## 88        5        2        2            1        0             0             0
    ## 89        5        1        1            0        2             1             0
    ## 90        5        1        1            0        1             2             0
    ## 91        4        2        2            0        0             0             0
    ## 92        4        1        1            0        1             1             0
    ## 93        4        3        0            0        1             0             0
    ## 94        4        2        2            0        0             0             0
    ## 95        4        2        1            1        0             0             0
    ## 96        4        3        0            1        0             0             0
    ## 97        4        3        0            0        0             1             0
    ## 98        4        1        1            1        0             1             0
    ## 99        4        1        1            0        1             1             0
    ## 100       4        2        1            1        0             0             0
    ## 101       4        1        2            0        1             0             0
    ## 102       4        3        0            0        1             0             0
    ## 103       4        1        1            1        1             0             0
    ## 104       4        2        0            0        1             1             0
    ## 105       4        3        0            1        0             0             0
    ## 106       4        1        0            0        0             3             0
    ## 107       4        2        1            1        0             0             0
    ## 108       4        2        0            0        1             1             0
    ## 109       4        1        0            1        0             2             0
    ## 110       4        2        2            0        0             0             0
    ## 111       4        3        0            0        1             0             0
    ## 112       4        4        0            0        0             0             0
    ## 113       4        2        0            1        0             0             1
    ## 114       4        3        0            1        0             0             0
    ## 115       4        3        0            0        0             1             0
    ## 116       4        2        1            1        0             0             0
    ## 117       4        2        0            0        0             2             0
    ## 118       4        2        1            1        0             0             0
    ## 119       4        2        0            0        1             1             0
    ## 120       4        1        2            1        0             0             0
    ## 121       4        2        2            0        0             0             0
    ## 122       4        2        0            0        0             2             0
    ## 123       4        1        0            0        1             2             0
    ## 124       4        1        0            0        0             3             0
    ## 125       4        3        1            0        0             0             0
    ## 126       4        2        2            0        0             0             0
    ## 127       4        1        1            1        0             0             1
    ## 128       3        2        1            0        0             0             0
    ## 129       3        1        1            0        0             1             0
    ## 130       3        2        0            0        0             1             0
    ## 131       3        1        2            0        0             0             0
    ## 132       3        3        0            0        0             0             0
    ## 133       3        1        1            1        0             0             0
    ## 134       3        1        1            1        0             0             0
    ## 135       3        1        1            1        0             0             0
    ## 136       3        1        1            0        0             1             0
    ## 137       3        1        1            0        0             1             0
    ## 138       3        3        0            0        0             0             0
    ## 139       3        1        1            0        1             0             0
    ## 140       3        1        1            0        1             0             0
    ## 141       3        2        0            1        0             0             0
    ## 142       3        2        1            0        0             0             0
    ## 143       3        2        1            0        0             0             0
    ## 144       3        2        1            0        0             0             0
    ## 145       3        1        1            0        0             1             0
    ## 146       3        2        1            0        0             0             0
    ## 147       3        1        1            1        0             0             0
    ## 148       3        3        0            0        0             0             0
    ## 149       3        1        2            0        0             0             0
    ## 150       3        3        0            0        0             0             0
    ## 151       3        2        1            0        0             0             0
    ## 152       3        2        1            0        0             0             0
    ## 153       3        2        0            0        1             0             0
    ## 154       3        2        0            0        0             1             0
    ## 155       3        1        1            1        0             0             0
    ## 156       3        1        1            1        0             0             0
    ## 157       3        1        1            1        0             0             0
    ## 158       3        2        0            0        0             0             1
    ## 159       3        1        1            1        0             0             0
    ## 160       3        1        1            1        0             0             0
    ## 161       3        1        1            0        0             1             0
    ## 162       3        1        1            1        0             0             0
    ## 163       3        1        1            1        0             0             0
    ## 164       3        2        0            0        0             1             0
    ## 165       3        3        0            0        0             0             0
    ## 166       3        1        1            0        0             1             0
    ## 167       3        2        1            0        0             0             0
    ## 168       3        2        0            0        0             1             0
    ## 169       3        3        0            0        0             0             0
    ## 170       3        1        0            0        1             1             0
    ## 171       3        2        0            1        0             0             0
    ## 172       3        2        1            0        0             0             0
    ## 173       3        1        0            0        1             1             0
    ## 174       3        2        0            1        0             0             0
    ## 175       3        1        0            0        0             2             0
    ## 176       3        2        0            0        0             1             0
    ## 177       3        1        0            0        0             2             0
    ## 178       3        1        0            0        0             2             0
    ## 179       3        1        0            0        1             1             0
    ## 180       3        1        1            1        0             0             0
    ## 181       3        2        1            0        0             0             0
    ## 182       3        1        0            0        1             1             0
    ## 183       3        3        0            0        0             0             0
    ## 184       3        3        0            0        0             0             0
    ## 185       3        2        1            0        0             0             0
    ## 186       3        2        0            0        1             0             0
    ## 187       3        2        1            0        0             0             0
    ## 188       3        2        1            0        0             0             0
    ## 189       3        1        1            1        0             0             0
    ## 190       3        1        0            0        1             1             0
    ## 191       3        1        1            1        0             0             0
    ## 192       3        1        1            1        0             0             0
    ## 193       3        2        1            0        0             0             0
    ## 194       3        2        1            0        0             0             0
    ## 195       3        1        2            0        0             0             0
    ## 196       3        2        0            1        0             0             0
    ## 197       3        2        0            0        0             1             0
    ## 198       3        2        1            0        0             0             0
    ## 199       2        2        0            0        0             0             0
    ## 200       2        1        0            0        0             1             0
    ## 201       2        1        1            0        0             0             0
    ## 202       2        2        0            0        0             0             0
    ## 203       2        2        0            0        0             0             0
    ## 204       2        2        0            0        0             0             0
    ## 205       2        2        0            0        0             0             0
    ## 206       2        2        0            0        0             0             0
    ## 207       2        1        0            1        0             0             0
    ## 208       2        1        1            0        0             0             0
    ## 209       2        1        1            0        0             0             0
    ## 210       2        2        0            0        0             0             0
    ## 211       2        2        0            0        0             0             0
    ## 212       2        2        0            0        0             0             0
    ## 213       2        1        0            0        0             1             0
    ## 214       2        1        0            0        1             0             0
    ## 215       2        1        1            0        0             0             0
    ## 216       2        1        0            0        1             0             0
    ## 217       2        2        0            0        0             0             0
    ## 218       2        2        0            0        0             0             0
    ## 219       2        1        1            0        0             0             0
    ## 220       2        1        1            0        0             0             0
    ## 221       2        1        1            0        0             0             0
    ## 222       2        2        0            0        0             0             0
    ## 223       2        2        0            0        0             0             0
    ## 224       2        2        0            0        0             0             0
    ## 225       2        2        0            0        0             0             0
    ## 226       2        1        0            0        1             0             0
    ## 227       2        1        0            0        0             1             0
    ## 228       2        2        0            0        0             0             0
    ## 229       2        2        0            0        0             0             0
    ## 230       2        1        0            0        0             1             0
    ## 231       2        1        0            1        0             0             0
    ## 232       2        1        1            0        0             0             0
    ## 233       2        1        1            0        0             0             0
    ## 234       2        2        0            0        0             0             0
    ## 235       2        1        0            0        1             0             0
    ## 236       2        1        0            0        0             0             1
    ## 237       2        1        1            0        0             0             0
    ## 238       2        1        1            0        0             0             0
    ## 239       2        2        0            0        0             0             0
    ## 240       2        2        0            0        0             0             0
    ## 241       2        1        0            0        1             0             0
    ## 242       2        2        0            0        0             0             0
    ## 243       2        1        0            0        0             1             0
    ## 244       2        1        0            0        0             1             0
    ## 245       2        1        0            0        0             0             1
    ## 246       2        1        0            1        0             0             0
    ## 247       2        1        0            0        0             1             0
    ## 248       2        1        1            0        0             0             0
    ## 249       2        2        0            0        0             0             0
    ## 250       2        1        1            0        0             0             0
    ## 251       2        1        0            1        0             0             0
    ## 252       2        1        1            0        0             0             0
    ## 253       2        2        0            0        0             0             0
    ## 254       2        1        1            0        0             0             0
    ## 255       2        2        0            0        0             0             0
    ## 256       2        2        0            0        0             0             0
    ## 257       2        1        1            0        0             0             0
    ## 258       2        1        0            0        0             0             1
    ## 259       2        2        0            0        0             0             0
    ## 260       2        2        0            0        0             0             0
    ## 261       2        2        0            0        0             0             0
    ## 262       2        1        0            0        0             1             0
    ## 263       2        1        1            0        0             0             0
    ## 264       2        1        1            0        0             0             0
    ## 265       2        1        1            0        0             0             0
    ## 266       2        2        0            0        0             0             0
    ## 267       2        1        0            0        1             0             0
    ## 268       2        1        1            0        0             0             0
    ## 269       2        1        0            1        0             0             0
    ## 270       2        2        0            0        0             0             0
    ## 271       2        1        0            0        0             1             0
    ## 272       2        1        0            0        0             1             0
    ## 273       2        2        0            0        0             0             0
    ## 274       2        2        0            0        0             0             0
    ## 275       2        1        1            0        0             0             0
    ## 276       2        2        0            0        0             0             0
    ## 277       2        2        0            0        0             0             0
    ## 278       2        2        0            0        0             0             0
    ## 279       2        1        1            0        0             0             0
    ## 280       2        1        1            0        0             0             0
    ## 281       2        1        1            0        0             0             0
    ## 282       2        1        1            0        0             0             0
    ## 283       2        1        0            1        0             0             0
    ## 284       2        1        0            0        1             0             0
    ## 285       2        1        0            0        1             0             0
    ## 286       2        1        0            0        0             1             0
    ## 287       2        2        0            0        0             0             0
    ## 288       2        1        0            1        0             0             0
    ## 289       1        1        0            0        0             0             0
    ## 290       1        1        0            0        0             0             0
    ## 291       1        1        0            0        0             0             0
    ## 292       1        1        0            0        0             0             0
    ## 293       1        1        0            0        0             0             0
    ## 294       1        1        0            0        0             0             0
    ## 295       1        1        0            0        0             0             0
    ## 296       1        1        0            0        0             0             0
    ## 297       1        1        0            0        0             0             0
    ## 298       1        1        0            0        0             0             0
    ## 299       1        1        0            0        0             0             0
    ## 300       1        0        0            0        1             0             0
    ## 301       1        1        0            0        0             0             0
    ## 302       1        1        0            0        0             0             0
    ## 303       1        1        0            0        0             0             0
    ## 304       1        1        0            0        0             0             0
    ## 305       1        1        0            0        0             0             0
    ## 306       1        1        0            0        0             0             0
    ## 307       1        1        0            0        0             0             0
    ## 308       1        1        0            0        0             0             0
    ## 309       1        1        0            0        0             0             0
    ## 310       1        1        0            0        0             0             0
    ## 311       1        1        0            0        0             0             0
    ## 312       1        1        0            0        0             0             0
    ## 313       1        1        0            0        0             0             0
    ## 314       1        1        0            0        0             0             0
    ## 315       1        1        0            0        0             0             0
    ## 316       1        1        0            0        0             0             0
    ## 317       1        1        0            0        0             0             0
    ## 318       1        1        0            0        0             0             0
    ## 319       1        1        0            0        0             0             0
    ## 320       1        1        0            0        0             0             0
    ## 321       1        1        0            0        0             0             0
    ## 322       1        1        0            0        0             0             0
    ## 323       1        1        0            0        0             0             0
    ## 324       1        1        0            0        0             0             0
    ## 325       1        1        0            0        0             0             0
    ## 326       1        1        0            0        0             0             0
    ## 327       1        1        0            0        0             0             0
    ## 328       1        1        0            0        0             0             0
    ## 329       1        1        0            0        0             0             0
    ## 330       1        1        0            0        0             0             0
    ## 331       1        1        0            0        0             0             0
    ## 332       1        1        0            0        0             0             0
    ## 333       1        1        0            0        0             0             0
    ## 334       1        1        0            0        0             0             0
    ## 335       1        1        0            0        0             0             0
    ## 336       1        1        0            0        0             0             0
    ## 337       1        1        0            0        0             0             0
    ## 338       1        1        0            0        0             0             0
    ## 339       1        1        0            0        0             0             0
    ## 340       1        1        0            0        0             0             0
    ## 341       1        1        0            0        0             0             0
    ## 342       1        1        0            0        0             0             0
    ## 343       1        1        0            0        0             0             0
    ## 344       1        1        0            0        0             0             0
    ## 345       1        1        0            0        0             0             0
    ## 346       1        1        0            0        0             0             0
    ## 347       1        1        0            0        0             0             0
    ## 348       1        1        0            0        0             0             0
    ## 349       1        1        0            0        0             0             0
    ## 350       1        1        0            0        0             0             0
    ## 351       1        1        0            0        0             0             0
    ## 352       1        1        0            0        0             0             0
    ## 353       1        1        0            0        0             0             0
    ## 354       1        1        0            0        0             0             0
    ## 355       1        1        0            0        0             0             0
    ## 356       1        1        0            0        0             0             0
    ## 357       1        1        0            0        0             0             0
    ## 358       1        1        0            0        0             0             0
    ## 359       1        1        0            0        0             0             0
    ## 360       1        1        0            0        0             0             0
    ## 361       1        1        0            0        0             0             0
    ## 362       1        1        0            0        0             0             0
    ## 363       1        1        0            0        0             0             0
    ## 364       1        1        0            0        0             0             0
    ## 365       1        1        0            0        0             0             0
    ## 366       1        1        0            0        0             0             0
    ## 367       1        1        0            0        0             0             0
    ## 368       1        1        0            0        0             0             0
    ## 369       1        0        0            0        1             0             0
    ## 370       1        1        0            0        0             0             0
    ## 371       1        1        0            0        0             0             0
    ## 372       1        1        0            0        0             0             0
    ## 373       1        1        0            0        0             0             0
    ## 374       1        1        0            0        0             0             0
    ## 375       1        1        0            0        0             0             0
    ## 376       1        1        0            0        0             0             0
    ## 377       1        1        0            0        0             0             0
    ## 378       1        1        0            0        0             0             0
    ## 379       1        1        0            0        0             0             0
    ## 380       1        1        0            0        0             0             0
    ## 381       1        1        0            0        0             0             0
    ## 382       1        1        0            0        0             0             0
    ## 383       1        1        0            0        0             0             0
    ## 384       1        1        0            0        0             0             0
    ## 385       1        1        0            0        0             0             0
    ## 386       1        1        0            0        0             0             0
    ## 387       1        1        0            0        0             0             0
    ## 388       1        1        0            0        0             0             0
    ## 389       1        1        0            0        0             0             0
    ## 390       1        1        0            0        0             0             0
    ## 391       1        1        0            0        0             0             0
    ## 392       1        1        0            0        0             0             0
    ## 393       1        1        0            0        0             0             0
    ## 394       1        1        0            0        0             0             0
    ## 395       1        1        0            0        0             0             0
    ## 396       1        1        0            0        0             0             0
    ## 397       1        1        0            0        0             0             0
    ## 398       1        1        0            0        0             0             0
    ## 399       1        1        0            0        0             0             0
    ## 400       1        1        0            0        0             0             0
    ## 401       1        1        0            0        0             0             0
    ## 402       1        1        0            0        0             0             0
    ## 403       1        1        0            0        0             0             0
    ##     pct_Tier1a pct_Tier1b pct_Tier1c_MS2 pct_Tier1d pct_Tier2_below
    ## 1         42.1       47.4            5.3        0.0             5.3
    ## 2         44.4       44.4            5.6        0.0             0.0
    ## 3         25.0       37.5           31.2        6.2             0.0
    ## 4         40.0       40.0           20.0        0.0             0.0
    ## 5         57.1       35.7            7.1        0.0             0.0
    ## 6         38.5       53.8            0.0        0.0             7.7
    ## 7         46.2       23.1           30.8        0.0             0.0
    ## 8         53.8       38.5            7.7        0.0             0.0
    ## 9         23.1       23.1           23.1        7.7            23.1
    ## 10        41.7       50.0            0.0        0.0             8.3
    ## 11        33.3       25.0           41.7        0.0             0.0
    ## 12        25.0       25.0           33.3        8.3             0.0
    ## 13        33.3       16.7           33.3        0.0             0.0
    ## 14        50.0       33.3           16.7        0.0             0.0
    ## 15         8.3       33.3           58.3        0.0             0.0
    ## 16        72.7        9.1            0.0        9.1             0.0
    ## 17        54.5       36.4            0.0        0.0             0.0
    ## 18        40.0       40.0           20.0        0.0             0.0
    ## 19        20.0       10.0            0.0       30.0            40.0
    ## 20        30.0       10.0            0.0       20.0            30.0
    ## 21        60.0       20.0            0.0       10.0             0.0
    ## 22        33.3       55.6            0.0        0.0            11.1
    ## 23        33.3       33.3           33.3        0.0             0.0
    ## 24        22.2       11.1           11.1       33.3            22.2
    ## 25        44.4       11.1           22.2        0.0            22.2
    ## 26        22.2       22.2           55.6        0.0             0.0
    ## 27        44.4       44.4            0.0        0.0            11.1
    ## 28        87.5       12.5            0.0        0.0             0.0
    ## 29        25.0        0.0            0.0       50.0            25.0
    ## 30        37.5       12.5            0.0       25.0            25.0
    ## 31        25.0       37.5           37.5        0.0             0.0
    ## 32        50.0       12.5           37.5        0.0             0.0
    ## 33        37.5       12.5           50.0        0.0             0.0
    ## 34        37.5       12.5            0.0       12.5            37.5
    ## 35        12.5       50.0           37.5        0.0             0.0
    ## 36        25.0        0.0            0.0       12.5            62.5
    ## 37        25.0       37.5           37.5        0.0             0.0
    ## 38        42.9       42.9           14.3        0.0             0.0
    ## 39        28.6       14.3           28.6        0.0            28.6
    ## 40        42.9       14.3           14.3       28.6             0.0
    ## 41        28.6        0.0            0.0       42.9            28.6
    ## 42        28.6        0.0            0.0       28.6            42.9
    ## 43        71.4       28.6            0.0        0.0             0.0
    ## 44        42.9       42.9           14.3        0.0             0.0
    ## 45        28.6       14.3            0.0       28.6            28.6
    ## 46        85.7       14.3            0.0        0.0             0.0
    ## 47        57.1       14.3           28.6        0.0             0.0
    ## 48        57.1       28.6           14.3        0.0             0.0
    ## 49        33.3       16.7           50.0        0.0             0.0
    ## 50        50.0       16.7            0.0       33.3             0.0
    ## 51        16.7       50.0           33.3        0.0             0.0
    ## 52        50.0       50.0            0.0        0.0             0.0
    ## 53        50.0        0.0           16.7       16.7            16.7
    ## 54        33.3       50.0            0.0        0.0            16.7
    ## 55        33.3       50.0           16.7        0.0             0.0
    ## 56        50.0       50.0            0.0        0.0             0.0
    ## 57        33.3       33.3            0.0        0.0            33.3
    ## 58        33.3       50.0           16.7        0.0             0.0
    ## 59        16.7       16.7           50.0        0.0            16.7
    ## 60        16.7       16.7            0.0        0.0            66.7
    ## 61        16.7       16.7            0.0       16.7            33.3
    ## 62        66.7        0.0            0.0        0.0            33.3
    ## 63        20.0       20.0           60.0        0.0             0.0
    ## 64        20.0       20.0            0.0       60.0             0.0
    ## 65        60.0       40.0            0.0        0.0             0.0
    ## 66        20.0       40.0            0.0        0.0            40.0
    ## 67        60.0       40.0            0.0        0.0             0.0
    ## 68        40.0       20.0            0.0        0.0            40.0
    ## 69        80.0        0.0           20.0        0.0             0.0
    ## 70        40.0        0.0            0.0       20.0            40.0
    ## 71        60.0        0.0           20.0        0.0            20.0
    ## 72        80.0        0.0            0.0       20.0             0.0
    ## 73        20.0       40.0           40.0        0.0             0.0
    ## 74        80.0        0.0            0.0       20.0             0.0
    ## 75        40.0       20.0            0.0       20.0            20.0
    ## 76        40.0       20.0            0.0       20.0            20.0
    ## 77        40.0       40.0           20.0        0.0             0.0
    ## 78        80.0       20.0            0.0        0.0             0.0
    ## 79        40.0       40.0            0.0        0.0            20.0
    ## 80        40.0       20.0           20.0       20.0             0.0
    ## 81        60.0       20.0            0.0        0.0            20.0
    ## 82        40.0       40.0            0.0        0.0            20.0
    ## 83        60.0        0.0            0.0       40.0             0.0
    ## 84        80.0       20.0            0.0        0.0             0.0
    ## 85        40.0       40.0           20.0        0.0             0.0
    ## 86        60.0       20.0           20.0        0.0             0.0
    ## 87        40.0        0.0            0.0       20.0            40.0
    ## 88        40.0       40.0           20.0        0.0             0.0
    ## 89        20.0       20.0            0.0       40.0            20.0
    ## 90        20.0       20.0            0.0       20.0            40.0
    ## 91        50.0       50.0            0.0        0.0             0.0
    ## 92        25.0       25.0            0.0       25.0            25.0
    ## 93        75.0        0.0            0.0       25.0             0.0
    ## 94        50.0       50.0            0.0        0.0             0.0
    ## 95        50.0       25.0           25.0        0.0             0.0
    ## 96        75.0        0.0           25.0        0.0             0.0
    ## 97        75.0        0.0            0.0        0.0            25.0
    ## 98        25.0       25.0           25.0        0.0            25.0
    ## 99        25.0       25.0            0.0       25.0            25.0
    ## 100       50.0       25.0           25.0        0.0             0.0
    ## 101       25.0       50.0            0.0       25.0             0.0
    ## 102       75.0        0.0            0.0       25.0             0.0
    ## 103       25.0       25.0           25.0       25.0             0.0
    ## 104       50.0        0.0            0.0       25.0            25.0
    ## 105       75.0        0.0           25.0        0.0             0.0
    ## 106       25.0        0.0            0.0        0.0            75.0
    ## 107       50.0       25.0           25.0        0.0             0.0
    ## 108       50.0        0.0            0.0       25.0            25.0
    ## 109       25.0        0.0           25.0        0.0            50.0
    ## 110       50.0       50.0            0.0        0.0             0.0
    ## 111       75.0        0.0            0.0       25.0             0.0
    ## 112      100.0        0.0            0.0        0.0             0.0
    ## 113       50.0        0.0           25.0        0.0             0.0
    ## 114       75.0        0.0           25.0        0.0             0.0
    ## 115       75.0        0.0            0.0        0.0            25.0
    ## 116       50.0       25.0           25.0        0.0             0.0
    ## 117       50.0        0.0            0.0        0.0            50.0
    ## 118       50.0       25.0           25.0        0.0             0.0
    ## 119       50.0        0.0            0.0       25.0            25.0
    ## 120       25.0       50.0           25.0        0.0             0.0
    ## 121       50.0       50.0            0.0        0.0             0.0
    ## 122       50.0        0.0            0.0        0.0            50.0
    ## 123       25.0        0.0            0.0       25.0            50.0
    ## 124       25.0        0.0            0.0        0.0            75.0
    ## 125       75.0       25.0            0.0        0.0             0.0
    ## 126       50.0       50.0            0.0        0.0             0.0
    ## 127       25.0       25.0           25.0        0.0             0.0
    ## 128       66.7       33.3            0.0        0.0             0.0
    ## 129       33.3       33.3            0.0        0.0            33.3
    ## 130       66.7        0.0            0.0        0.0            33.3
    ## 131       33.3       66.7            0.0        0.0             0.0
    ## 132      100.0        0.0            0.0        0.0             0.0
    ## 133       33.3       33.3           33.3        0.0             0.0
    ## 134       33.3       33.3           33.3        0.0             0.0
    ## 135       33.3       33.3           33.3        0.0             0.0
    ## 136       33.3       33.3            0.0        0.0            33.3
    ## 137       33.3       33.3            0.0        0.0            33.3
    ## 138      100.0        0.0            0.0        0.0             0.0
    ## 139       33.3       33.3            0.0       33.3             0.0
    ## 140       33.3       33.3            0.0       33.3             0.0
    ## 141       66.7        0.0           33.3        0.0             0.0
    ## 142       66.7       33.3            0.0        0.0             0.0
    ## 143       66.7       33.3            0.0        0.0             0.0
    ## 144       66.7       33.3            0.0        0.0             0.0
    ## 145       33.3       33.3            0.0        0.0            33.3
    ## 146       66.7       33.3            0.0        0.0             0.0
    ## 147       33.3       33.3           33.3        0.0             0.0
    ## 148      100.0        0.0            0.0        0.0             0.0
    ## 149       33.3       66.7            0.0        0.0             0.0
    ## 150      100.0        0.0            0.0        0.0             0.0
    ## 151       66.7       33.3            0.0        0.0             0.0
    ## 152       66.7       33.3            0.0        0.0             0.0
    ## 153       66.7        0.0            0.0       33.3             0.0
    ## 154       66.7        0.0            0.0        0.0            33.3
    ## 155       33.3       33.3           33.3        0.0             0.0
    ## 156       33.3       33.3           33.3        0.0             0.0
    ## 157       33.3       33.3           33.3        0.0             0.0
    ## 158       66.7        0.0            0.0        0.0             0.0
    ## 159       33.3       33.3           33.3        0.0             0.0
    ## 160       33.3       33.3           33.3        0.0             0.0
    ## 161       33.3       33.3            0.0        0.0            33.3
    ## 162       33.3       33.3           33.3        0.0             0.0
    ## 163       33.3       33.3           33.3        0.0             0.0
    ## 164       66.7        0.0            0.0        0.0            33.3
    ## 165      100.0        0.0            0.0        0.0             0.0
    ## 166       33.3       33.3            0.0        0.0            33.3
    ## 167       66.7       33.3            0.0        0.0             0.0
    ## 168       66.7        0.0            0.0        0.0            33.3
    ## 169      100.0        0.0            0.0        0.0             0.0
    ## 170       33.3        0.0            0.0       33.3            33.3
    ## 171       66.7        0.0           33.3        0.0             0.0
    ## 172       66.7       33.3            0.0        0.0             0.0
    ## 173       33.3        0.0            0.0       33.3            33.3
    ## 174       66.7        0.0           33.3        0.0             0.0
    ## 175       33.3        0.0            0.0        0.0            66.7
    ## 176       66.7        0.0            0.0        0.0            33.3
    ## 177       33.3        0.0            0.0        0.0            66.7
    ## 178       33.3        0.0            0.0        0.0            66.7
    ## 179       33.3        0.0            0.0       33.3            33.3
    ## 180       33.3       33.3           33.3        0.0             0.0
    ## 181       66.7       33.3            0.0        0.0             0.0
    ## 182       33.3        0.0            0.0       33.3            33.3
    ## 183      100.0        0.0            0.0        0.0             0.0
    ## 184      100.0        0.0            0.0        0.0             0.0
    ## 185       66.7       33.3            0.0        0.0             0.0
    ## 186       66.7        0.0            0.0       33.3             0.0
    ## 187       66.7       33.3            0.0        0.0             0.0
    ## 188       66.7       33.3            0.0        0.0             0.0
    ## 189       33.3       33.3           33.3        0.0             0.0
    ## 190       33.3        0.0            0.0       33.3            33.3
    ## 191       33.3       33.3           33.3        0.0             0.0
    ## 192       33.3       33.3           33.3        0.0             0.0
    ## 193       66.7       33.3            0.0        0.0             0.0
    ## 194       66.7       33.3            0.0        0.0             0.0
    ## 195       33.3       66.7            0.0        0.0             0.0
    ## 196       66.7        0.0           33.3        0.0             0.0
    ## 197       66.7        0.0            0.0        0.0            33.3
    ## 198       66.7       33.3            0.0        0.0             0.0
    ## 199      100.0        0.0            0.0        0.0             0.0
    ## 200       50.0        0.0            0.0        0.0            50.0
    ## 201       50.0       50.0            0.0        0.0             0.0
    ## 202      100.0        0.0            0.0        0.0             0.0
    ## 203      100.0        0.0            0.0        0.0             0.0
    ## 204      100.0        0.0            0.0        0.0             0.0
    ## 205      100.0        0.0            0.0        0.0             0.0
    ## 206      100.0        0.0            0.0        0.0             0.0
    ## 207       50.0        0.0           50.0        0.0             0.0
    ## 208       50.0       50.0            0.0        0.0             0.0
    ## 209       50.0       50.0            0.0        0.0             0.0
    ## 210      100.0        0.0            0.0        0.0             0.0
    ## 211      100.0        0.0            0.0        0.0             0.0
    ## 212      100.0        0.0            0.0        0.0             0.0
    ## 213       50.0        0.0            0.0        0.0            50.0
    ## 214       50.0        0.0            0.0       50.0             0.0
    ## 215       50.0       50.0            0.0        0.0             0.0
    ## 216       50.0        0.0            0.0       50.0             0.0
    ## 217      100.0        0.0            0.0        0.0             0.0
    ## 218      100.0        0.0            0.0        0.0             0.0
    ## 219       50.0       50.0            0.0        0.0             0.0
    ## 220       50.0       50.0            0.0        0.0             0.0
    ## 221       50.0       50.0            0.0        0.0             0.0
    ## 222      100.0        0.0            0.0        0.0             0.0
    ## 223      100.0        0.0            0.0        0.0             0.0
    ## 224      100.0        0.0            0.0        0.0             0.0
    ## 225      100.0        0.0            0.0        0.0             0.0
    ## 226       50.0        0.0            0.0       50.0             0.0
    ## 227       50.0        0.0            0.0        0.0            50.0
    ## 228      100.0        0.0            0.0        0.0             0.0
    ## 229      100.0        0.0            0.0        0.0             0.0
    ## 230       50.0        0.0            0.0        0.0            50.0
    ## 231       50.0        0.0           50.0        0.0             0.0
    ## 232       50.0       50.0            0.0        0.0             0.0
    ## 233       50.0       50.0            0.0        0.0             0.0
    ## 234      100.0        0.0            0.0        0.0             0.0
    ## 235       50.0        0.0            0.0       50.0             0.0
    ## 236       50.0        0.0            0.0        0.0             0.0
    ## 237       50.0       50.0            0.0        0.0             0.0
    ## 238       50.0       50.0            0.0        0.0             0.0
    ## 239      100.0        0.0            0.0        0.0             0.0
    ## 240      100.0        0.0            0.0        0.0             0.0
    ## 241       50.0        0.0            0.0       50.0             0.0
    ## 242      100.0        0.0            0.0        0.0             0.0
    ## 243       50.0        0.0            0.0        0.0            50.0
    ## 244       50.0        0.0            0.0        0.0            50.0
    ## 245       50.0        0.0            0.0        0.0             0.0
    ## 246       50.0        0.0           50.0        0.0             0.0
    ## 247       50.0        0.0            0.0        0.0            50.0
    ## 248       50.0       50.0            0.0        0.0             0.0
    ## 249      100.0        0.0            0.0        0.0             0.0
    ## 250       50.0       50.0            0.0        0.0             0.0
    ## 251       50.0        0.0           50.0        0.0             0.0
    ## 252       50.0       50.0            0.0        0.0             0.0
    ## 253      100.0        0.0            0.0        0.0             0.0
    ## 254       50.0       50.0            0.0        0.0             0.0
    ## 255      100.0        0.0            0.0        0.0             0.0
    ## 256      100.0        0.0            0.0        0.0             0.0
    ## 257       50.0       50.0            0.0        0.0             0.0
    ## 258       50.0        0.0            0.0        0.0             0.0
    ## 259      100.0        0.0            0.0        0.0             0.0
    ## 260      100.0        0.0            0.0        0.0             0.0
    ## 261      100.0        0.0            0.0        0.0             0.0
    ## 262       50.0        0.0            0.0        0.0            50.0
    ## 263       50.0       50.0            0.0        0.0             0.0
    ## 264       50.0       50.0            0.0        0.0             0.0
    ## 265       50.0       50.0            0.0        0.0             0.0
    ## 266      100.0        0.0            0.0        0.0             0.0
    ## 267       50.0        0.0            0.0       50.0             0.0
    ## 268       50.0       50.0            0.0        0.0             0.0
    ## 269       50.0        0.0           50.0        0.0             0.0
    ## 270      100.0        0.0            0.0        0.0             0.0
    ## 271       50.0        0.0            0.0        0.0            50.0
    ## 272       50.0        0.0            0.0        0.0            50.0
    ## 273      100.0        0.0            0.0        0.0             0.0
    ## 274      100.0        0.0            0.0        0.0             0.0
    ## 275       50.0       50.0            0.0        0.0             0.0
    ## 276      100.0        0.0            0.0        0.0             0.0
    ## 277      100.0        0.0            0.0        0.0             0.0
    ## 278      100.0        0.0            0.0        0.0             0.0
    ## 279       50.0       50.0            0.0        0.0             0.0
    ## 280       50.0       50.0            0.0        0.0             0.0
    ## 281       50.0       50.0            0.0        0.0             0.0
    ## 282       50.0       50.0            0.0        0.0             0.0
    ## 283       50.0        0.0           50.0        0.0             0.0
    ## 284       50.0        0.0            0.0       50.0             0.0
    ## 285       50.0        0.0            0.0       50.0             0.0
    ## 286       50.0        0.0            0.0        0.0            50.0
    ## 287      100.0        0.0            0.0        0.0             0.0
    ## 288       50.0        0.0           50.0        0.0             0.0
    ## 289      100.0        0.0            0.0        0.0             0.0
    ## 290      100.0        0.0            0.0        0.0             0.0
    ## 291      100.0        0.0            0.0        0.0             0.0
    ## 292      100.0        0.0            0.0        0.0             0.0
    ## 293      100.0        0.0            0.0        0.0             0.0
    ## 294      100.0        0.0            0.0        0.0             0.0
    ## 295      100.0        0.0            0.0        0.0             0.0
    ## 296      100.0        0.0            0.0        0.0             0.0
    ## 297      100.0        0.0            0.0        0.0             0.0
    ## 298      100.0        0.0            0.0        0.0             0.0
    ## 299      100.0        0.0            0.0        0.0             0.0
    ## 300        0.0        0.0            0.0      100.0             0.0
    ## 301      100.0        0.0            0.0        0.0             0.0
    ## 302      100.0        0.0            0.0        0.0             0.0
    ## 303      100.0        0.0            0.0        0.0             0.0
    ## 304      100.0        0.0            0.0        0.0             0.0
    ## 305      100.0        0.0            0.0        0.0             0.0
    ## 306      100.0        0.0            0.0        0.0             0.0
    ## 307      100.0        0.0            0.0        0.0             0.0
    ## 308      100.0        0.0            0.0        0.0             0.0
    ## 309      100.0        0.0            0.0        0.0             0.0
    ## 310      100.0        0.0            0.0        0.0             0.0
    ## 311      100.0        0.0            0.0        0.0             0.0
    ## 312      100.0        0.0            0.0        0.0             0.0
    ## 313      100.0        0.0            0.0        0.0             0.0
    ## 314      100.0        0.0            0.0        0.0             0.0
    ## 315      100.0        0.0            0.0        0.0             0.0
    ## 316      100.0        0.0            0.0        0.0             0.0
    ## 317      100.0        0.0            0.0        0.0             0.0
    ## 318      100.0        0.0            0.0        0.0             0.0
    ## 319      100.0        0.0            0.0        0.0             0.0
    ## 320      100.0        0.0            0.0        0.0             0.0
    ## 321      100.0        0.0            0.0        0.0             0.0
    ## 322      100.0        0.0            0.0        0.0             0.0
    ## 323      100.0        0.0            0.0        0.0             0.0
    ## 324      100.0        0.0            0.0        0.0             0.0
    ## 325      100.0        0.0            0.0        0.0             0.0
    ## 326      100.0        0.0            0.0        0.0             0.0
    ## 327      100.0        0.0            0.0        0.0             0.0
    ## 328      100.0        0.0            0.0        0.0             0.0
    ## 329      100.0        0.0            0.0        0.0             0.0
    ## 330      100.0        0.0            0.0        0.0             0.0
    ## 331      100.0        0.0            0.0        0.0             0.0
    ## 332      100.0        0.0            0.0        0.0             0.0
    ## 333      100.0        0.0            0.0        0.0             0.0
    ## 334      100.0        0.0            0.0        0.0             0.0
    ## 335      100.0        0.0            0.0        0.0             0.0
    ## 336      100.0        0.0            0.0        0.0             0.0
    ## 337      100.0        0.0            0.0        0.0             0.0
    ## 338      100.0        0.0            0.0        0.0             0.0
    ## 339      100.0        0.0            0.0        0.0             0.0
    ## 340      100.0        0.0            0.0        0.0             0.0
    ## 341      100.0        0.0            0.0        0.0             0.0
    ## 342      100.0        0.0            0.0        0.0             0.0
    ## 343      100.0        0.0            0.0        0.0             0.0
    ## 344      100.0        0.0            0.0        0.0             0.0
    ## 345      100.0        0.0            0.0        0.0             0.0
    ## 346      100.0        0.0            0.0        0.0             0.0
    ## 347      100.0        0.0            0.0        0.0             0.0
    ## 348      100.0        0.0            0.0        0.0             0.0
    ## 349      100.0        0.0            0.0        0.0             0.0
    ## 350      100.0        0.0            0.0        0.0             0.0
    ## 351      100.0        0.0            0.0        0.0             0.0
    ## 352      100.0        0.0            0.0        0.0             0.0
    ## 353      100.0        0.0            0.0        0.0             0.0
    ## 354      100.0        0.0            0.0        0.0             0.0
    ## 355      100.0        0.0            0.0        0.0             0.0
    ## 356      100.0        0.0            0.0        0.0             0.0
    ## 357      100.0        0.0            0.0        0.0             0.0
    ## 358      100.0        0.0            0.0        0.0             0.0
    ## 359      100.0        0.0            0.0        0.0             0.0
    ## 360      100.0        0.0            0.0        0.0             0.0
    ## 361      100.0        0.0            0.0        0.0             0.0
    ## 362      100.0        0.0            0.0        0.0             0.0
    ## 363      100.0        0.0            0.0        0.0             0.0
    ## 364      100.0        0.0            0.0        0.0             0.0
    ## 365      100.0        0.0            0.0        0.0             0.0
    ## 366      100.0        0.0            0.0        0.0             0.0
    ## 367      100.0        0.0            0.0        0.0             0.0
    ## 368      100.0        0.0            0.0        0.0             0.0
    ## 369        0.0        0.0            0.0      100.0             0.0
    ## 370      100.0        0.0            0.0        0.0             0.0
    ## 371      100.0        0.0            0.0        0.0             0.0
    ## 372      100.0        0.0            0.0        0.0             0.0
    ## 373      100.0        0.0            0.0        0.0             0.0
    ## 374      100.0        0.0            0.0        0.0             0.0
    ## 375      100.0        0.0            0.0        0.0             0.0
    ## 376      100.0        0.0            0.0        0.0             0.0
    ## 377      100.0        0.0            0.0        0.0             0.0
    ## 378      100.0        0.0            0.0        0.0             0.0
    ## 379      100.0        0.0            0.0        0.0             0.0
    ## 380      100.0        0.0            0.0        0.0             0.0
    ## 381      100.0        0.0            0.0        0.0             0.0
    ## 382      100.0        0.0            0.0        0.0             0.0
    ## 383      100.0        0.0            0.0        0.0             0.0
    ## 384      100.0        0.0            0.0        0.0             0.0
    ## 385      100.0        0.0            0.0        0.0             0.0
    ## 386      100.0        0.0            0.0        0.0             0.0
    ## 387      100.0        0.0            0.0        0.0             0.0
    ## 388      100.0        0.0            0.0        0.0             0.0
    ## 389      100.0        0.0            0.0        0.0             0.0
    ## 390      100.0        0.0            0.0        0.0             0.0
    ## 391      100.0        0.0            0.0        0.0             0.0
    ## 392      100.0        0.0            0.0        0.0             0.0
    ## 393      100.0        0.0            0.0        0.0             0.0
    ## 394      100.0        0.0            0.0        0.0             0.0
    ## 395      100.0        0.0            0.0        0.0             0.0
    ## 396      100.0        0.0            0.0        0.0             0.0
    ## 397      100.0        0.0            0.0        0.0             0.0
    ## 398      100.0        0.0            0.0        0.0             0.0
    ## 399      100.0        0.0            0.0        0.0             0.0
    ## 400      100.0        0.0            0.0        0.0             0.0
    ## 401      100.0        0.0            0.0        0.0             0.0
    ## 402      100.0        0.0            0.0        0.0             0.0
    ## 403      100.0        0.0            0.0        0.0             0.0
    ##     pct_Tier2_above
    ## 1               0.0
    ## 2               5.6
    ## 3               0.0
    ## 4               0.0
    ## 5               0.0
    ## 6               0.0
    ## 7               0.0
    ## 8               0.0
    ## 9               0.0
    ## 10              0.0
    ## 11              0.0
    ## 12              8.3
    ## 13             16.7
    ## 14              0.0
    ## 15              0.0
    ## 16              9.1
    ## 17              9.1
    ## 18              0.0
    ## 19              0.0
    ## 20             10.0
    ## 21             10.0
    ## 22              0.0
    ## 23              0.0
    ## 24              0.0
    ## 25              0.0
    ## 26              0.0
    ## 27              0.0
    ## 28              0.0
    ## 29              0.0
    ## 30              0.0
    ## 31              0.0
    ## 32              0.0
    ## 33              0.0
    ## 34              0.0
    ## 35              0.0
    ## 36              0.0
    ## 37              0.0
    ## 38              0.0
    ## 39              0.0
    ## 40              0.0
    ## 41              0.0
    ## 42              0.0
    ## 43              0.0
    ## 44              0.0
    ## 45              0.0
    ## 46              0.0
    ## 47              0.0
    ## 48              0.0
    ## 49              0.0
    ## 50              0.0
    ## 51              0.0
    ## 52              0.0
    ## 53              0.0
    ## 54              0.0
    ## 55              0.0
    ## 56              0.0
    ## 57              0.0
    ## 58              0.0
    ## 59              0.0
    ## 60              0.0
    ## 61             16.7
    ## 62              0.0
    ## 63              0.0
    ## 64              0.0
    ## 65              0.0
    ## 66              0.0
    ## 67              0.0
    ## 68              0.0
    ## 69              0.0
    ## 70              0.0
    ## 71              0.0
    ## 72              0.0
    ## 73              0.0
    ## 74              0.0
    ## 75              0.0
    ## 76              0.0
    ## 77              0.0
    ## 78              0.0
    ## 79              0.0
    ## 80              0.0
    ## 81              0.0
    ## 82              0.0
    ## 83              0.0
    ## 84              0.0
    ## 85              0.0
    ## 86              0.0
    ## 87              0.0
    ## 88              0.0
    ## 89              0.0
    ## 90              0.0
    ## 91              0.0
    ## 92              0.0
    ## 93              0.0
    ## 94              0.0
    ## 95              0.0
    ## 96              0.0
    ## 97              0.0
    ## 98              0.0
    ## 99              0.0
    ## 100             0.0
    ## 101             0.0
    ## 102             0.0
    ## 103             0.0
    ## 104             0.0
    ## 105             0.0
    ## 106             0.0
    ## 107             0.0
    ## 108             0.0
    ## 109             0.0
    ## 110             0.0
    ## 111             0.0
    ## 112             0.0
    ## 113            25.0
    ## 114             0.0
    ## 115             0.0
    ## 116             0.0
    ## 117             0.0
    ## 118             0.0
    ## 119             0.0
    ## 120             0.0
    ## 121             0.0
    ## 122             0.0
    ## 123             0.0
    ## 124             0.0
    ## 125             0.0
    ## 126             0.0
    ## 127            25.0
    ## 128             0.0
    ## 129             0.0
    ## 130             0.0
    ## 131             0.0
    ## 132             0.0
    ## 133             0.0
    ## 134             0.0
    ## 135             0.0
    ## 136             0.0
    ## 137             0.0
    ## 138             0.0
    ## 139             0.0
    ## 140             0.0
    ## 141             0.0
    ## 142             0.0
    ## 143             0.0
    ## 144             0.0
    ## 145             0.0
    ## 146             0.0
    ## 147             0.0
    ## 148             0.0
    ## 149             0.0
    ## 150             0.0
    ## 151             0.0
    ## 152             0.0
    ## 153             0.0
    ## 154             0.0
    ## 155             0.0
    ## 156             0.0
    ## 157             0.0
    ## 158            33.3
    ## 159             0.0
    ## 160             0.0
    ## 161             0.0
    ## 162             0.0
    ## 163             0.0
    ## 164             0.0
    ## 165             0.0
    ## 166             0.0
    ## 167             0.0
    ## 168             0.0
    ## 169             0.0
    ## 170             0.0
    ## 171             0.0
    ## 172             0.0
    ## 173             0.0
    ## 174             0.0
    ## 175             0.0
    ## 176             0.0
    ## 177             0.0
    ## 178             0.0
    ## 179             0.0
    ## 180             0.0
    ## 181             0.0
    ## 182             0.0
    ## 183             0.0
    ## 184             0.0
    ## 185             0.0
    ## 186             0.0
    ## 187             0.0
    ## 188             0.0
    ## 189             0.0
    ## 190             0.0
    ## 191             0.0
    ## 192             0.0
    ## 193             0.0
    ## 194             0.0
    ## 195             0.0
    ## 196             0.0
    ## 197             0.0
    ## 198             0.0
    ## 199             0.0
    ## 200             0.0
    ## 201             0.0
    ## 202             0.0
    ## 203             0.0
    ## 204             0.0
    ## 205             0.0
    ## 206             0.0
    ## 207             0.0
    ## 208             0.0
    ## 209             0.0
    ## 210             0.0
    ## 211             0.0
    ## 212             0.0
    ## 213             0.0
    ## 214             0.0
    ## 215             0.0
    ## 216             0.0
    ## 217             0.0
    ## 218             0.0
    ## 219             0.0
    ## 220             0.0
    ## 221             0.0
    ## 222             0.0
    ## 223             0.0
    ## 224             0.0
    ## 225             0.0
    ## 226             0.0
    ## 227             0.0
    ## 228             0.0
    ## 229             0.0
    ## 230             0.0
    ## 231             0.0
    ## 232             0.0
    ## 233             0.0
    ## 234             0.0
    ## 235             0.0
    ## 236            50.0
    ## 237             0.0
    ## 238             0.0
    ## 239             0.0
    ## 240             0.0
    ## 241             0.0
    ## 242             0.0
    ## 243             0.0
    ## 244             0.0
    ## 245            50.0
    ## 246             0.0
    ## 247             0.0
    ## 248             0.0
    ## 249             0.0
    ## 250             0.0
    ## 251             0.0
    ## 252             0.0
    ## 253             0.0
    ## 254             0.0
    ## 255             0.0
    ## 256             0.0
    ## 257             0.0
    ## 258            50.0
    ## 259             0.0
    ## 260             0.0
    ## 261             0.0
    ## 262             0.0
    ## 263             0.0
    ## 264             0.0
    ## 265             0.0
    ## 266             0.0
    ## 267             0.0
    ## 268             0.0
    ## 269             0.0
    ## 270             0.0
    ## 271             0.0
    ## 272             0.0
    ## 273             0.0
    ## 274             0.0
    ## 275             0.0
    ## 276             0.0
    ## 277             0.0
    ## 278             0.0
    ## 279             0.0
    ## 280             0.0
    ## 281             0.0
    ## 282             0.0
    ## 283             0.0
    ## 284             0.0
    ## 285             0.0
    ## 286             0.0
    ## 287             0.0
    ## 288             0.0
    ## 289             0.0
    ## 290             0.0
    ## 291             0.0
    ## 292             0.0
    ## 293             0.0
    ## 294             0.0
    ## 295             0.0
    ## 296             0.0
    ## 297             0.0
    ## 298             0.0
    ## 299             0.0
    ## 300             0.0
    ## 301             0.0
    ## 302             0.0
    ## 303             0.0
    ## 304             0.0
    ## 305             0.0
    ## 306             0.0
    ## 307             0.0
    ## 308             0.0
    ## 309             0.0
    ## 310             0.0
    ## 311             0.0
    ## 312             0.0
    ## 313             0.0
    ## 314             0.0
    ## 315             0.0
    ## 316             0.0
    ## 317             0.0
    ## 318             0.0
    ## 319             0.0
    ## 320             0.0
    ## 321             0.0
    ## 322             0.0
    ## 323             0.0
    ## 324             0.0
    ## 325             0.0
    ## 326             0.0
    ## 327             0.0
    ## 328             0.0
    ## 329             0.0
    ## 330             0.0
    ## 331             0.0
    ## 332             0.0
    ## 333             0.0
    ## 334             0.0
    ## 335             0.0
    ## 336             0.0
    ## 337             0.0
    ## 338             0.0
    ## 339             0.0
    ## 340             0.0
    ## 341             0.0
    ## 342             0.0
    ## 343             0.0
    ## 344             0.0
    ## 345             0.0
    ## 346             0.0
    ## 347             0.0
    ## 348             0.0
    ## 349             0.0
    ## 350             0.0
    ## 351             0.0
    ## 352             0.0
    ## 353             0.0
    ## 354             0.0
    ## 355             0.0
    ## 356             0.0
    ## 357             0.0
    ## 358             0.0
    ## 359             0.0
    ## 360             0.0
    ## 361             0.0
    ## 362             0.0
    ## 363             0.0
    ## 364             0.0
    ## 365             0.0
    ## 366             0.0
    ## 367             0.0
    ## 368             0.0
    ## 369             0.0
    ## 370             0.0
    ## 371             0.0
    ## 372             0.0
    ## 373             0.0
    ## 374             0.0
    ## 375             0.0
    ## 376             0.0
    ## 377             0.0
    ## 378             0.0
    ## 379             0.0
    ## 380             0.0
    ## 381             0.0
    ## 382             0.0
    ## 383             0.0
    ## 384             0.0
    ## 385             0.0
    ## 386             0.0
    ## 387             0.0
    ## 388             0.0
    ## 389             0.0
    ## 390             0.0
    ## 391             0.0
    ## 392             0.0
    ## 393             0.0
    ## 394             0.0
    ## 395             0.0
    ## 396             0.0
    ## 397             0.0
    ## 398             0.0
    ## 399             0.0
    ## 400             0.0
    ## 401             0.0
    ## 402             0.0
    ## 403             0.0

``` r

per_cpd_p2
```

    ##                                               Compound_name n_total
    ## 1                                              Dethiobiotin      10
    ## 2                                                 Melatonin       9
    ## 3                                                  Cortisol       8
    ## 4                                              Glycocholate       8
    ## 5                                         N-Acetylserotonin       8
    ## 6                              Omega-hydroxydodecanoic acid       7
    ## 7                                     1-Oleoyl-rac-glycerol       6
    ## 8                                              Azelaic acid       6
    ## 9                               Deoxycorticosterone acetate       5
    ## 10                                                 Ferulate       5
    ## 11                                                Lipoamide       5
    ## 12                                 N-Acetyl-D-Galactosamine       5
    ## 13                                   N-Acetyl-D-Mannosamine       5
    ## 14                                 N-Acetyl-L-phenylalanine       4
    ## 15                         N6-(Delta-2-isopentenyl)-Adenine       4
    ## 16               1;2-Didecanoyl-SN-glycero-3-phosphocholine       3
    ## 17                                        3-Methylhistamine       3
    ## 18                                    3,5-Diiodo-L-Tyrosine       3
    ## 19                                                Cortisone       3
    ## 20                                       Indole-3-acetamide       3
    ## 21                                               L-Anserine       3
    ## 22                                   N-Acetyl-D-Tryptophane       3
    ## 23                                       N-Acetyl-L-Leucine       3
    ## 24                                             Pyridoxamine       3
    ## 25                                            Sphinganine_1       3
    ## 26                                       Taurolitho cholate       3
    ## 27               Uridine 5'-Diphospho-N-acetylgalactosamine       3
    ## 28                 Uridine 5'-Diphospho-N-acetylglucosamine       3
    ## 29                                    10-Hydroxydecanoate_1       2
    ## 30                        2-Aminoethyl dihydrogen phosphate       2
    ## 31                                    2-MethylGlutaric acid       2
    ## 32                                   3-Hydroxy-Kynurenine_2       2
    ## 33                                      5-Aminopentanoate_1       2
    ## 34                                  5'-Methylthio-adenosine       2
    ## 35                                              Adipic acid       2
    ## 36                                             Beta-Alanine       2
    ## 37                                      D-(+)-Galactosamine       2
    ## 38                                                Hippurate       2
    ## 39                                              L-Histidine       2
    ## 40                                             L-Histidinol       2
    ## 41                                             L-Methionine       2
    ## 42                                         L-Pipecolic acid       2
    ## 43                                               L-Valine_1       2
    ## 44                                   N-Acetyl-D-Glucosamine       2
    ## 45                                 N(Pi)-methyl-L-Histidine       2
    ## 46                                     Phenylethanolamine_1       2
    ## 47                                                Retinoate       2
    ## 48                                             Riboflavin_1       2
    ## 49                                          Rosmarinic acid       2
    ## 50                                              Serotonin_1       2
    ## 51                                 Thiopurine S-methylether       2
    ## 52  1-Methyl-6;7-dihydroxy-1;2;3;4-tetrahydroisoquinoline_1       1
    ## 53  1-Methyl-6;7-dihydroxy-1;2;3;4-tetrahydroisoquinoline_2       1
    ## 54                             2-Hydroxyphenylacetic acid_2       1
    ## 55                             2-Hydroxyphenylacetic acid_3       1
    ## 56                              2-Quinoline-carboxylic acid       1
    ## 57                                      2'-Deoxyadenosine_1       1
    ## 58                           2';4'-Dihydroxy-acetophenone_2       1
    ## 59                              3-(4-Hydroxyphenyl)pyruvate       1
    ## 60                                  3-Hydroxybenzaldehyde_1       1
    ## 61                                      3-Methyl-2-oxindole       1
    ## 62                                          3-Methyladenine       1
    ## 63                                      3-Ureido-propionate       1
    ## 64                                   4-Acetamidobutanoate_1       1
    ## 65                                 4-Hydroxyphenylacetate_2       1
    ## 66                                           4-Pyridoxate_1       1
    ## 67                                           4-Pyridoxate_2       1
    ## 68                                 5-Hydroxy-indole-acetate       1
    ## 69                                        5-Oxo-D-Proline_1       1
    ## 70                                        5-Oxo-L-Proline_1       1
    ## 71                                          5-Valerolactone       1
    ## 72                                      5'-Deoxyadenosine_1       1
    ## 73                                     6-Hydroxy-Nicotinate       1
    ## 74                                            Acetylcholine       1
    ## 75                                                Adenine_3       1
    ## 76                   Adenosine 2';3'-Cyclic monophosphate_1       1
    ## 77                   Adenosine 3';5'-Cyclic monophosphate_1       1
    ## 78                            Alpha-D-Galactose 1-phosphate       1
    ## 79                              Alpha-D-Glucose-1-phosphate       1
    ## 80                                           Anthranilate_1       1
    ## 81                                                 Caffeate       1
    ## 82                                                Carnosine       1
    ## 83                                                  Choline       1
    ## 84                                           Corticosterone       1
    ## 85                                        D-(+)-Glucosamine       1
    ## 86                                            D-Mannosamine       1
    ## 87                                    D-Mannose 6-phosphate       1
    ## 88                                               D-Sorbitol       1
    ## 89                                             D-Tryptophan       1
    ## 90                                           Deoxycarnitine       1
    ## 91                                            Deoxycytidine       1
    ## 92                                    Dimethylbenzimidazole       1
    ## 93                                      DL-5-hydroxy-Lysine       1
    ## 94                                                Guanine_1       1
    ## 95                                           Hypoxanthine_1       1
    ## 96                                         Indole-3-acetate       1
    ## 97                                               L-Arginine       1
    ## 98                                             L-Asparagine       1
    ## 99                               L-Homocysteine thiolactone       1
    ## 100                                             L-Ornithine       1
    ## 101                                         L-Phenylalanine       1
    ## 102                                            L-Tryptophan       1
    ## 103                                       L-Tryptophanamide       1
    ## 104                            LL-2;6-Diaminoheptane-dioate       1
    ## 105                                              Lumichrome       1
    ## 106                                               Melibiose       1
    ## 107                                 Methyl Indole-3-acetate       1
    ## 108                                        Methyl Vanillate       1
    ## 109                                 Mono-methyl-Glutarate_1       1
    ## 110                                 Mono-methyl-Glutarate_2       1
    ## 111                                  N-Acetyl-DL-Methionine       1
    ## 112                                      N-Acetyl-L-Alanine       1
    ## 113                                N-Acetyl-L-Aspartic acid       1
    ## 114                                         N-Acetylglycine       1
    ## 115                                         Noradrenaline_2       1
    ## 116                                     O-Phospho-DL-Serine       1
    ## 117                                      O-Phospho-L-Serine       1
    ## 118                                              Palatinose       1
    ## 119                                              Pipecolate       1
    ## 120                                            Pyridoxine_2       1
    ## 121                                                 Quinate       1
    ## 122                                Rac-glycerol 1-myristate       1
    ## 123                                Reichstein`S Substance S       1
    ## 124                                Resorcinol monoacetate_2       1
    ## 125                                     S-Hexyl-Glutathione       1
    ## 126                                          Salicylamide_1       1
    ## 127                                               Sarcosine       1
    ## 128                                           Sphinganine_2       1
    ## 129                                            Suberic acid       1
    ## 130                                                 Sucrose       1
    ## 131                                                Thiamine       1
    ## 132                                              Tyramine_1       1
    ##     n_Tier1a_exp n_Tier1b_exp n_Tier1c_MS2_exp n_Tier1d_exp pct_Tier1a_exp
    ## 1              4            4                2            0           40.0
    ## 2              2            5                2            0           22.2
    ## 3              4            4                0            0           50.0
    ## 4              4            2                2            0           50.0
    ## 5              3            2                3            0           37.5
    ## 6              2            2                3            0           28.6
    ## 7              3            3                0            0           50.0
    ## 8              3            2                1            0           50.0
    ## 9              3            2                0            0           60.0
    ## 10             3            2                0            0           60.0
    ## 11             3            1                1            0           60.0
    ## 12             1            1                3            0           20.0
    ## 13             1            1                3            0           20.0
    ## 14             3            1                0            0           75.0
    ## 15             2            0                2            0           50.0
    ## 16             1            2                0            0           33.3
    ## 17             0            3                0            0            0.0
    ## 18             2            1                0            0           66.7
    ## 19             0            3                0            0            0.0
    ## 20             3            0                0            0          100.0
    ## 21             1            1                1            0           33.3
    ## 22             2            0                1            0           66.7
    ## 23             2            1                0            0           66.7
    ## 24             0            3                0            0            0.0
    ## 25             2            1                0            0           66.7
    ## 26             0            0                3            0            0.0
    ## 27             0            0                3            0            0.0
    ## 28             0            0                3            0            0.0
    ## 29             2            0                0            0          100.0
    ## 30             2            0                0            0          100.0
    ## 31             1            0                1            0           50.0
    ## 32             0            0                2            0            0.0
    ## 33             2            0                0            0          100.0
    ## 34             1            0                1            0           50.0
    ## 35             1            0                1            0           50.0
    ## 36             2            0                0            0          100.0
    ## 37             0            1                1            0            0.0
    ## 38             2            0                0            0          100.0
    ## 39             2            0                0            0          100.0
    ## 40             0            2                0            0            0.0
    ## 41             0            1                1            0            0.0
    ## 42             1            1                0            0           50.0
    ## 43             2            0                0            0          100.0
    ## 44             1            1                0            0           50.0
    ## 45             1            0                1            0           50.0
    ## 46             1            1                0            0           50.0
    ## 47             2            0                0            0          100.0
    ## 48             1            1                0            0           50.0
    ## 49             1            1                0            0           50.0
    ## 50             0            1                1            0            0.0
    ## 51             1            0                1            0           50.0
    ## 52             0            1                0            0            0.0
    ## 53             0            0                1            0            0.0
    ## 54             0            0                1            0            0.0
    ## 55             0            0                1            0            0.0
    ## 56             1            0                0            0          100.0
    ## 57             0            0                1            0            0.0
    ## 58             0            0                1            0            0.0
    ## 59             1            0                0            0          100.0
    ## 60             1            0                0            0          100.0
    ## 61             1            0                0            0          100.0
    ## 62             0            0                1            0            0.0
    ## 63             0            1                0            0            0.0
    ## 64             0            0                1            0            0.0
    ## 65             0            0                1            0            0.0
    ## 66             0            0                1            0            0.0
    ## 67             0            0                1            0            0.0
    ## 68             1            0                0            0          100.0
    ## 69             1            0                0            0          100.0
    ## 70             1            0                0            0          100.0
    ## 71             1            0                0            0          100.0
    ## 72             0            0                1            0            0.0
    ## 73             0            0                1            0            0.0
    ## 74             0            1                0            0            0.0
    ## 75             0            0                1            0            0.0
    ## 76             0            0                1            0            0.0
    ## 77             0            0                1            0            0.0
    ## 78             1            0                0            0          100.0
    ## 79             1            0                0            0          100.0
    ## 80             0            1                0            0            0.0
    ## 81             1            0                0            0          100.0
    ## 82             0            1                0            0            0.0
    ## 83             1            0                0            0          100.0
    ## 84             0            1                0            0            0.0
    ## 85             0            0                1            0            0.0
    ## 86             0            0                1            0            0.0
    ## 87             1            0                0            0          100.0
    ## 88             0            1                0            0            0.0
    ## 89             1            0                0            0          100.0
    ## 90             0            1                0            0            0.0
    ## 91             1            0                0            0          100.0
    ## 92             1            0                0            0          100.0
    ## 93             0            1                0            0            0.0
    ## 94             1            0                0            0          100.0
    ## 95             0            1                0            0            0.0
    ## 96             1            0                0            0          100.0
    ## 97             1            0                0            0          100.0
    ## 98             0            1                0            0            0.0
    ## 99             0            1                0            0            0.0
    ## 100            1            0                0            0          100.0
    ## 101            0            0                1            0            0.0
    ## 102            1            0                0            0          100.0
    ## 103            1            0                0            0          100.0
    ## 104            1            0                0            0          100.0
    ## 105            0            0                1            0            0.0
    ## 106            1            0                0            0          100.0
    ## 107            1            0                0            0          100.0
    ## 108            1            0                0            0          100.0
    ## 109            1            0                0            0          100.0
    ## 110            0            0                1            0            0.0
    ## 111            1            0                0            0          100.0
    ## 112            0            1                0            0            0.0
    ## 113            0            1                0            0            0.0
    ## 114            0            1                0            0            0.0
    ## 115            0            0                1            0            0.0
    ## 116            1            0                0            0          100.0
    ## 117            1            0                0            0          100.0
    ## 118            1            0                0            0          100.0
    ## 119            0            1                0            0            0.0
    ## 120            0            0                1            0            0.0
    ## 121            0            1                0            0            0.0
    ## 122            1            0                0            0          100.0
    ## 123            0            1                0            0            0.0
    ## 124            0            0                1            0            0.0
    ## 125            1            0                0            0          100.0
    ## 126            0            1                0            0            0.0
    ## 127            1            0                0            0          100.0
    ## 128            0            0                1            0            0.0
    ## 129            1            0                0            0          100.0
    ## 130            1            0                0            0          100.0
    ## 131            0            1                0            0            0.0
    ## 132            0            0                1            0            0.0
    ##     pct_Tier1b_exp pct_Tier1c_MS2_exp pct_Tier1d_exp
    ## 1             40.0               20.0              0
    ## 2             55.6               22.2              0
    ## 3             50.0                0.0              0
    ## 4             25.0               25.0              0
    ## 5             25.0               37.5              0
    ## 6             28.6               42.9              0
    ## 7             50.0                0.0              0
    ## 8             33.3               16.7              0
    ## 9             40.0                0.0              0
    ## 10            40.0                0.0              0
    ## 11            20.0               20.0              0
    ## 12            20.0               60.0              0
    ## 13            20.0               60.0              0
    ## 14            25.0                0.0              0
    ## 15             0.0               50.0              0
    ## 16            66.7                0.0              0
    ## 17           100.0                0.0              0
    ## 18            33.3                0.0              0
    ## 19           100.0                0.0              0
    ## 20             0.0                0.0              0
    ## 21            33.3               33.3              0
    ## 22             0.0               33.3              0
    ## 23            33.3                0.0              0
    ## 24           100.0                0.0              0
    ## 25            33.3                0.0              0
    ## 26             0.0              100.0              0
    ## 27             0.0              100.0              0
    ## 28             0.0              100.0              0
    ## 29             0.0                0.0              0
    ## 30             0.0                0.0              0
    ## 31             0.0               50.0              0
    ## 32             0.0              100.0              0
    ## 33             0.0                0.0              0
    ## 34             0.0               50.0              0
    ## 35             0.0               50.0              0
    ## 36             0.0                0.0              0
    ## 37            50.0               50.0              0
    ## 38             0.0                0.0              0
    ## 39             0.0                0.0              0
    ## 40           100.0                0.0              0
    ## 41            50.0               50.0              0
    ## 42            50.0                0.0              0
    ## 43             0.0                0.0              0
    ## 44            50.0                0.0              0
    ## 45             0.0               50.0              0
    ## 46            50.0                0.0              0
    ## 47             0.0                0.0              0
    ## 48            50.0                0.0              0
    ## 49            50.0                0.0              0
    ## 50            50.0               50.0              0
    ## 51             0.0               50.0              0
    ## 52           100.0                0.0              0
    ## 53             0.0              100.0              0
    ## 54             0.0              100.0              0
    ## 55             0.0              100.0              0
    ## 56             0.0                0.0              0
    ## 57             0.0              100.0              0
    ## 58             0.0              100.0              0
    ## 59             0.0                0.0              0
    ## 60             0.0                0.0              0
    ## 61             0.0                0.0              0
    ## 62             0.0              100.0              0
    ## 63           100.0                0.0              0
    ## 64             0.0              100.0              0
    ## 65             0.0              100.0              0
    ## 66             0.0              100.0              0
    ## 67             0.0              100.0              0
    ## 68             0.0                0.0              0
    ## 69             0.0                0.0              0
    ## 70             0.0                0.0              0
    ## 71             0.0                0.0              0
    ## 72             0.0              100.0              0
    ## 73             0.0              100.0              0
    ## 74           100.0                0.0              0
    ## 75             0.0              100.0              0
    ## 76             0.0              100.0              0
    ## 77             0.0              100.0              0
    ## 78             0.0                0.0              0
    ## 79             0.0                0.0              0
    ## 80           100.0                0.0              0
    ## 81             0.0                0.0              0
    ## 82           100.0                0.0              0
    ## 83             0.0                0.0              0
    ## 84           100.0                0.0              0
    ## 85             0.0              100.0              0
    ## 86             0.0              100.0              0
    ## 87             0.0                0.0              0
    ## 88           100.0                0.0              0
    ## 89             0.0                0.0              0
    ## 90           100.0                0.0              0
    ## 91             0.0                0.0              0
    ## 92             0.0                0.0              0
    ## 93           100.0                0.0              0
    ## 94             0.0                0.0              0
    ## 95           100.0                0.0              0
    ## 96             0.0                0.0              0
    ## 97             0.0                0.0              0
    ## 98           100.0                0.0              0
    ## 99           100.0                0.0              0
    ## 100            0.0                0.0              0
    ## 101            0.0              100.0              0
    ## 102            0.0                0.0              0
    ## 103            0.0                0.0              0
    ## 104            0.0                0.0              0
    ## 105            0.0              100.0              0
    ## 106            0.0                0.0              0
    ## 107            0.0                0.0              0
    ## 108            0.0                0.0              0
    ## 109            0.0                0.0              0
    ## 110            0.0              100.0              0
    ## 111            0.0                0.0              0
    ## 112          100.0                0.0              0
    ## 113          100.0                0.0              0
    ## 114          100.0                0.0              0
    ## 115            0.0              100.0              0
    ## 116            0.0                0.0              0
    ## 117            0.0                0.0              0
    ## 118            0.0                0.0              0
    ## 119          100.0                0.0              0
    ## 120            0.0              100.0              0
    ## 121          100.0                0.0              0
    ## 122            0.0                0.0              0
    ## 123          100.0                0.0              0
    ## 124            0.0              100.0              0
    ## 125            0.0                0.0              0
    ## 126          100.0                0.0              0
    ## 127            0.0                0.0              0
    ## 128            0.0              100.0              0
    ## 129            0.0                0.0              0
    ## 130            0.0                0.0              0
    ## 131          100.0                0.0              0
    ## 132            0.0              100.0              0

------------------------------------------------------------------------

## Session info

``` r

sessionInfo()
```

    ## R version 4.6.1 (2026-06-24)
    ## Platform: aarch64-apple-darwin23
    ## Running under: macOS Tahoe 26.6
    ## 
    ## Matrix products: default
    ## BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: Europe/Berlin
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] RColorBrewer_1.1-3  ggplot2_4.0.3       MS1Match_1.0.0     
    ##  [4] dplyr_1.2.1         MsBackendMgf_1.20.1 Spectra_1.22.2     
    ##  [7] S4Vectors_0.50.3    BiocGenerics_0.58.1 generics_0.1.4     
    ## [10] MsExperiment_1.14.0 ProtGenerics_1.44.0 xcms_4.10.1        
    ## [13] BiocParallel_1.46.0
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] DBI_1.3.0                   rlang_1.3.0                
    ##   [3] magrittr_2.0.5              clue_0.3-68                
    ##   [5] MassSpecWavelet_1.78.2      otel_0.2.0                 
    ##   [7] matrixStats_1.5.0           compiler_4.6.1             
    ##   [9] PTMods_1.0.0                systemfonts_1.3.5          
    ##  [11] vctrs_0.7.3                 reshape2_1.4.5             
    ##  [13] stringr_1.6.0               crayon_1.5.3               
    ##  [15] pkgconfig_2.0.3             MetaboCoreUtils_1.20.1     
    ##  [17] fastmap_1.2.0               XVector_0.52.0             
    ##  [19] labeling_0.4.3              rmarkdown_2.32             
    ##  [21] preprocessCore_1.74.0       ragg_1.5.2                 
    ##  [23] purrr_1.2.2                 xfun_0.62                  
    ##  [25] MultiAssayExperiment_1.38.0 cachem_1.1.0               
    ##  [27] jsonlite_2.0.0              progress_1.2.3             
    ##  [29] DelayedArray_0.38.2         prettyunits_1.2.0          
    ##  [31] parallel_4.6.1              cluster_2.1.8.3            
    ##  [33] R6_2.6.1                    bslib_0.12.0               
    ##  [35] stringi_1.8.9               limma_3.68.5               
    ##  [37] GenomicRanges_1.64.0        jquerylib_0.1.4            
    ##  [39] Rcpp_1.1.2                  Seqinfo_1.2.0              
    ##  [41] SummarizedExperiment_1.42.0 iterators_1.0.14           
    ##  [43] knitr_1.52                  IRanges_2.46.0             
    ##  [45] Matrix_1.7-6                igraph_2.3.4               
    ##  [47] tidyselect_1.2.1            rstudioapi_0.19.0          
    ##  [49] abind_1.4-8                 yaml_2.3.12                
    ##  [51] doParallel_1.0.17           codetools_0.2-20           
    ##  [53] affy_1.90.0                 lattice_0.23-1             
    ##  [55] tibble_3.3.1                plyr_1.8.9                 
    ##  [57] withr_3.0.3                 Biobase_2.72.0             
    ##  [59] S7_0.2.2                    evaluate_1.0.5             
    ##  [61] desc_1.4.3                  pillar_1.11.1              
    ##  [63] affyio_1.82.0               BiocManager_1.30.27        
    ##  [65] MatrixGenerics_1.24.0       foreach_1.5.2              
    ##  [67] MSnbase_2.38.0              MALDIquant_1.22.3          
    ##  [69] ncdf4_1.24                  hms_1.1.4                  
    ##  [71] scales_1.4.0                glue_1.8.1                 
    ##  [73] MsFeatures_1.20.0           lazyeval_0.2.3             
    ##  [75] tools_4.6.1                 mzID_1.50.0                
    ##  [77] data.table_1.18.6.1         enviPat_2.8                
    ##  [79] QFeatures_1.22.0            vsn_3.80.0                 
    ##  [81] mzR_2.46.0                  fs_2.1.0                   
    ##  [83] XML_3.99-0.25               grid_4.6.1                 
    ##  [85] impute_1.86.0               tidyr_1.3.2                
    ##  [87] MsCoreUtils_1.24.0          patchwork_1.3.2            
    ##  [89] PSMatch_1.16.0              cli_3.6.6                  
    ##  [91] textshaping_1.1.0           S4Arrays_1.12.1            
    ##  [93] AnnotationFilter_1.36.0     pcaMethods_2.4.0           
    ##  [95] gtable_0.3.6                sass_0.4.10                
    ##  [97] digest_0.6.39               progressr_1.1.0            
    ##  [99] ggrepel_0.9.8               SparseArray_1.12.3         
    ## [101] htmlwidgets_1.6.4           farver_2.1.2               
    ## [103] htmltools_0.5.9             pkgdown_2.2.1              
    ## [105] lifecycle_1.0.5             statmod_1.5.2              
    ## [107] MASS_7.3-66
