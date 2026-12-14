# Setup: ######################################################################
# Plot of the effects of intervention overall as a set of heatmaps.
# Quite a bit of reproduction of effort from Figure 4, but for a different
# set of data.

source("TimeSpaceAndTimeSeries-10h-PlotPreparations.R")
source("TimeSpaceAndTimeSeries-10i-PreparationsRichness.R")
source("TimeSpaceAndTimeSeries-10i-PreparationsAbund.R")
source(file.path("R", "plotTextHeatmap.R"))
source(file.path("R", "plotTextHeatmap2.R"))

library(colorspace) # for diverging color scales with midpoint control.
library(scales) # conversion to percentages
library(patchwork) # legend stitching

figure4 <- list(
  pref = "100% 0", #"Uniform(0, 1)"
  heatmapTimes = c(10, 10000),
  emphasise = c("(0.5)", "(0.5)->(0)", "(0.5)->(1)")
)

# Main Plots: #################################################################
### Plot 4: ###################################################################
##### Data: ###################################################################
# Interventions store the time right before intervention, then the
# time of the intervention itself. Retrieve this second time.
# Note it is per-simulation (timescale set by PoolPatch effectively).
# (If done correctly, the set-up as of 23/01/2026 means there will be
# round numbers from 1:10, evens from 12:20, and then by 3s 20:50.)
figure4$interventionTimes <- diversitiesRichness |> tidytable::filter(
  SpeciesPreferences == figure4$pref,
  NicheDistance == defaultNicheDistance,
  PoolPatchSeed %in% basePoolPatchSeeds,
  Metric == "Alpha Hill:0",
  is.na(Subset), # Won't matter, so less data
  InterventionInitial != InterventionFinal
) |> tidytable::select(
  PoolPatch, PoolPatchSeed, Time
) |> tidytable::group_by(
  PoolPatch, PoolPatchSeed
) |> tidytable::summarise(
  Time = min(
    Time[round(Time, 6)!=round(min(Time), 6)]
  ), # Not min(Time) but the next time.
  .groups = "drop"
)

figure4$timeDiameter <- 10^(log10(max(figure4$heatmapTimes))-1)

figure4$dataBase <- tidytable::bind_rows(
  diversitiesRichness |> tidytable::filter(
    SpeciesPreferences == figure4$pref,
    NicheDistance == defaultNicheDistance,
    PoolPatchSeed %in% basePoolPatchSeeds,
    Metric == "Alpha Hill:0"
    # Need all subsets
  ),
  diversitiesAbund |> tidytable::filter(
    SpeciesPreferences == figure4$pref,
    NicheDistance == defaultNicheDistance,
    PoolPatchSeed %in% basePoolPatchSeeds,
    Metric == "Alpha Abundance"
    # Need all subsets
  )
) |> tidytable::left_join(
  figure4$interventionTimes |> tidytable::rename(
    InterventionTime = Time
  ),
  by = c("PoolPatch", "PoolPatchSeed")
) |> tidytable::mutate(
  Metric = factor(Metric, levels = c("Alpha Hill:0", "Alpha Abundance"),
                  labels = c("Richness", "Total Abundance"), ordered = TRUE),
  Time = round(Time - InterventionTime, 6) # remove false differences
) |> tidytable::filter(
  Time >= -figure4$timeDiameter, Time <= 16000,
  # Avoid singletons.
  abs(Time - round(Time)) < 1e-6 | Time >= 55 | Time <= 0
)

# Why to the level of summary? Because the PlotMeanAndInner function
# isn't built to handle the multiple resolutions that we have in the
# actual data, which makes it harder to portray the data accurately.

# We want to do two analogous but not identical comparisons.
# One is the shorter drop-off between two points that have autocorrelation.
# The other is long-run behaviours.
# The differing goals, and differing amount of data we can use, suggests we
# should look at two separate but similar analyses.
figure4$dataLogScale <- figure4$dataBase |> tidytable::filter(
  Metric %in% c("Richness", "Total Abundance")#,
  # is.na(Subset) # Not overall values
) |> tidytable::separate_wider_delim(
  Subset, names = c("Subset", "Affinity"), delim = "_"
) |> tidytable::group_by(
  # Need to aggregate to trophic levels before we reconcile times.
  Intervention, InterventionInitial, InterventionFinal, Metric, Subset,
  PoolPatchSeed, SpeciesPreferences, Time
) |> tidytable::summarise(
  Value = sum(Value), .groups = "drop"
) |> tidytable::mutate(
  Time = tidytable::case_when(
    round(Time) == 0 ~ 0, # Base Case for reference point analysis
    Time < 0 ~ -1, # Base Case for reference time segment analysis
    round(Time) == min(figure4$heatmapTimes) ~
      min(figure4$heatmapTimes), # Contrast point
    max(figure4$heatmapTimes) - figure4$timeDiameter/2 < Time &
      max(figure4$heatmapTimes) + figure4$timeDiameter/2 > Time ~
      max(figure4$heatmapTimes), # Contrast time segment
    TRUE ~ Time # To Discard.
  ),
  Analysis = ifelse(Time %in% c(0, min(figure4$heatmapTimes)),
                    "Point", "Segment")
) |> tidytable::filter( # Discard To-Discards.
  Time %in% c(-1, 0, figure4$heatmapTimes)
) |> tidytable::group_by(
  # Average Over the now grouped times to make each sim equally weighted.
  # NOTE TO FUTURE USERS, I've been lazy here because the groupings are
  # simple and match each other with the seeds. More complicated set-ups
  # will want to adjust the groupings here.
  Intervention, InterventionInitial, InterventionFinal, Metric, Subset,
  PoolPatchSeed, SpeciesPreferences, Time, Analysis
) |> tidytable::summarise(
  Value = median(Value), .groups = "drop"
)

# Because only non-intervention systems have a past (-> -1), we need to provide
# the intervention systems with their corresponding past before continuing.
figure4$dataLogScale <- tidytable::bind_rows(
  figure4$dataLogScale,
  figure4$dataLogScale |> tidytable::filter(
    Time == -1
  ) |> tidytable::select(
    -Intervention, -InterventionFinal
  ) |> tidytable::full_join(
    tidytable::expand_grid(
      InterventionInitial = unique(figure4$dataLogScale$InterventionInitial),
      InterventionFinal = unique(figure4$dataLogScale$InterventionFinal)
    )
  ) |> tidytable::filter(
    InterventionInitial != InterventionFinal
  ) |> tidytable::mutate(
    Intervention = paste(InterventionInitial, InterventionFinal, sep = "->")
  )
) |> tidytable::group_by(
  # Within simulation proportions
  Intervention, InterventionInitial, InterventionFinal, Metric, Subset,
  PoolPatchSeed, SpeciesPreferences, Analysis
) |> tidytable::mutate(
  Value = log10(Value/Value[Time == min(Time)]) # Both x3, x/3 same magnitude.
) |> tidytable::group_by(
  # Average across simulations
  Intervention, InterventionInitial, InterventionFinal, Metric, Subset,
  SpeciesPreferences, Time
) |> tidytable::summarise(      # Been told we want it 0-centred.
  # Shows consumer specific problem of no change 0 to 0 species (0/0 -> NaN)
  NACount = sum(is.na(Value)),
  # Abusing (new-old)/old = (new/old) - 1.
  # Full: 10^(sum(log10(new/old))/length(new))-1.
  Average = 10^mean(ifelse(is.nan(Value), 0, Value)) - 1,
  Median = 10^median(ifelse(is.nan(Value), 0, Value)) - 1,
  StdDev = sd(ifelse(is.nan(Value), 0, Value)),
  # Some subsets have x/0.
  CI025 = 10^quantile(ifelse(is.nan(Value), 0, Value), p = 0.025) - 1,
  CI05 = 10^quantile(ifelse(is.nan(Value), 0, Value), p = 0.05) - 1,
  CI95 = 10^quantile(ifelse(is.nan(Value), 0, Value), p = 0.95) - 1,
  CI975 = 10^quantile(ifelse(is.nan(Value), 0, Value), p = 0.975) - 1,
  # What point crosses 0?
  CI0Pos = ecdf(ifelse(is.nan(Value), 0, Value))(0),
  .groups = "drop"
) |> dplyr::mutate( # Change labelling, dplyr for conversion (can't in dt)
  Time = factor(
    Time, levels = c(-1, 0, range(figure4$heatmapTimes)),
    labels = c("Time Past", "Time 0", paste0(
      c("Short (t = ", "Long (t = "),
      range(figure4$heatmapTimes), ")"
    ))
  )
)

figure4$dataRawValues <- figure4$dataBase |> tidytable::filter(
  Metric %in% c("Richness", "Total Abundance"),
  is.na(Subset) # Not overall values
) |> tidytable::mutate(
  Time = tidytable::case_when( # Create groupings for times.
    Time < -50 ~ round(Time, -2),
    Time < 0 ~ -25, # In the last bin before regime change.
    Time <= 50 ~ round(Time, 0),
    Time < 1105 ~ round(Time, -1), # Skip breaks < 5, drop.
    Time < 16350 ~ round(Time, -2),
    TRUE ~ Time
  )
) |> tidytable::filter(
  Time %in% c(0, figure4$heatmapTimes)
) |> tidytable::group_by(
  # Average Over the now grouped times to make each sim equally weighted.
  # NOTE TO FUTURE USERS, I've been lazy here because the groupings are
  # simple and match each other with the seeds. More complicated set-ups
  # will want to adjust the groupings here.
  Intervention, InterventionInitial, InterventionFinal, Metric,
  PoolPatchSeed, SpeciesPreferences, Time
) |> tidytable::summarise(
  Value = median(Value), .groups = "drop"
) |> tidytable::group_by(
  # Average across simulations
  Intervention, InterventionInitial, InterventionFinal, Metric,
  SpeciesPreferences, Time
) |> tidytable::summarise(
  Average = mean(Value)
) |> dplyr::mutate( # Change labelling, dplyr for conversion (can't in dt)
  Time = factor(
    Time, levels = c(0, range(figure4$heatmapTimes)),
    labels = c("Time 0", paste0(
      c("Short (t = ", "Long (t = "),
      range(figure4$heatmapTimes), ")"
    ))
  )
)

##### KEY: ####################################################################

figure4$plotRaw <- ggpubr::ggarrange(
  plotTextHeatmap(
    figure4$dataRawValues |> tidytable::filter(
      Time != "Time 0", Metric == "Richness"
    ) |> tidytable::mutate(
      Emphasis = Intervention %in% figure4$emphasise
    ),
    legendName = "Raw Values",
    scalestrans = scales::label_number(accuracy = 0.1)
  ) + ggplot2::scale_fill_viridis_d(
    begin = 0.2
  ),
  plotTextHeatmap(
    figure4$dataRawValues |> tidytable::filter(
      Time != "Time 0", Metric == "Total Abundance"
    ) |> tidytable::mutate(
      Emphasis = Intervention %in% figure4$emphasise
    ),
    legendName = "Raw Values", legendtrans = "log10",
    scalestrans = scales::label_number(accuracy = 1)
  ) + ggplot2::scale_fill_viridis_d(
    begin = 0.2
  ),
  nrow = 2
)

figure4$plot <- figure4$dataLogScale |> tidytable::filter(
  Time != "Time 0", Time != "Time Past", is.na(Subset)
) |> tidytable::mutate(
  Emphasis = Intervention %in% figure4$emphasise,
  Average = Average,
  Signif = dplyr::case_when(
    CI0Pos < 0.025 ~ "97.5% Values >= 0",
    CI0Pos > 0.975 ~ "97.5% Values <= 0",
    CI0Pos < 0.05 ~ "95% Values >= 0",
    CI0Pos > 0.95 ~ "95% Values <= 0",
    TRUE ~ "Mix"
  ) |> factor(levels = c(
    "97.5% Values >= 0",
    "95% Values >= 0",
    "Mix",
    "95% Values <= 0",
    "97.5% Values <= 0"
  ), ordered = TRUE)
) |> plotTextHeatmap2(
  "Credibility Non-zero", Signif
)  + colorspace::scale_fill_discrete_diverging(
  palette = "Blue-Red", drop = FALSE, l1 = 60, rev = FALSE
) + ggplot2::theme(
  legend.title = ggplot2::element_text(margin = ggplot2::margin(b = 12)),
  legend.margin = ggplot2::margin(b = 11)
)

# Gemini suggestion for how to add arrows to the legend.
# Strategy is to open up the ggplot object and forcibly add on the arrows to
# the legend bit.
figure4$plot <- ggplot2::ggplotGrob(figure4$plot)
figure4$arrows <- (ggplot() + annotate(
  "text", x = 0.5, y = 0.89, label = "Increasing",
  size = 3.3, fontface = "bold", hjust = 0.1
) + annotate(
  "segment", x = 0.5, xend = 0.5, y = 0.52, yend = 0.8,
  arrow = arrow(length = unit(0.18, "cm"), type = "closed"), linewidth = 0.7
) + annotate(
  "segment", x = 0.5, xend = 0.5, y = 0.36, yend = 0.10,
  arrow = arrow(length = unit(0.18, "cm"), type = "closed"), linewidth = 0.7
) + annotate(
  "text", x = 0.5, y = 0.01, label = "Decreasing",
  size = 3.3, fontface = "bold", hjust = 0.1
) + coord_cartesian(
  xlim = c(0, 1), ylim = c(0, 1), clip = "off", expand = FALSE
) + theme_void(
) + ggplot2::theme(
  plot.margin = ggplot2::margin(0, 2, 0, 0)
)) |> ggplot2::ggplotGrob()

# Identify where we need to modify.
guide_idx <- which(figure4$plot$layout$name == "guide-box-right")
if (length(guide_idx) == 0) {
  # Fallback for ggplot2 < 3.5.0
  guide_idx <- which(figure4$plot$layout$name == "guide-box")
}

# Add the additional bits.
figure4$plotLegend <- figure4$plot$grobs[[guide_idx]]
figure4$plotLegend <- gtable::gtable_add_cols(
  figure4$plotLegend, widths = unit(0.3, "cm"), pos = 0
)
figure4$plotLegend <- gtable::gtable_add_grob(
  figure4$plotLegend,
  grobs = figure4$arrows,
  t = 1, b = nrow(figure4$plotLegend),
  l = 1, r = 1,
  clip = "off"
)

# Insert everything back in and use patchwork to sew it up.
guide_col <- figure4$plot$layout$l[guide_idx]
figure4$plot$widths[guide_col] <- sum(figure4$plotLegend$widths)
figure4$plot$grobs[[guide_idx]] <- figure4$plotLegend
figure4$plot <- patchwork::wrap_elements(full = figure4$plot)
# End-Gemini suggestion.

figure4$plotB <- figure4$dataLogScale |> tidytable::filter(
  Time != "Time 0", Time != "Time Past", Subset == "Basal"
) |> tidytable::mutate(
  Emphasis = Intervention %in% figure4$emphasise,
  Average = Average,
  Signif = dplyr::case_when(
    CI0Pos < 0.025 ~ "97.5% Values >= 0",
    CI0Pos > 0.975 ~ "97.5% Values <= 0",
    CI0Pos < 0.05 ~ "95% Values >= 0",
    CI0Pos > 0.95 ~ "95% Values <= 0",
    TRUE ~ "Mix"
  ) |> factor(levels = c(
    "97.5% Values >= 0",
    "95% Values >= 0",
    "Mix",
    "95% Values <= 0",
    "97.5% Values <= 0"
  ), ordered = TRUE)
) |> plotTextHeatmap2(
  "Basal Credibility Non-zero", Signif
)  + colorspace::scale_fill_discrete_diverging(
  palette = "Blue-Red", drop = FALSE, l1 = 60, rev = FALSE
)

figure4$plotC <- figure4$dataLogScale |> tidytable::filter(
  Time != "Time 0", Time != "Time Past", Subset == "Consumer"
) |> tidytable::mutate(
  Emphasis = Intervention %in% figure4$emphasise,
  Average = Average,
  Signif = dplyr::case_when(
    CI0Pos < 0.025 ~ "97.5% Values >= 0",
    CI0Pos > 0.975 ~ "97.5% Values <= 0",
    CI0Pos < 0.05 ~ "95% Values >= 0",
    CI0Pos > 0.95 ~ "95% Values <= 0",
    TRUE ~ "Mix"
  ) |> factor(levels = c(
    "97.5% Values >= 0",
    "95% Values >= 0",
    "Mix",
    "95% Values <= 0",
    "97.5% Values <= 0"
  ), ordered = TRUE)
) |> plotTextHeatmap2(
  "Consumer Credibility Non-zero", Signif
) + colorspace::scale_fill_discrete_diverging(
  palette = "Blue-Red", drop = FALSE, l1 = 60, rev = FALSE
)

ggplot2::ggsave(
  plot = figure4$plot,
  filename = file.path(dirImages, "Figure4_Prototype7.pdf"),
  units = "cm", width = 6.5*4, height = 6.5*3)
ggplot2::ggsave(
  plot = figure4$plot,
  filename = file.path(dirImages, "Figure4_Prototype7.tif"),
  units = "cm", width = 6.5*4, height = 6.5*3)
ggplot2::ggsave(
  plot = figure4$plot,
  filename = file.path(dirImages, "Figure4_Prototype7.png"),
  units = "cm", width = 6.5*4, height = 6.5*3)
ggplot2::ggsave(
  plot = figure4$plotRaw,
  filename = file.path(dirImages, "FigureS3_Raw.png"),
  units = "cm", width = 6.5*4, height = 6.5*3)
ggplot2::ggsave(
  plot = figure4$plotRaw,
  filename = file.path(dirImages, "FigureS3_Raw.tif"),
  units = "cm", width = 6.5*4, height = 6.5*3)
ggplot2::ggsave(
  plot = figure4$plotB,
  filename = file.path(dirImages, "FigureS4_Basal.png"),
  units = "cm", width = 6.5*4, height = 6.5*3)
ggplot2::ggsave(
  plot = figure4$plotB,
  filename = file.path(dirImages, "FigureS4_Basal.tif"),
  units = "cm", width = 6.5*4, height = 6.5*3)
ggplot2::ggsave(
  plot = figure4$plotC,
  filename = file.path(dirImages, "FigureS4_Consumer.png"),
  units = "cm", width = 6.5*4, height = 6.5*3)
ggplot2::ggsave(
  plot = figure4$plotC,
  filename = file.path(dirImages, "FigureS4_Consumer.tif"),
  units = "cm", width = 6.5*4, height = 6.5*3)
