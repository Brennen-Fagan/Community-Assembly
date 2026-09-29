# Setup: ######################################################################
# Plot of the effects of intervention overall as a set of heatmaps.
# Quite a bit of reproduction of effort from Figure 4, but for a different
# set of data.

source("TimeSpaceAndTimeSeries-10h-PlotPreparations.R")
source("TimeSpaceAndTimeSeries-10i-PreparationsRichness.R") # Contains richness
source("TimeSpaceAndTimeSeries-10i-PreparationsAbund.R") # Contains biomass


figureSRichProd <- list(
  pref = c("100% 0", "Uniform(0, 1)"),
  minTime = 20000, # Used for the window to average over
  maxTime = 30000
)

figureSRichProd$dataBase <- tidytable::bind_rows( # Expect no collisions/misses.
  # No interaction at this stage, so applying summarisation here is safe and
  # probably more memory efficient (than processing both simultaneously).
  # We want to describe the average behaviour and its variation for our
  # simulations. To do so, we take temporal averages within simulation, then
  # construct intervals across simulations.
  
  diversitiesRichness |> tidytable::filter(
    SpeciesPreferences %in% figureSRichProd$pref,
    # NicheDistance == defaultNicheDistance,
    PoolPatchSeed %in% basePoolPatchSeeds,
    Metric == "Alpha Hill:0",
    figureSRichProd$minTime <= Time, Time <= figureSRichProd$maxTime,
    InterventionInitial == InterventionFinal # Long term behaviour.
    # Need all subsets
    # Due to selections and pre-filtering, all time differences are the same.
    # So we don't need to weight by gap sizes.
    # We'll want to check each intensity of land-use/species interactions.
  ) |> tidytable::separate_wider_delim(
    Subset, names = c("Subset", "Affinity"), delim = "_"
  ) |> tidytable::group_by( # Because we've split off affinity, we need to sum.
    Intervention, InterventionInitial, InterventionFinal, Metric, Subset,
    PoolPatchSeed, SpeciesPreferences, NicheDistance, Time
  ) |> tidytable::summarise(
    Value = sum(Value)
  ) |> tidytable::group_by( # Now we "average"over time
    Intervention, InterventionInitial, InterventionFinal, Metric, Subset,
    PoolPatchSeed, SpeciesPreferences, NicheDistance
  ) |> tidytable::summarise(
    Value = median(Value)
  ),
  diversitiesAbund |> tidytable::filter( # As above
    SpeciesPreferences %in% figureSRichProd$pref,
    PoolPatchSeed %in% basePoolPatchSeeds,
    Metric == "Alpha Biomass",
    figureSRichProd$minTime <= Time, Time <= figureSRichProd$maxTime,
    InterventionInitial == InterventionFinal # Long term behaviour.
  ) |> tidytable::separate_wider_delim(
    Subset, names = c("Subset", "Affinity"), delim = "_"
  ) |> tidytable::group_by( # Because we've split off affinity, we need to sum.
    Intervention, InterventionInitial, InterventionFinal, Metric, Subset,
    PoolPatchSeed, SpeciesPreferences, NicheDistance, Time
  ) |> tidytable::summarise(
    Value = sum(Value)
  ) |> tidytable::group_by( # Now we "average"over time
    Intervention, InterventionInitial, InterventionFinal, Metric, Subset,
    PoolPatchSeed, SpeciesPreferences, NicheDistance
  ) |> tidytable::summarise(
    Value = median(Value)
  )
) |> tidytable::pivot_wider(
  names_from = "Metric", values_from = "Value"
) |> tidytable::rename(
  Richness = `Alpha Hill:0`,
  Biomass = `Alpha Biomass`
)

ggplot2::ggplot(
  figureSRichProd$dataBase |> tidytable::filter(
    Subset |> is.na(), NicheDistance == "5"
  ),
  ggplot2::aes(x = Biomass, y = Richness, color = Intervention)
) + ggplot2::geom_point(
) + ggplot2::facet_wrap(
  Subset ~ SpeciesPreferences + NicheDistance, 
  scales = "free", #nrow = 3, ncol = 6
) + ggplot2::scale_color_manual(
  values = colorPalette, aesthetics = c("color", "fill"),
  name = "Habitat Type"
)
