# Setup: ######################################################################
# Plots of Networks "post-intervention" (but see other figures indicating that
# we don't actually need to examine all of the interventions in the long term)
# and of distributions of species traits, both as functions of pool/habitat.

source("TimeSpaceAndTimeSeries-10h-PlotPreparations.R")
source("TimeSpaceAndTimeSeries-10i-PreparationsRichness.R")
source("TimeSpaceAndTimeSeries-10i-PreparationsAbund.R")
source("TimeSpaceAndTimeSeries-10i-PreparationsPersistence.R")

figureS10 <- list(
  graph = list(
    seed = "2", # "11", "17", "2"!,
    time = 25000
  ),
  abundlog = TRUE,
  pref = c("100% 0", "Uniform(0, 1)", "50% 0, 50% 1"),
  habitats = c("(0)", "(0.25)", "(0.5)", "(0.75)", "(1)"),
  dist = defaultNicheDistance, #"3", defaultNicheDistance, "7"
  width = 6.5*4, height = 6.5*2
)
# Main Plots: #################################################################
### Plot S10: #################################################################
##### Data: ###################################################################

# Identify the graphs...
figureS10$graph$specification <- diversitiesRichness |> tidytable::select(c(
  # Which network:
  "Time", "Environment1",
  # Which File (Base):
  "PoolPatch", "PoolPatchSeed", "Interactions", "InteractionsSeed",
  "Events", "EventsSeed", "InitialConditions", "InitialConditionsSeed",
  "Dispersal", "NicheDistance",
  # Oops, there was a collision causing human readable to replace machine.
  # Will be replaced SpeciesAffinity#2 will -> SpeciesPreferences.
  "SpeciesAffinity",
  "SpeciesAffinitySeed", "PatchAffinity", "PatchAffinitySeed",
  # Which File (Intervention):
  "InterventionPatchType", "InterventionPatchSeed", "InterventionTimeType",
  "InterventionTimeSeed", "InterventionDispersal", "InterventionNicheDistance",
  # Ease of Use
  "SpeciesPreferences", "Intervention"
)) |> tidytable::filter(
  SpeciesPreferences == figureS10$pref,
  NicheDistance == figureS10$dist,
  Intervention %in% figureS10$habitats,
  PoolPatchSeed %in% figureS10$graph$seed,
  Time == figureS10$graph$time
) |> tidytable::distinct(
)

# ... and then generate them visually.
figureS10$graph$networks <- generateNetworks(figureS10$graph$specification,
                                             Date = "2025-07-30", split = TRUE)

# Persistence data: why? Because we're using persistence as a weight, followed
# with by species aggregation. That way approximately we are picking a random
# simulation, a random time, and then a random species, the plot shows the
# probability we would get a certain land-use preference out.
figureS10$dataPers <- Pers |> tidytable::filter(
  SpeciesPreferences %in% figureS10$pref,
  NicheDistance == defaultNicheDistance,
  Intervention %in% figureS10$habitats,
  PoolPatchSeed %in% basePoolPatchSeeds
) |> tidytable::filter(
  In < Stop, Out > Start # Not things outside of [Start, Stop]
) |> tidytable::mutate(
  # Shorten intervals for equivalent comparisons.
  InType = ifelse(In < Start, "Persistent", InType),
  OutType = ifelse(Out > Stop, "Persistent", OutType),
  In = ifelse(In < Start, Start, In),
  Out = ifelse(Out > Stop, Stop, Out),
  Persistence = Out - In
) |> tidytable::group_by(
  Species, Environment, SpeciesType, Size, ReproductionRate, Speed,
  Affinity, AffinityBins,
  PoolPatch:InterventionNicheDistance,
  Intervention, SpeciesPreferences, Start, Stop
) |> tidytable::summarise( # Sum over Appearances.
  Persistence = sum(Persistence),
  .groups = "drop"
)

##### Networks: ###############################################################
figureS10$insetNetworks <- dplyr::bind_rows(lapply(
  figureS10$graph$networks$Envs, function(env) {
    habitat <- env$Row$Intervention 
    scenario <- env$Row$SpeciesPreferences
    tibble::tibble(
      grob = list(
        (env$singletonGraphs[[1]] + ggplot2::theme(
          axis.title.x = ggplot2::element_blank(),
          panel.border = ggplot2::element_rect(color = "black", fill = NA),
          panel.background = ggplot2::element_rect(
            color = NA, fill = scales::alpha("white", 0.4)
          ),
          plot.background = ggplot2::element_blank(),
          legend.position = "none",
          axis.text.y.left = if (env$Row$Intervention != "(0)") {
            ggplot2::element_blank()
          },
          # ggplot2::element_text(
          #   margin = ggplot2::margin(r = -23),
          #   size = 9, vjust = 0.2
          # ),
          axis.text.x = ggplot2::element_blank()
        ) + ggplot2::coord_cartesian(
          xlim = c(0, 1), ylim = c(0.01, 3)
        ) + ggplot2::ylab(
          if (env$Row$Intervention == "(0)") "Size" else ""
        ) + ggplot2::scale_size(
          range = c(0.1, 2)
        ) + ggh4x::force_panelsizes(
          total_width = 
            ggplot2::unit(figureS10$width / (length(figureS10$habitats)+1), "cm"), 
          total_height = 
            ggplot2::unit(figureS10$height / (length(figureS10$pref)+1), "cm")
        )) |> ggplot2::ggplotGrob()
      ),
      SpeciesPreferences = scenario,
      Intervention = habitat
    )
  }
)) |> tidytable::mutate(
  SpeciesPreferences = tidytable::case_when(
    SpeciesPreferences == "100% 0" ~ "Same Attribute Type",
    SpeciesPreferences == "50% 0, 50% 1" ~ "2 Attribute Types",
    SpeciesPreferences == "Uniform(0, 1)" ~ "Multiple Attribute Types",
    TRUE ~ SpeciesPreferences
  ),
  SpeciesPreferences = factor(
    SpeciesPreferences, levels = c(
      "Same Attribute Type", 
      "2 Attribute Types",
      "Multiple Attribute Types"
    ), ordered = TRUE
  ),
  Intervention = droplevels(Intervention)
)

##### Densities: ##############################################################

# Use tricks from above to make the location placement easier.

figureS10$insetGrobs <- figureS10$dataPers |> tidytable::filter(
  # Match A
  SpeciesPreferences %in% figureS10$pref,
  Intervention %in% figureS10$habitats
) |> tidytable::mutate(
  SpeciesPreferences = tidytable::case_when(
    SpeciesPreferences == "100% 0" ~ "Same Attribute Type",
    SpeciesPreferences == "50% 0, 50% 1" ~ "2 Attribute Types",
    SpeciesPreferences == "Uniform(0, 1)" ~ "Multiple Attribute Types",
    TRUE ~ SpeciesPreferences
  ),
  SpeciesPreferences = factor(
    SpeciesPreferences, levels = c(
      "Same Attribute Type", 
      "2 Attribute Types",
      "Multiple Attribute Types"
    ), ordered = TRUE
  ),
  Intervention = droplevels(Intervention)
) |> dplyr::group_by(
  SpeciesPreferences, Intervention
) |> dplyr::group_modify(
  .f = function(data, key) {
    if (key$SpeciesPreferences %in% 
        c("Same Attribute Type", "2 Attribute Types")) {
      # Image:
      tibblegrob <- tibble::tibble(
        grob = list(
          (
            dplyr::bind_cols(data, key) |> tidytable::group_by(
              Intervention, AffinityBins, SpeciesType
            ) |> tidytable::summarise(
              Persistence = sum(Persistence)
            ) |> tidytable::group_by(
              Intervention
            ) |> tidytable::mutate(
              Persistence = Persistence / sum(Persistence)
            ) |> ggplot2::ggplot(
              mapping = ggplot2::aes(
                x = AffinityBins,
                y = Persistence,
                color = Intervention,
                fill = factor(SpeciesType, ordered = TRUE,
                              levels = c("Consumer", "Basal"))
              )
            ) + ggplot2::geom_col(
              show.legend = FALSE
              # ) + ggplot2::facet_grid(
              #   . ~ Intervention
            ) + ggplot2::scale_color_manual(
              values = colorPalette,
              name = "Habitat Type"
            ) + ggplot2::scale_fill_manual(
              values = c("Basal" = "darkgreen", "Consumer" = "burlywood4")
              # ) + ggplot2::theme_void(
            ) + ggplot2::theme(
              plot.background = ggplot2::element_rect(fill = NA,
                                                      color = NA),
              panel.background = ggplot2::element_rect(fill = NA),
              strip.text = ggplot2::element_text(size = 10)
            ) + ggplot2::coord_cartesian(
              expand = FALSE, ylim = c(0, 1)
            ) + ggplot2::labs(
              x = 
                if (key$Intervention != "(0.5)" | 
                    key$SpeciesPreferences != "Same Attribute Type") {
                  ""
                } else {
                  "Species Trait"
                },
              y = if (key$Intervention == "(0)") {
                "Presence"
              } else {
                ""
              }
            )
          ) |> ggplot2::ggplotGrob()
        )
      )
    } else if (key$SpeciesPreferences == "Multiple Attribute Types") {
      # Image:
      tibblegrob <- tibble::tibble(
        grob = list(
          (
            dplyr::bind_cols(data, key) |> ggplot2::ggplot(
              mapping = ggplot2::aes(
                x = Affinity,
                weight = Persistence,
                fill = factor(SpeciesType, ordered = TRUE,
                              levels = c("Consumer", "Basal")),
                # group = interaction(Intervention, SpeciesType),
                color = Intervention
              )
            ) + ggplot2::geom_density(
              position = "stack",
              adjust = 1/2, linewidth = 0.5,
              show.legend = if (key$Intervention == "(0)") {TRUE} else {FALSE}
              # ) + ggplot2::facet_grid(
              #   . ~ Intervention
            ) + ggplot2::scale_color_manual(
              values = colorPalette#,
              # name = "Habitat Type"
            ) + ggplot2::scale_fill_manual(
              values = c("Basal" = "darkgreen", "Consumer" = "burlywood4"),
              name = ""
              # ) + ggplot2::theme_void(
            ) + ggplot2::theme(
              plot.background = ggplot2::element_rect(fill = NA,
                                                      color = NA),
              panel.background = ggplot2::element_rect(fill = NA),
              strip.text = ggplot2::element_text(size = 10),
              legend.position = "inside",
              legend.position.inside = c(0.75, 0.75)
            ) + ggplot2::coord_cartesian(
              expand = FALSE
            ) + ggplot2::labs(
              # x = "Species Trait",
              x = "",
              y = if (key$Intervention == "(0)") {
                "Density"
              } else {
                ""
              }
            ) + ggplot2::guides(
              color = FALSE,
            )
          ) |> ggplot2::ggplotGrob()
        )
      )
    }
    
    return(tibblegrob)
  }
)

##### Combine: ################################################################


# AI-Suggestion: use difference in layouts to pad first column to compensate for
# having the y-axis labels/text.
# figureS10$panel1 <- 
#   with(figureS10$insetNetworks$grob[[1]], layout[layout$name == "panel", "l"])
# figureS10$panel2 <- 
#   with(figureS10$insetNetworks$grob[[2]], layout[layout$name == "panel", "l"])
# figureS10$panelBonus <- with(figureS10, {
#   grid::convertWidth(
#     sum(insetNetworks$grob[[1]]$widths[1:(panel1-1)]) - 
#       sum(insetNetworks$grob[[2]]$widths[1:(panel2-1)])
#     , "cm", valueOnly = TRUE
#   )
# })
figureS10$xpanels <- length(unique(figureS10$insetNetworks$Intervention))
figureS10$panelExpansion <- 0.6 # AI suggests this is the default?
# figureS10$panelSpan <- with(figureS10, xpanels - 1 + 2 * panelExpansion)
# figureS10$panelShift <- with(figureS10, (panelBonus / 2) / (width / panelSpan))
figureS10$panelShift <- -0.05 # Good enough, but not perfect!

figureS10$plotNetworks <- ggplot2::ggplot(
  figureS10$insetNetworks
) + ggpp::geom_grob(
  ggplot2::aes(
    x = as.numeric(Intervention) + 
      ifelse(Intervention == "(0)", figureS10$panelShift, 0),
    y = SpeciesPreferences,
    label = grob
  ),
  vp.height = 0.3, vp.width = 0.23, default.alpha = 1
) + ggplot2::theme_minimal(
) + ggplot2::theme(
  panel.grid = ggplot2::element_blank(),
  axis.text.y = ggplot2::element_text(angle = 90, hjust = 0.5, vjust = 1)
) + ggplot2::scale_x_continuous(
  breaks = 1:figureS10$xpanels,
  labels = unique(figureS10$insetNetworks$Intervention),
  limits = with(figureS10, c(1 - panelExpansion, xpanels + panelExpansion)),
  expand = c(0, 0)
) + ggplot2::labs(
  x = "Habitat Type",
  y = "Pool Scenario"
)


figureS10$plotDensities <- ggplot2::ggplot(
  figureS10$insetGrobs
) + ggpp::geom_grob(
  ggplot2::aes(
    x = as.numeric(Intervention) + 
      ifelse(Intervention == "(0)", figureS10$panelShift, 0),
    y = SpeciesPreferences,
    label = grob
  ),
  vp.height = 0.3, vp.width = 0.23, default.alpha = 1
) + ggplot2::theme_minimal(
) + ggplot2::theme(
  panel.grid = ggplot2::element_blank(),
  axis.text.y = ggplot2::element_text(angle = 90, hjust = 0.5, vjust = 1)
) + ggplot2::scale_x_continuous(
  breaks = 1:figureS10$xpanels,
  labels = unique(figureS10$insetNetworks$Intervention),
  limits = with(figureS10, c(1 - panelExpansion, xpanels + panelExpansion)),
  expand = c(0, 0)
) + ggplot2::labs(
  x = "Habitat Type",
  y = "Pool Scenario"
)

ggplot2::ggsave(
  plot = figureS10$plotNetworks,
  filename = file.path(dirImages, "FigureS10_Prototype1.pdf"),
  units = "cm", width = figureS10$width, height = figureS10$height
)
ggplot2::ggsave(
  plot = figureS10$plotNetworks,
  filename = file.path(dirImages, "FigureS10_Prototype1.png"),
  units = "cm", width = figureS10$width, height = figureS10$height
)
ggplot2::ggsave(
  plot = figureS10$plotNetworks,
  filename = file.path(dirImages, "FigureS10_Prototype1.tif"),
  units = "cm", width = figureS10$width, height = figureS10$height
)

ggplot2::ggsave(
  plot = figureS10$plotDensities,
  filename = file.path(dirImages, "FigureS11_Prototype1.pdf"),
  units = "cm", width = figureS10$width, height = figureS10$height
)
ggplot2::ggsave(
  plot = figureS10$plotDensities,
  filename = file.path(dirImages, "FigureS11_Prototype1.png"),
  units = "cm", width = figureS10$width, height = figureS10$height
)
ggplot2::ggsave(
  plot = figureS10$plotDensities,
  filename = file.path(dirImages, "FigureS11_Prototype1.tif"),
  units = "cm", width = figureS10$width, height = figureS10$height
)
