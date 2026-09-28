##### FUNCTION: ###############################################################
# Different Scales mean we have to separate out the data, so we define a
# function to perform the plotting repeatedly/consistently.
plotTextHeatmap2 <- function(
    data, legendName, colorFactorColumn,
    legendtrans = "identity",
    scalestrans = scales::label_percent(accuracy = 0.1)
) {
  ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = InterventionInitial,
      y = InterventionFinal,
      fill = {{ colorFactorColumn }}
    )
  ) + ggplot2::geom_tile(
    width = 1, height = 1, color = NA
  ) + ggplot2::geom_tile(
    data = function(x) x |> tidytable::filter(Emphasis),
    fill = NA, color = "black", linewidth = 1
  ) + ggplot2::geom_text(
    ggplot2::aes(label = scalestrans(Average))
    # ) + ggplot2::facet_grid(#
  ) + ggh4x::facet_nested_wrap(
    . ~ Metric + Time
  ) + ggplot2::theme_minimal(
  ) + ggplot2::theme(
    strip.text = ggplot2::element_text(size = 12),
    legend.key = ggplot2::element_rect(color = "black")
  ) + ggplot2::labs(
    fill = legendName,
    x = "Initial Habitat Type",
    y = "Final Habitat Type"
  ) + ggplot2::coord_fixed(
  )
}
