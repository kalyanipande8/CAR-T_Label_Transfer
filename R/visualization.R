#' Plot QC Summary
#'
#' Generates a static summary plot of prediction scores.
#'
#' @param query_obj A Seurat object.
#' @return A ggplot object.
#' @export
plot_qc_summary <- function(query_obj) {
  if (!"prediction.score.max" %in% colnames(query_obj@meta.data)) {
    stop("Prediction scores not found. Run calculate_prediction_scores() first.")
  }
  
  p <- ggplot2::ggplot(query_obj@meta.data, ggplot2::aes(x = prediction.score.max)) +
    ggplot2::geom_histogram(binwidth = 0.05, fill = "steelblue", color = "white") +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = "Distribution of Max Prediction Scores",
                  x = "Max Prediction Score",
                  y = "Count")
  
  return(p)
}

#' Run Interactive Dashboard
#'
#' Launches the Shiny dashboard for exploring QC metrics and projections.
#'
#' @param query_obj A Seurat object (processed).
#' @param reference_obj A Seurat object (reference).
#' @export
run_dashboard <- function(query_obj, reference_obj) {
  # Save objects to a temporary environment or pass them directly if possible.
  # For simplicity in this package structure, we'll pass them as arguments to the app options
  # or rely on the user to have them in the global environment if we were just scripting.
  # But for a package, it's better to pass them to the shinyApp call or set shinyOptions.
  
  shiny::shinyOptions(query_obj = query_obj, reference_obj = reference_obj)
  
  app_dir <- system.file("shiny", package = "CARTLabelTransfer")
  if (app_dir == "") {
    # Fallback for development if package isn't installed yet
    app_dir <- file.path(getwd(), "inst", "shiny")
  }
  
  shiny::runApp(app_dir, display.mode = "normal")
}
