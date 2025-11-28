#' Calculate Prediction Scores
#'
#' Extracts the maximum prediction score for each cell.
#'
#' @param query_obj A Seurat object after label transfer.
#' @return A Seurat object with 'prediction.score.max' in metadata.
#' @export
calculate_prediction_scores <- function(query_obj) {
  # The prediction scores are usually in the metadata with prefix "prediction.score."
  # We want the max score across all classes for each cell.
  
  # Identify prediction score columns
  pred_cols <- grep("^prediction\\.score\\.", colnames(query_obj@meta.data), value = TRUE)
  # Exclude 'prediction.score.max' if it already exists to avoid self-reference
  pred_cols <- setdiff(pred_cols, "prediction.score.max")
  
  if (length(pred_cols) == 0) {
    warning("No prediction score columns found.")
    return(query_obj)
  }
  
  # Calculate max score
  query_obj$prediction.score.max <- apply(query_obj@meta.data[, pred_cols], 1, max)
  
  return(query_obj)
}

#' Calculate Mapping Coverage
#'
#' Calculates the percentage of cells with a prediction score above a threshold.
#'
#' @param query_obj A Seurat object.
#' @param threshold Score threshold (default: 0.5).
#' @return A numeric value representing percentage coverage.
#' @export
calculate_mapping_coverage <- function(query_obj, threshold = 0.5) {
  if (!"prediction.score.max" %in% colnames(query_obj@meta.data)) {
    query_obj <- calculate_prediction_scores(query_obj)
  }
  
  n_total <- ncol(query_obj)
  n_mapped <- sum(query_obj$prediction.score.max >= threshold)
  
  coverage <- (n_mapped / n_total) * 100
  return(coverage)
}

#' Detect Outliers
#'
#' Flags cells as outliers if their max prediction score is below a threshold.
#'
#' @param query_obj A Seurat object.
#' @param threshold Score threshold (default: 0.4).
#' @return A Seurat object with 'is_outlier' column in metadata.
#' @export
detect_outliers <- function(query_obj, threshold = 0.4) {
  if (!"prediction.score.max" %in% colnames(query_obj@meta.data)) {
    query_obj <- calculate_prediction_scores(query_obj)
  }
  
  query_obj$is_outlier <- query_obj$prediction.score.max < threshold
  
  return(query_obj)
}
