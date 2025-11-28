#' Run Label Transfer Pipeline
#'
#' This function performs the complete label transfer pipeline:
#' 1. Finds transfer anchors between reference and query.
#' 2. Maps the query to the reference.
#' 3. Projects the query onto the reference UMAP.
#'
#' @param query_obj A Seurat object containing the query dataset.
#' @param reference_obj A Seurat object containing the reference dataset.
#' @param ref_umap_model A UMAP model object (optional). If NULL, assumes reference has a UMAP reduction.
#' @param reference_reduction Name of the reduction to use for anchor finding (default: "pca").
#' @param normalization_method Normalization method to use (default: "LogNormalize").
#'
#' @return A Seurat object with projected labels and embeddings.
#' @export
run_label_transfer <- function(query_obj, reference_obj, ref_umap_model = NULL,
                               reference_reduction = "pca", normalization_method = "LogNormalize") {
  
  message("Starting Label Transfer Pipeline...")
  
  # Ensure query is normalized
  if (normalization_method == "SCT") {
    if (!"SCT" %in% names(query_obj@assays)) {
      message("Running SCTransform on query...")
      query_obj <- Seurat::SCTransform(query_obj, verbose = FALSE)
    }
  } else {
    message("Normalizing query data...")
    query_obj <- Seurat::NormalizeData(query_obj, verbose = FALSE)
    query_obj <- Seurat::FindVariableFeatures(query_obj, selection.method = "vst", verbose = FALSE)
  }
  
  # Project Query
  query_obj <- project_query(query_obj, reference_obj, reference_reduction, normalization_method)
  
  message("Label Transfer Complete.")
  return(query_obj)
}

#' Project Query onto Reference
#'
#' Helper function to run FindTransferAnchors and MapQuery.
#'
#' @param query_obj Query Seurat object.
#' @param reference_obj Reference Seurat object.
#' @param reference_reduction Reduction to use (e.g., "pca", "spca").
#' @param normalization_method "LogNormalize" or "SCT".
#'
#' @return Query Seurat object with "predicted.id" and "ref.umap".
#' @export
project_query <- function(query_obj, reference_obj, reference_reduction = "pca", normalization_method = "LogNormalize") {
  
  message("Finding Transfer Anchors...")
  anchors <- Seurat::FindTransferAnchors(
    reference = reference_obj,
    query = query_obj,
    normalization.method = normalization_method,
    reference.reduction = reference_reduction,
    dims = 1:30,
    verbose = FALSE
  )
  
  message("Mapping Query to Reference...")
  query_obj <- Seurat::MapQuery(
    anchorset = anchors,
    reference = reference_obj,
    query = query_obj,
    refdata = list(celltype = "celltype"), # Assumes 'celltype' column in reference metadata
    reference.reduction = reference_reduction,
    reduction.model = "umap",
    verbose = FALSE
  )
  
  return(query_obj)
}
