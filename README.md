# Single-cell CAR-T Label Transfer QC and Visualization Pipeline

[![R-CMD-check](https://github.com/username/CARTLabelTransfer/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/username/CARTLabelTransfer/actions/workflows/R-CMD-check.yaml)

A comprehensive R package for analyzing single-cell CAR-T data using Seurat's label transfer methods. This package provides an end-to-end pipeline for projecting query scRNA-seq datasets onto a reference T-cell atlas, complete with automated QC metrics and an interactive Shiny dashboard.

## Features

- **Automated Label Transfer**: Seamlessly project query datasets onto a reference atlas.
- **Robust QC Metrics**: Calculate prediction scores, mapping coverage, and detect outliers.
- **Interactive Dashboard**: Visualize QC metrics and UMAP projections using Shiny and Plotly.
- **Reproducible Workflow**: Packaged functions for consistent analysis across datasets.

## Installation

You can install the development version of CARTLabelTransfer from GitHub with:

```R
# install.packages("devtools")
devtools::install_github("username/CARTLabelTransfer")
```

## Usage

### Basic Workflow

```R
library(CARTLabelTransfer)
library(Seurat)

# Load your data
# reference <- readRDS("path/to/reference.rds")
# query <- readRDS("path/to/query.rds")

# Run the label transfer pipeline
query_mapped <- run_label_transfer(
  query_obj = query,
  reference_obj = reference
)

# Calculate QC metrics
query_mapped <- calculate_prediction_scores(query_mapped)
query_mapped <- detect_outliers(query_mapped)

# Check mapping coverage
coverage <- calculate_mapping_coverage(query_mapped)
print(paste("Mapping Coverage:", coverage, "%"))
```

### Interactive Dashboard

Launch the dashboard to explore the results interactively:

```R
run_dashboard(query_mapped, reference)
```

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
