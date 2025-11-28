library(shiny)
library(plotly)
library(Seurat)
library(ggplot2)
library(dplyr)

# Retrieve objects from options
query_obj <- getOption("query_obj")
reference_obj <- getOption("reference_obj")

ui <- fluidPage(
  titlePanel("CAR-T Label Transfer QC Dashboard"),
  
  sidebarLayout(
    sidebarPanel(
      h4("Settings"),
      sliderInput("score_threshold", "Prediction Score Threshold:",
                  min = 0, max = 1, value = 0.5, step = 0.05),
      hr(),
      h5("Dataset Info"),
      verbatimTextOutput("dataset_info")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("QC Metrics",
                 plotlyOutput("pred_score_dist"),
                 br(),
                 h4("Mapping Coverage"),
                 verbatimTextOutput("coverage_stats")
        ),
        tabPanel("UMAP Projection",
                 fluidRow(
                   column(6, h4("Reference UMAP"), plotlyOutput("ref_umap")),
                   column(6, h4("Query Projected UMAP"), plotlyOutput("query_umap"))
                 )
        ),
        tabPanel("Data Table",
                 DT::dataTableOutput("meta_table")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  
  output$dataset_info <- renderPrint({
    cat("Query Cells:", ncol(query_obj), "\n")
    cat("Reference Cells:", ncol(reference_obj), "\n")
  })
  
  output$pred_score_dist <- renderPlotly({
    p <- ggplot(query_obj@meta.data, aes(x = prediction.score.max)) +
      geom_histogram(binwidth = 0.02, fill = "#69b3a2", color = "#e9ecef") +
      geom_vline(xintercept = input$score_threshold, color = "red", linetype = "dashed") +
      theme_minimal() +
      labs(title = "Prediction Score Distribution", x = "Score", y = "Count")
    
    ggplotly(p)
  })
  
  output$coverage_stats <- renderPrint({
    n_high_conf <- sum(query_obj$prediction.score.max >= input$score_threshold)
    pct <- round((n_high_conf / ncol(query_obj)) * 100, 2)
    cat("Cells above threshold:", n_high_conf, "\n")
    cat("Percentage:", pct, "%")
  })
  
  output$ref_umap <- renderPlotly({
    # Assuming reference has "umap"
    DimPlot(reference_obj, reduction = "umap", group.by = "celltype", label = TRUE) + 
      NoLegend() + ggtitle("Reference")
  })
  
  output$query_umap <- renderPlotly({
    # Assuming query has "ref.umap" from projection
    if ("ref.umap" %in% names(query_obj@reductions)) {
      DimPlot(query_obj, reduction = "ref.umap", group.by = "predicted.id", label = TRUE) + 
        NoLegend() + ggtitle("Projected Query")
    } else {
      ggplot() + annotate("text", x = 0.5, y = 0.5, label = "No ref.umap found") + theme_void()
    }
  })
  
  output$meta_table <- DT::renderDataTable({
    query_obj@meta.data %>% 
      select(predicted.id, prediction.score.max, is_outlier) %>%
      head(100) # Show first 100 for performance
  })
}

shinyApp(ui = ui, server = server)
