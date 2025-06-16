#
# This is a Shiny web application. You can run the application by clicking
# the 'Run App' button above.
#
# Find out more about building applications with Shiny here:
#
#    http://shiny.rstudio.com/
#
# This web app was built by Emmett Smith using ChatGPT 4.0 free version on 6/12-13/2025  
# Updated on 6/16/2025 to include NCBI Damage Patterns

library(shiny)
library(tidyverse)
library(UpSetR)
library(ComplexUpset)
library(patchwork)
library(ggplot2)
library(munsell)
library(dplyr)

df <- read.csv("June15_with_damage.csv")
prefixes <- c("NCBI.", "PhyloNorway.")

get_cols_with_reads <- function(prefixes) {
  all_cols <- colnames(df)
  matching_cols <- grep(paste0("^", prefixes, collapse = "|"), all_cols, value = TRUE)
  cols_with_reads <- matching_cols[
    colSums(df[matching_cols] > 0, na.rm = TRUE) > 0
  ]
  cols_with_reads
}

get_damage_cols <- function() {
  grep("^NCBI_Damage\\.", colnames(df), value = TRUE)
}

ui <- fluidPage(
  titlePanel("Taxa Co-occurrence Viewer"),
  sidebarLayout(
    sidebarPanel(
      checkboxGroupInput("prefix_choice", "Select dataset prefix:",
                         choices = c("NCBI.", "PhyloNorway."),
                         selected = "NCBI."),
      helpText("Select which data set(s) you wish to use."),
      
      uiOutput("column_selector"),
      
      radioButtons("filter_type", "Show taxa that...",
                   choices = list(
                     "Have reads in selected columns (any overlap)" = "any_overlap",
                     "Have reads in all selected columns" = "all_selected",
                     "Have reads in all selected columns and no others" = "only_selected"
                   ),
                   selected = "any_overlap"
      ),
      helpText("‘Only’ = no other columns have reads.\n‘Exactly’ = reads only in selected, and all selected must be involved."),
      
      checkboxInput("sort_abundance", "Sort taxa table by total reads", TRUE),
      
      downloadButton("download_taxa", "Download Table as CSV"),
      downloadButton("download_summary", "Download Summary Plot (PNG)"),
      downloadButton("download_upset", "Download UpSet Plot (PNG)")
    ),
    mainPanel(
      tabsetPanel(
        tabPanel("Summary Plot", plotOutput("barPlot")),
        tabPanel("Matching Taxa", tableOutput("taxaTable")),
        tabPanel("UpSet Plot", 
                 plotOutput("upsetPlot"),
                 helpText("This plot shows all unique combinations of read presence across the selected columns.")),
        tabPanel("Damage Viewer", 
                 plotOutput("damagePlot"),
                 verbatimTextOutput("damageStats"),
                 helpText("Damage values represent average postmortem DNA damage per taxon per sample."))
      )
    )
  )
)

server <- function(input, output, session) {
  
  observeEvent(input$prefix_choice, {
    updateSelectInput(session, "selected_cols",
                      choices = get_cols_with_reads(input$prefix_choice),
                      selected = get_cols_with_reads(input$prefix_choice)[1])
  })
  
  output$column_selector <- renderUI({
    selectInput("selected_cols", "Choose columns:",
                choices = get_cols_with_reads(input$prefix_choice),
                multiple = TRUE)
  })
  
  filtered_data <- reactive({
    req(input$selected_cols)
    all_cols <- get_cols_with_reads(input$prefix_choice)
    selected_cols <- input$selected_cols
    other_cols <- setdiff(all_cols, selected_cols)
    
    df_logic <- df %>%
      mutate(
        in_all_selected = rowSums(select(., all_of(selected_cols)) > 0) == length(selected_cols),
        in_any_selected = rowSums(select(., all_of(selected_cols)) > 0) > 0,
        in_other_cols   = rowSums(select(., all_of(other_cols)) > 0) > 0,
        total_selected  = rowSums(select(., all_of(selected_cols)), na.rm = TRUE)
      ) %>%
      mutate(category = case_when(
        input$filter_type == "any_overlap" & in_any_selected ~ "Any Overlap",
        input$filter_type == "all_selected" & in_all_selected ~ "All Selected",
        input$filter_type == "only_selected" & in_all_selected & !in_other_cols ~ "Only Selected",
        TRUE ~ NA_character_
      )) %>%
      filter(!is.na(category))
    
    df_logic
  })
  
  output$barPlot <- renderPlot({
    df_logic <- filtered_data()
    selected_cols <- input$selected_cols
    
    taxa_long <- df_logic %>%
      select(Latin.Name, all_of(selected_cols)) %>%
      pivot_longer(-Latin.Name, names_to = "Sample", values_to = "Reads") %>%
      filter(Reads > 0) %>%
      count(Sample)
    
    ggplot(taxa_long, aes(x = Sample, y = n, fill = Sample)) +
      geom_col(show.legend = FALSE, width = 0.6) +
      geom_text(aes(label = Sample), vjust = -0.5, size = 4, color = "black", fontface = "bold") +
      labs(title = "Number of Taxa in Selected Horizons", x = "Sample", y = "Number of Taxa") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            plot.title = element_text(hjust = 0.5),
            panel.background = element_rect(fill = "white", color = NA),
            plot.background = element_rect(fill = "white", color = NA),
            panel.grid.major.x = element_blank(),
            panel.grid.minor.x = element_blank()) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
  })
  
  output$taxaTable <- renderTable({
    df_logic <- filtered_data()
    selected_cols <- input$selected_cols
    
    out_table <- df_logic %>%
      select(Latin.Name, all_of(selected_cols), total_selected)
    
    if (input$sort_abundance) {
      out_table <- out_table %>%
        arrange(desc(total_selected))
    } else {
      out_table <- out_table %>%
        arrange(Latin.Name)
    }
    
    out_table
  })
  
  output$download_taxa <- downloadHandler(
    filename = function() {
      paste0("filtered_taxa_", input$prefix, "_", input$filter_type, ".csv")
    },
    content = function(file) {
      df_logic <- filtered_data()
      write.csv(df_logic, file, row.names = FALSE)
    }
  )
  
  output$download_summary <- downloadHandler(
    filename = function() {
      paste0("summary_plot_", Sys.Date(), ".png")
    },
    content = function(file) {
      ggsave(file, plot = last_plot(), device = "png", dpi = 300, width = 8, height = 6)
    }
  )
  
  output$download_upset <- downloadHandler(
    filename = function() {
      paste0("upset_plot_", Sys.Date(), ".png")
    },
    content = function(file) {
      req(input$selected_cols)
      selected_cols <- input$selected_cols
      
      upset_df <- df %>%
        select(Latin.Name, all_of(selected_cols)) %>%
        mutate(across(all_of(selected_cols), ~ . > 0)) %>%
        as_tibble()
      
      p <- ComplexUpset::upset(
        upset_df,
        intersect = selected_cols,
        name = "Taxa",
        base_annotations = list('Intersection size' = ComplexUpset::intersection_size()),
        themes = ComplexUpset::upset_default_themes(text = element_text(size = 12))
      )
      
      ggsave(file, plot = p, device = "png", dpi = 300, width = 10, height = 8)
    }
  )
  
  output$upsetPlot <- renderPlot({
    req(input$selected_cols)
    selected_cols <- input$selected_cols
    
    upset_df <- df %>%
      select(Latin.Name, all_of(selected_cols)) %>%
      mutate(across(all_of(selected_cols), ~ . > 0)) %>%
      as_tibble()
    
    ComplexUpset::upset(
      upset_df,
      intersect = selected_cols,
      name = "Taxa",
      base_annotations = list('Intersection size' = ComplexUpset::intersection_size()),
      themes = ComplexUpset::upset_default_themes(text = element_text(size = 12))
    ) + patchwork::plot_annotation(
      title = "UpSet Plot of Taxa Overlap",
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
    )
  })
  
  output$damagePlot <- renderPlot({
    df_logic <- filtered_data()
    damage_cols <- get_damage_cols()
    
    # Subset only taxa in filtered data
    damage_df <- df %>%
      filter(Latin.Name %in% df_logic$Latin.Name) %>%
      select(all_of(damage_cols))
    
    damage_means <- colMeans(damage_df, na.rm = TRUE)
    
    tibble(Sample = names(damage_means), AvgDamage = damage_means) %>%
      ggplot(aes(x = Sample, y = AvgDamage, fill = Sample)) +
      geom_col(show.legend = FALSE, width = 0.6) +
      geom_text(aes(label = round(AvgDamage, 3)), vjust = -0.5, size = 3.5) +
      labs(title = "Average DNA Damage (Selected Taxa)",
           x = "Sample", y = "Average Damage") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            plot.title = element_text(hjust = 0.5),
            panel.grid.minor = element_blank()) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
  })
  
  output$damageStats <- renderPrint({
    selected_taxa <- df %>% filter(Latin.Name %in% filtered_data()$Latin.Name)
    all_damage <- df %>% select(get_damage_cols())
    selected_damage <- selected_taxa %>% select(get_damage_cols())
    
    overall_avg <- mean(unlist(all_damage), na.rm = TRUE)
    selected_avg <- mean(unlist(selected_damage), na.rm = TRUE)
    
    cat("Average Damage (Selected Taxa):", round(selected_avg, 4), "\n")
    cat("Average Damage (All Taxa):     ", round(overall_avg, 4))
  })
}

shinyApp(ui, server)
