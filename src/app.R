# ==============================================================================
# Taxa Co-occurrence Viewer — Shiny App User Guide
# ==============================================================================
#
# Purpose:
# This Shiny app compares taxonomically classified DNA sequencing data from one
# or more alignment/classification CSV files. It helps identify taxa shared among
# samples, taxa unique to selected samples, taxa that do not match the selected
# overlap rule, and summary patterns of taxonomic overlap. It creates a summary
# plot, matching taxa table, non-matching taxa table, UpSet plot, Venn diagram,
# and optional DNA damage summary if damage information is present in the
# uploaded data.
#
# Required input:
# Upload one or more CSV files using the sidebar upload button.
#
# Each CSV must contain at least the following columns:
#   - taxid_at_target_level : taxonomic identifier for the classified taxon
#   - read_count            : number of reads assigned to that taxon
#   - sample_id             : sample or dataset name
#
# The app also recognizes these optional taxonomy columns:
#   - Domain
#   - Kingdom
#   - Phylum
#   - Class
#   - Order
#   - Family
#   - Genus
#   - Species
#
# If any of these taxonomy columns are missing, they are filled with NA.
#
# The app also recognizes these optional DNA damage columns:
#   - ds_min
#   - ds_max
#   - ds_avg
#   - ds_std
#
# The Damage Viewer uses ds_avg if available.
#
# The app also recognizes these optional alignment metric columns:
#   - nm_min, nm_max, nm_avg, nm_std
#   - as_min, as_max, as_avg, as_std
#   - xm_min, xm_max, xm_avg, xm_std
#
# The Alignment Metrics Viewer uses:
#   - nm_avg : average edit distance
#   - as_avg : average alignment score
#   - xm_avg : average number of mismatches
#
# Basic workflow:
#   1. Upload 2 or more CSV files, or upload one CSV containing multiple
#      sample_id values.
#   2. Select the samples/datasets to compare using the "Choose samples" menu.
#   3. Set the minimum read threshold for considering a taxon present.
#   4. Choose whether to include Bacteria, Eukaryotes, or both using the
#      domain filter.
#   5. If Eukaryotes are selected, optionally filter eukaryotic taxa by
#      Kingdom:
#        - Viridiplantae
#        - Metazoa
#        - Other eukaryotes
#   6. If Metazoa are selected, optionally filter metazoan taxa by Class:
#        - Insecta
#        - Mammalia
#        - Bivalvia
#        - Amphibia
#        - Aves
#   7. Choose the taxa overlap display option:
#        - Option 1, Most Inclusive:
#            A taxon is kept if it appears in one or more selected samples.
#            The taxon may also appear in unselected samples.
#        - Option 2, Somewhat Restrictive:
#            A taxon is kept only if it appears in all selected samples.
#            The taxon may also appear in unselected samples.
#        - Option 3, Most Restrictive:
#            A taxon is kept only if it appears in all selected samples and
#            is absent from unselected samples.
#   8. Optionally enter custom plot titles and choose whether to include filter
#      details as captions under downloaded/displayed plots.
#   9. Review the Summary Plot, Matching Taxa table, Non-matching Taxa table,
#      UpSet Plot, Venn Diagram, and Damage Viewer tabs.
#  10. Download the matching taxa table, non-matching taxa table, summary plot,
#      UpSet plot, Venn diagram, or damage plot if desired.
#
# Presence/absence threshold:
# A taxon is considered present in a sample when:
#
#   read_count >= Minimum reads
#
# Setting the threshold to 1 gives the original read_count > 0 behavior.
# Increasing the threshold can help remove very low-abundance taxa.
#
# Domain filter:
# The "Include domains" checkbox allows filtering taxa by the Domain column.
# The current options are:
#   - Bacteria
#   - Eukaryotes
#
# One or both can be selected. At least one domain must be selected.
#
# The domain filter detects these groups by looking for text patterns in the
# Domain column:
#   - "bacter" for bacteria
#   - "eukary" for eukaryotes
#
# Eukaryote Kingdom filter:
# If Eukaryotes are selected in the domain filter, an additional Kingdom-level
# filter appears. This filter uses the Kingdom column.
#
# Available eukaryote Kingdom options are:
#   - Viridiplantae
#   - Metazoa
#   - Other eukaryotes
#
# "Other eukaryotes" includes eukaryotic taxa whose Kingdom value is not detected
# as Viridiplantae or Metazoa, including blank or missing Kingdom values.
#
# Metazoa Class filter:
# If Metazoa is selected in the eukaryote Kingdom filter, an additional
# Class-level filter appears. This filter uses the Class column.
#
# Available Metazoa Class options are:
#   - Insecta
#   - Mammalia
#   - Bivalvia
#   - Amphibia
#   - Aves
#
# Metazoa rows whose Class value does not match one of the selected Class options
# are excluded.
#
# Note:
# The taxonomy filters use text-pattern matching, not exact database lineage
# validation. For example:
#   - Domain containing "bacter" is treated as Bacteria.
#   - Domain containing "eukary" is treated as Eukaryotes.
#   - Kingdom containing "viridiplantae" is treated as Viridiplantae.
#   - Kingdom containing "metazoa" is treated as Metazoa.
#   - Class containing "insecta", "mammalia", "bivalvia", "amphibia", or
#     "aves" is assigned to the corresponding Metazoa class filter.
#
# Taxa overlap display options:
# These options control which taxa are included in the filtered dataset used by
# the Summary Plot, Matching Taxa table, Non-matching Taxa table, UpSet Plot,
# Venn Diagram, and Damage Viewer.
#
#   Option 1: Most Inclusive
#     Matching taxa are detected in at least one selected sample. Taxa may also
#     be present in unselected samples. This is usually the best option for the
#     Venn Diagram because it preserves the full overlap structure among the
#     selected samples.
#
#     Non-matching taxa are taxa that pass the taxonomy filters but are not
#     detected in any selected sample.
#
#   Option 2: Somewhat Restrictive
#     Matching taxa are detected in every selected sample. Taxa may also be
#     present in unselected samples.
#
#     Non-matching taxa are taxa that pass the taxonomy filters but are not
#     detected in every selected sample.
#
#   Option 3: Most Restrictive
#     Matching taxa are detected in every selected sample and absent from all
#     unselected samples.
#
#     Non-matching taxa are taxa that pass the taxonomy filters but either are
#     not detected in every selected sample or are also detected in one or more
#     unselected samples.
#
# Plot titles and metadata captions:
# Optional text boxes allow the user to provide custom titles for the Summary
# Plot, UpSet Plot, Venn Diagram, and Damage Plot. If no custom title is entered,
# the app uses the default title for that plot.
#
# The "Include filter details under plots" option adds a caption under plots
# describing the uploaded files, selected samples, minimum read threshold,
# selected domains, selected eukaryote kingdoms, selected Metazoa classes, and
# selected taxa overlap option. These captions are included in downloaded plot
# images and can be turned off for cleaner presentation/publication figures.
#
# Summary Plot:
# The Summary Plot shows the number of filtered matching taxa detected in each
# selected sample. Bars are color-coded by sample using a color-blind-friendly
# palette.
#
# Matching Taxa table:
# The Matching Taxa tab displays taxa that pass the selected filters and match
# the selected taxa overlap display option.
#
# The table includes:
#   - best available taxon label
#   - taxid_at_target_level
#   - taxonomy columns
#   - read counts for the selected samples
#   - total reads across selected samples
#
# The table can be sorted by total reads or alphabetically by taxon label.
#
# Non-matching Taxa table:
# The Non-matching Taxa tab displays taxa that pass the selected
# domain/kingdom/class filters but do not match the selected taxa overlap display
# option.
#
# The table includes:
#   - reason the taxon is considered non-matching
#   - best available taxon label
#   - taxid_at_target_level
#   - taxonomy columns
#   - read counts for the selected samples
#   - total reads across selected samples
#
# The table can be sorted by total reads or alphabetically by taxon label.
#
# UpSet Plot:
# The UpSet Plot visualizes overlap among selected samples for the filtered
# matching taxa.
#
# The left-side Set Size bars use the same sample colors as the Summary Plot and
# show the number of taxa detected in each selected sample. The matrix rows are
# labeled by sample. Filled black circles indicate samples included in each
# intersection, and open/pale circles indicate samples not included in that
# intersection. The intersection-size bars show the number of taxa shared by
# each displayed combination of samples.
#
# The UpSet plot is most useful for comparing more than 3 or 4 samples.
#
# Venn Diagram:
# The Venn Diagram visualizes taxa overlap among selected samples using the same
# filtered matching taxa as the other outputs. Venn diagrams are displayed for
# 2 to 4 selected samples. For more than 4 selected samples, use the UpSet Plot
# instead.
#
# The Venn Diagram is most informative when the taxa overlap display option is
# set to Option 1, Most Inclusive.
#
# Damage Viewer:
# If the uploaded CSV files contain a ds_avg column, the Damage Viewer summarizes
# average DNA damage for the filtered matching taxa in the selected samples.
#
# It reports:
#   - Average Damage (Selected Taxa)
#   - Average Damage (All Taxa)
#
# If ds_avg is missing, or if no usable ds_avg values pass the current filters,
# the app displays a message indicating that damage data are unavailable.
#
# Download options:
#   - Download Matching Taxa Table (CSV):
#       Downloads the currently filtered matching taxa table.
#   - Download Non-matching Taxa Table (CSV):
#       Downloads the currently filtered non-matching taxa table.
#   - Download Summary Plot (PNG):
#       Downloads the current summary plot.
#   - Download UpSet Plot (PNG):
#       Downloads the current UpSet plot.
#   - Download Venn Diagram (PNG):
#       Downloads the current Venn diagram.
#   - Download Damage Plot (PNG):
#       Downloads the current DNA damage summary plot if ds_avg values are
#       available.
#
# Color palette:
# The app uses the Okabe-Ito color palette for up to 8 samples. This palette is
# commonly used for color-blind-friendly categorical visualization. If more than
# 8 samples are selected, the app falls back to a viridis-based palette.
#
# Duplicate rows:
# If duplicate rows are found for the same sample_id and taxid_at_target_level,
# the app warns the user and sums read counts during processing.
#
# Package handling:
# The app checks for required R packages at startup and attempts to install any
# missing packages from CRAN before loading them.
#
# R packages used:
#   - shiny         version 1.11.1
#   - tidyverse     version 2.0.0
#   - ComplexUpset  version 1.3.6
#   - patchwork     version 1.3.2
#   - ggvenn        version 0.1.19
#   - scales        version 1.4.0
#
# Note: Package versions are printed to the R console when the app starts so the
# exact software environment can be recorded for reproducibility.
#
# AI-assisted coding acknowledgment:
# Portions of this Shiny application were developed with coding assistance from
# OpenAI's ChatGPT. The author reviewed, tested, and modified the generated code
# for the final application.
#
#   OpenAI. ChatGPT. Assistance with R/Shiny code development. Accessed
#   29 June 2026. https://chat.openai.com/
#
# ==============================================================================

# library(shiny)
# library(tidyverse)
# library(ComplexUpset)
# library(patchwork)
# library(ggvenn)

# ---------- packages ----------

required_packages <- c(
  "shiny",
  "tidyverse",
  "ComplexUpset",
  "patchwork",
  "ggvenn",
  "scales"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  message(
    "Installing missing package(s): ",
    paste(missing_packages, collapse = ", ")
  )
  
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}

invisible(lapply(required_packages, function(pkg) {
  suppressPackageStartupMessages(
    library(pkg, character.only = TRUE)
  )
}))

# ---------- package versions ----------
# These are printed when the app starts so the R/package versions used for a run
# can be recorded for reproducibility.

cat("\nSoftware versions used by Taxa Co-occurrence Viewer:\n")
cat("  R:            ", R.version.string, "\n")
cat("  shiny:        ", as.character(utils::packageVersion("shiny")), "\n")
cat("  tidyverse:    ", as.character(utils::packageVersion("tidyverse")), "\n")
cat("  ComplexUpset: ", as.character(utils::packageVersion("ComplexUpset")), "\n")
cat("  patchwork:    ", as.character(utils::packageVersion("patchwork")), "\n")
cat("  ggvenn:       ", as.character(utils::packageVersion("ggvenn")), "\n")
cat("  scales:       ", as.character(utils::packageVersion("scales")), "\n\n")

# ---------- helpers ----------

read_alignment_csv <- function(path) {
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  
  required <- c("taxid_at_target_level", "read_count", "sample_id")
  miss <- setdiff(required, names(x))
  if (length(miss) > 0) stop("Missing required columns: ", paste(miss, collapse = ", "))
  
  # Ensure expected taxonomy cols exist (fill with NA if absent)
  tax_cols <- c("Domain","Kingdom","Phylum","Class","Order","Family","Genus", "Species")
  for (nm in setdiff(tax_cols, names(x))) x[[nm]] <- NA
  
  # Damage columns optional
  dmg_cols <- c("ds_min","ds_max","ds_avg","ds_std")
  
  # Alignment metric columns optional
  aln_metric_cols <- c(
    "nm_min","nm_max","nm_avg","nm_std",
    "as_min","as_max","as_avg","as_std",
    "xm_min","xm_max","xm_avg","xm_std"
  )
  
  metric_cols <- c(dmg_cols, aln_metric_cols)
  
  for (nm in setdiff(metric_cols, names(x))) x[[nm]] <- NA
  
  x %>%
    mutate(
      taxid_at_target_level = as.character(taxid_at_target_level),
      sample_id = as.character(sample_id),
      read_count = suppressWarnings(as.numeric(read_count)),
      read_count = replace_na(read_count, 0),
      across(all_of(metric_cols), ~ suppressWarnings(as.numeric(.x)))
    )
}

make_wide_reads <- function(df_long) {
  # Aggregate in case duplicates exist within a sample
  df_long %>%
    group_by(taxid_at_target_level, sample_id) %>%
    summarise(read_count = sum(read_count, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(
      names_from = sample_id,
      values_from = read_count,
      values_fill = 0
    )
}

make_taxonomy_map <- function(df_long) {
  # One row per taxid with best-available taxonomy labels
  df_long %>%
    select(taxid_at_target_level, Domain, Kingdom, Phylum, Class, Order, Family, Genus, Species) %>%
    group_by(taxid_at_target_level) %>%
    summarise(across(everything(), ~ dplyr::first(na.omit(.x))), .groups = "drop")
}

taxon_label_from_taxonomy <- function(tax_map) {
  tax_map %>%
    mutate(
      taxon_label = coalesce(Species, Genus, Family, Order, Class, Phylum, Kingdom, Domain, taxid_at_target_level),
      taxon_label = ifelse(is.na(taxon_label) | taxon_label == "", taxid_at_target_level, taxon_label)
    )
}

# ---------- UI ----------

ui <- fluidPage(
  titlePanel("Taxa Co-occurrence Viewer (Alignment CSV Upload)"),
  sidebarLayout(
    sidebarPanel(
      fileInput("files", "Upload alignment CSV(s)", multiple = TRUE, accept = ".csv"),
      helpText("Upload 2+ CSVs or one CSV containing multiple sample_id values."),
      uiOutput("sample_selector"),
      
      numericInput(
        "min_reads",
        "Minimum reads to count a taxon as present (per sample):",
        value = 200, min = 0, step = 1
      ),
      helpText("Default is 200 reads. Set to 1 for the original >0 behavior. Presence/absence is defined as read_count >= min_reads."),
      
      checkboxGroupInput(
        "domain_filter",
        "Include domains:",
        choices = c(
          "Bacteria" = "bacteria",
          "Eukaryotes" = "eukaryotes"
        ),
        selected = c("bacteria", "eukaryotes"),
        inline = TRUE
      ),
      
      uiOutput("eukaryote_kingdom_filter_ui"),
      uiOutput("metazoa_class_filter_ui"),
      
      radioButtons(
        "filter_type", "Taxa overlap display options:",
        choices = list(
          "Option 1: Most Inclusive. If a taxon appears in one or more of the selected samples it is kept. The taxon may appear in unselected samples as well." = "any_overlap",
          "Option 2: Somewhat Restrictive. A taxon is kept only if it appears in all of the selected samples. The taxon may appear in unselected samples as well." = "all_selected",
          "Option 3: Most Restrictive. A taxon is kept only if it appears in all of the selected samples and is absent from unselected samples." = "only_selected"
        ),
        selected = "any_overlap"
      ),
      helpText("Detected means read_count >= the minimum reads threshold. The best option for Venn diagram is Option 1."),
      
      checkboxInput(
        "include_plot_metadata",
        "Include filter details under plots",
        TRUE
      ),
      
      textInput(
        "summary_title",
        "Optional Summary Plot title:",
        value = "",
        placeholder = "Default: Number of Taxa Detected (Filtered Set)"
      ),
      
      textInput(
        "upset_title",
        "Optional UpSet Plot title:",
        value = "",
        placeholder = "Default: UpSet Plot of Taxa Overlap (Filtered Taxa)"
      ),
      
      textInput(
        "venn_title",
        "Optional Venn Diagram title:",
        value = "",
        placeholder = "Default: Venn Diagram of Taxa Overlap (Filtered Taxa)"
      ),
      
      textInput(
        "damage_title",
        "Optional Damage Plot title:",
        value = "",
        placeholder = "Default: Average DNA Damage (ds_avg) for Filtered Taxa"
      ),
      
      textInput(
        "alignment_metrics_title",
        "Optional Alignment Metrics Plot title:",
        value = "",
        placeholder = "Default: Average Alignment Metrics for Filtered Taxa"
      ),
      
      checkboxInput("sort_abundance", "Sort taxa table by total reads", TRUE),
      
      downloadButton("download_taxa", "Download Matching Taxa Table (CSV)"),
      downloadButton("download_nonmatching_taxa", "Download Non-matching Taxa Table (CSV)"),
      downloadButton("download_summary", "Download Summary Plot (PNG)"),
      downloadButton("download_upset", "Download UpSet Plot (PNG)"),
      downloadButton("download_venn", "Download Venn Diagram (PNG)"),
      downloadButton("download_damage", "Download Damage Plot (PNG)"),
      downloadButton("download_alignment_metrics", "Download Alignment Metrics Plot (PNG)")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("Summary Plot", plotOutput("barPlot", height = 400)),
        tabPanel("Matching Taxa", tableOutput("taxaTable")),
        tabPanel(
          "Non-matching Taxa",
          tableOutput("nonMatchingTaxaTable"),
          helpText("These taxa pass the domain/kingdom/class filters but do not match the selected taxa overlap display option.")
        ),
        tabPanel("UpSet Plot", plotOutput("upsetPlot", height = 500)),
        tabPanel(
          "Venn Diagram",
          plotOutput("vennPlot", height = 550),
          helpText("Venn diagrams are displayed for 2–4 selected samples. For more than 4 samples, use the UpSet Plot.")
        ),
        tabPanel("Damage Viewer",
                 plotOutput("damagePlot", height = 400),
                 verbatimTextOutput("damageStats"),
                 helpText("Uses ds_avg if present.")),
        
        tabPanel("Alignment Metrics Viewer",
                 plotOutput("alignmentMetricsPlot", height = 800),
                 verbatimTextOutput("alignmentMetricsStats"),
                 helpText("Uses nm_avg, as_avg, and xm_avg if present. nm = edit distance, as = alignment score, xm = mismatches."))
      )
    )
  )
)

# ---------- server ----------

server <- function(input, output, session) {
  
  df_long <- reactive({
    req(input$files)
    dfs <- lapply(input$files$datapath, read_alignment_csv)
    out <- bind_rows(dfs)
    
    # Not an error; we aggregate duplicates later. But warn so you know.
    dup <- out %>%
      count(sample_id, taxid_at_target_level, name = "n") %>%
      filter(n > 1)
    
    if (nrow(dup) > 0) {
      warning(
        "Duplicate rows found for the same (sample_id, taxid_at_target_level). They will be summed.\n",
        paste(utils::capture.output(print(head(dup, 10))), collapse = "\n")
      )
    }
    
    out
  })
  
  samples <- reactive({
    req(df_long())
    sort(unique(df_long()$sample_id))
  })
  
  output$sample_selector <- renderUI({
    req(samples())
    selectInput("selected_samples", "Choose samples:", choices = samples(),
                selected = samples()[1], multiple = TRUE)
  })
  
  tax_map <- reactive({
    req(df_long())
    df_long() %>%
      make_taxonomy_map() %>%
      taxon_label_from_taxonomy()
  })
  
  sample_palette <- function(sample_names) {
    sample_names <- as.character(sample_names)
    
    okabe_ito <- c(
      "#E69F00", # orange
      "#56B4E9", # sky blue
      "#009E73", # bluish green
      "#F0E442", # yellow
      "#0072B2", # blue
      "#D55E00", # vermillion
      "#CC79A7", # reddish purple
      "#000000"  # black
    )
    
    if (length(sample_names) <= length(okabe_ito)) {
      cols <- okabe_ito[seq_along(sample_names)]
    } else {
      warning("More than 8 samples selected. Okabe-Ito has only 8 highly color-blind-friendly colors; additional colors will use a fallback palette.")
      cols <- scales::viridis_pal(option = "D")(length(sample_names))
    }
    
    setNames(cols, sample_names)
  }
  
  pretty_values <- function(x, labels = NULL, none = "None selected") {
    if (is.null(x) || length(x) == 0) return(none)
    
    x <- as.character(x)
    
    if (!is.null(labels)) {
      out <- unname(labels[x])
      out[is.na(out)] <- x[is.na(out)]
    } else {
      out <- x
    }
    
    paste(out, collapse = ", ")
  }
  
  plot_title_or_default <- function(user_title, default_title) {
    if (is.null(user_title) || trimws(user_title) == "") {
      default_title
    } else {
      trimws(user_title)
    }
  }
  
  plot_options_caption <- reactive({
    req(input$files)
    
    domain_labels <- c(
      bacteria = "Bacteria",
      eukaryotes = "Eukaryotes"
    )
    
    kingdom_labels <- c(
      viridiplantae = "Viridiplantae",
      metazoa = "Metazoa",
      other = "Other eukaryotes"
    )
    
    class_labels <- c(
      insecta = "Insecta",
      mammalia = "Mammalia",
      bivalvia = "Bivalvia",
      amphibia = "Amphibia",
      aves = "Aves"
    )
    
    overlap_label <- switch(
      input$filter_type,
      any_overlap = "Option 1: taxa found in one or more selected samples; may also occur in unselected samples",
      all_selected = "Option 2: taxa found in all selected samples; may also occur in unselected samples",
      only_selected = "Option 3: taxa found in all selected samples and absent from unselected samples",
      input$filter_type
    )
    
    euk_selected <- "eukaryotes" %in% input$domain_filter
    
    kingdom_text <- if (euk_selected) {
      pretty_values(input$eukaryote_kingdom_filter, kingdom_labels)
    } else {
      "Not used"
    }
    
    metazoa_selected <- euk_selected &&
      !is.null(input$eukaryote_kingdom_filter) &&
      "metazoa" %in% input$eukaryote_kingdom_filter
    
    class_text <- if (metazoa_selected) {
      pretty_values(input$metazoa_class_filter, class_labels)
    } else {
      "Not used"
    }
    
    lines <- c(
      paste0("Files: ", paste(input$files$name, collapse = ", ")),
      paste0("Selected samples: ", pretty_values(input$selected_samples)),
      paste0("Minimum reads threshold: ", input$min_reads),
      paste0("Domains: ", pretty_values(input$domain_filter, domain_labels)),
      paste0("Eukaryote kingdoms: ", kingdom_text),
      paste0("Metazoa classes: ", class_text),
      paste0("Taxa overlap option: ", overlap_label)
    )
    
    paste(stringr::str_wrap(lines, width = 130), collapse = "\n")
  })
  
  plot_caption_or_null <- function() {
    if (isTRUE(input$include_plot_metadata)) {
      plot_options_caption()
    } else {
      NULL
    }
  }
  
  present_samples_text <- function(df, sample_cols, thr) {
    sample_cols <- intersect(sample_cols, names(df))
    
    if (length(sample_cols) == 0 || nrow(df) == 0) {
      return(rep("None", nrow(df)))
    }
    
    sort_sample_ids <- function(x) {
      x <- as.character(x)
      x_num <- suppressWarnings(as.numeric(x))
      
      if (all(!is.na(x_num))) {
        x[order(x_num)]
      } else {
        x[order(x)]
      }
    }
    
    sample_cols <- sort_sample_ids(sample_cols)
    
    vals <- df[, sample_cols, drop = FALSE]
    vals[] <- lapply(vals, function(x) suppressWarnings(as.numeric(x)))
    
    apply(vals, 1, function(x) {
      present <- sample_cols[!is.na(x) & x >= thr]
      present <- sort_sample_ids(present)
      
      if (length(present) == 0) {
        "None"
      } else {
        paste(present, collapse = ", ")
      }
    })
  }
  
  wide_reads <- reactive({
    req(df_long())
    make_wide_reads(df_long())
  })
  
  # Join label/taxonomy onto wide matrix for display (keeps sample columns too)
  wide_labeled <- reactive({
    req(wide_reads(), tax_map())
    wide_reads() %>%
      left_join(tax_map(), by = "taxid_at_target_level")
  })
  
  output$eukaryote_kingdom_filter_ui <- renderUI({
    req(input$domain_filter)
    
    if (!("eukaryotes" %in% input$domain_filter)) {
      return(NULL)
    }
    
    checkboxGroupInput(
      "eukaryote_kingdom_filter",
      "Eukaryote kingdoms to include:",
      choices = c(
        "Viridiplantae" = "viridiplantae",
        "Metazoa" = "metazoa",
        "Other eukaryotes" = "other"
      ),
      selected = c("viridiplantae", "metazoa", "other"),
      inline = FALSE
    )
  })
  
  output$metazoa_class_filter_ui <- renderUI({
    req(input$domain_filter)
    
    if (!("eukaryotes" %in% input$domain_filter)) {
      return(NULL)
    }
    
    if (is.null(input$eukaryote_kingdom_filter) ||
        !("metazoa" %in% input$eukaryote_kingdom_filter)) {
      return(NULL)
    }
    
    checkboxGroupInput(
      "metazoa_class_filter",
      "Metazoa classes to include:",
      choices = c(
        "Insecta" = "insecta",
        "Mammalia" = "mammalia",
        "Bivalvia" = "bivalvia",
        "Amphibia" = "amphibia",
        "Aves" = "aves"
      ),
      selected = c("insecta", "mammalia", "bivalvia", "amphibia", "aves"),
      inline = FALSE
    )
  })
  
  filtered_data <- reactive({
    req(wide_labeled(), input$selected_samples, input$min_reads)
    validate(need(length(input$domain_filter) > 0, "Select at least one domain to include."))
    
    dfw <- wide_labeled()
    
    dfw <- dfw %>%
      mutate(
        .domain_group = case_when(
          str_detect(str_to_lower(replace_na(as.character(Domain), "")), "bacter") ~ "bacteria",
          str_detect(str_to_lower(replace_na(as.character(Domain), "")), "eukary") ~ "eukaryotes",
          TRUE ~ NA_character_
        ),
        .eukaryote_kingdom_group = case_when(
          .domain_group != "eukaryotes" ~ NA_character_,
          str_detect(str_to_lower(replace_na(as.character(Kingdom), "")), "viridiplantae") ~ "viridiplantae",
          str_detect(str_to_lower(replace_na(as.character(Kingdom), "")), "metazoa") ~ "metazoa",
          TRUE ~ "other"
        ),
        .metazoa_class_group = case_when(
          str_detect(str_to_lower(replace_na(as.character(Class), "")), "insecta") ~ "insecta",
          str_detect(str_to_lower(replace_na(as.character(Class), "")), "mammalia") ~ "mammalia",
          str_detect(str_to_lower(replace_na(as.character(Class), "")), "bivalvia") ~ "bivalvia",
          str_detect(str_to_lower(replace_na(as.character(Class), "")), "amphibia") ~ "amphibia",
          str_detect(str_to_lower(replace_na(as.character(Class), "")), "aves") ~ "aves",
          TRUE ~ NA_character_
        )
      ) %>%
      filter(.domain_group %in% input$domain_filter)
    
    if ("eukaryotes" %in% input$domain_filter) {
      validate(
        need(
          length(input$eukaryote_kingdom_filter) > 0,
          "Select at least one eukaryote kingdom to include."
        )
      )
      
      dfw <- dfw %>%
        filter(
          .domain_group != "eukaryotes" |
            .eukaryote_kingdom_group %in% input$eukaryote_kingdom_filter
        )
      
      if ("metazoa" %in% input$eukaryote_kingdom_filter) {
        validate(
          need(
            length(input$metazoa_class_filter) > 0,
            "Select at least one Metazoa class to include."
          )
        )
        
        dfw <- dfw %>%
          filter(
            .domain_group != "eukaryotes" |
              .eukaryote_kingdom_group != "metazoa" |
              .metazoa_class_group %in% input$metazoa_class_filter
          )
      }
    }
    
    dfw <- dfw %>%
      select(-.domain_group, -.eukaryote_kingdom_group, -.metazoa_class_group)
    
    sel <- input$selected_samples
    
    sample_cols <- intersect(names(dfw), samples())     # only real sample columns
    
    sel <- intersect(sel, sample_cols)
    
    req(length(sel) > 0)
    
    other <- setdiff(sample_cols, sel)
    
    thr <- input$min_reads
    
    dfw %>%
      mutate(
        in_all_selected = rowSums(across(all_of(sel), ~ .x >= thr)) == length(sel),
        in_any_selected = rowSums(across(all_of(sel), ~ .x >= thr)) > 0,
        in_other        = if (length(other) == 0) FALSE else rowSums(across(all_of(other), ~ .x >= thr)) > 0,
        total_selected  = rowSums(across(all_of(sel)), na.rm = TRUE),
        category = case_when(
          input$filter_type == "any_overlap"  & in_any_selected ~ "Any Overlap",
          input$filter_type == "all_selected" & in_all_selected ~ "All Selected",
          input$filter_type == "only_selected" & in_all_selected & !in_other ~ "Only Selected",
          TRUE ~ NA_character_
        )
      ) %>%
      filter(!is.na(category))
  })
  
  non_matching_data <- reactive({
    req(wide_labeled(), input$selected_samples, input$min_reads)
    validate(need(length(input$domain_filter) > 0, "Select at least one domain to include."))
    
    dfw <- wide_labeled()
    
    # Apply the same domain / kingdom / class filters used for matching taxa
    dfw <- dfw %>%
      mutate(
        .domain_group = case_when(
          str_detect(str_to_lower(replace_na(as.character(Domain), "")), "bacter") ~ "bacteria",
          str_detect(str_to_lower(replace_na(as.character(Domain), "")), "eukary") ~ "eukaryotes",
          TRUE ~ NA_character_
        ),
        .eukaryote_kingdom_group = case_when(
          .domain_group != "eukaryotes" ~ NA_character_,
          str_detect(str_to_lower(replace_na(as.character(Kingdom), "")), "viridiplantae") ~ "viridiplantae",
          str_detect(str_to_lower(replace_na(as.character(Kingdom), "")), "metazoa") ~ "metazoa",
          TRUE ~ "other"
        ),
        .metazoa_class_group = case_when(
          str_detect(str_to_lower(replace_na(as.character(Class), "")), "insecta") ~ "insecta",
          str_detect(str_to_lower(replace_na(as.character(Class), "")), "mammalia") ~ "mammalia",
          str_detect(str_to_lower(replace_na(as.character(Class), "")), "bivalvia") ~ "bivalvia",
          str_detect(str_to_lower(replace_na(as.character(Class), "")), "amphibia") ~ "amphibia",
          str_detect(str_to_lower(replace_na(as.character(Class), "")), "aves") ~ "aves",
          TRUE ~ NA_character_
        )
      ) %>%
      filter(.domain_group %in% input$domain_filter)
    
    if ("eukaryotes" %in% input$domain_filter) {
      validate(
        need(
          length(input$eukaryote_kingdom_filter) > 0,
          "Select at least one eukaryote kingdom to include."
        )
      )
      
      dfw <- dfw %>%
        filter(
          .domain_group != "eukaryotes" |
            .eukaryote_kingdom_group %in% input$eukaryote_kingdom_filter
        )
      
      if ("metazoa" %in% input$eukaryote_kingdom_filter) {
        validate(
          need(
            length(input$metazoa_class_filter) > 0,
            "Select at least one Metazoa class to include."
          )
        )
        
        dfw <- dfw %>%
          filter(
            .domain_group != "eukaryotes" |
              .eukaryote_kingdom_group != "metazoa" |
              .metazoa_class_group %in% input$metazoa_class_filter
          )
      }
    }
    
    dfw <- dfw %>%
      select(-.domain_group, -.eukaryote_kingdom_group, -.metazoa_class_group)
    
    sel <- input$selected_samples
    sample_cols <- intersect(names(dfw), samples())
    sel <- intersect(sel, sample_cols)
    
    req(length(sel) > 0)
    
    other <- setdiff(sample_cols, sel)
    thr <- input$min_reads
    
    dfw %>%
      mutate(
        in_all_selected = rowSums(across(all_of(sel), ~ .x >= thr)) == length(sel),
        in_any_selected = rowSums(across(all_of(sel), ~ .x >= thr)) > 0,
        in_other        = if (length(other) == 0) FALSE else rowSums(across(all_of(other), ~ .x >= thr)) > 0,
        total_selected  = rowSums(across(all_of(sel)), na.rm = TRUE),
        
        matches_selected_rule = case_when(
          input$filter_type == "any_overlap"   ~ in_any_selected,
          input$filter_type == "all_selected"  ~ in_all_selected,
          input$filter_type == "only_selected" ~ in_all_selected & !in_other,
          TRUE ~ FALSE
        ),
        
        nonmatch_reason = case_when(
          input$filter_type == "any_overlap" & !in_any_selected ~
            "Not detected in any selected sample",
          
          input$filter_type == "all_selected" & !in_all_selected ~
            "Not detected in every selected sample",
          
          input$filter_type == "only_selected" & !in_all_selected ~
            "Not detected in every selected sample",
          
          input$filter_type == "only_selected" & in_all_selected & in_other ~
            "Detected in every selected sample, but also detected in unselected sample(s)",
          
          TRUE ~ "Does not match selected overlap option"
        )
      ) %>%
      filter(!matches_selected_rule)
  })
  
  non_matching_table_data <- reactive({
    df_logic <- non_matching_data()
    sel <- intersect(input$selected_samples, samples())
    sample_cols <- intersect(names(df_logic), samples())
    thr <- input$min_reads
    
    df_logic$present_in_samples <- present_samples_text(df_logic, sample_cols, thr)
    
    out <- df_logic %>%
      select(
        present_in_samples,
        taxon_label, taxid_at_target_level,
        Domain, Kingdom, Phylum, Class, Order, Family, Genus, Species,
        all_of(sel), total_selected
      )
    
    if (isTRUE(input$sort_abundance)) {
      out <- out %>% arrange(desc(total_selected))
    } else {
      out <- out %>% arrange(taxon_label)
    }
    
    out
  })
  
  venn_sets <- reactive({
    req(filtered_data(), input$selected_samples, input$min_reads)
    
    df_logic <- filtered_data()
    sel <- intersect(samples(), input$selected_samples)
    thr <- input$min_reads
    
    validate(
      need(length(sel) >= 2, "Select at least two samples to draw a Venn diagram."),
      need(length(sel) <= 4, "Venn diagrams are only shown for 2–4 selected samples. Use the UpSet Plot for more than 4 samples.")
    )
    
    sets <- lapply(sel, function(s) {
      df_logic %>%
        filter(.data[[s]] >= thr) %>%
        pull(taxid_at_target_level) %>%
        unique()
    })
    
    names(sets) <- sel
    
    validate(
      need(any(lengths(sets) > 0), "No taxa pass the current filters for the selected samples.")
    )
    
    sets
  })
  
  summary_plot_obj <- reactive({
    df_logic <- filtered_data()
    sel <- intersect(input$selected_samples, samples())
    pal <- sample_palette(samples())[sel]
    thr <- input$min_reads
    
    taxa_long <- df_logic %>%
      select(taxid_at_target_level, all_of(sel)) %>%
      pivot_longer(-taxid_at_target_level, names_to = "Sample", values_to = "Reads") %>%
      mutate(Sample = factor(Sample, levels = sel)) %>%
      filter(Reads >= thr) %>%
      count(Sample, name = "n_taxa")
    
    ggplot(taxa_long, aes(x = Sample, y = n_taxa, fill = Sample)) +
      geom_col(show.legend = FALSE, width = 0.65) +
      geom_text(aes(label = n_taxa), vjust = -0.4, size = 4) +
      scale_fill_manual(values = pal, limits = sel, drop = FALSE) +
      labs(
        title = plot_title_or_default(
          input$summary_title,
          "Number of Taxa Detected (Filtered Set)"
        ),
        x = "Sample",
        y = paste0("Number of taxa (reads >= ", thr, ")"),
        caption = plot_caption_or_null()
      ) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5),
        plot.caption = element_text(hjust = 0, size = 8)
      ) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.12)))
  })
  
  output$barPlot <- renderPlot({
    summary_plot_obj()
  })
  
  matching_table_data <- reactive({
    df_logic <- filtered_data()
    sel <- intersect(input$selected_samples, samples())
    sample_cols <- intersect(names(df_logic), samples())
    thr <- input$min_reads
    
    df_logic$present_in_samples <- present_samples_text(df_logic, sample_cols, thr)
    
    out <- df_logic %>%
      select(
        present_in_samples,
        taxon_label, taxid_at_target_level,
        Domain, Kingdom, Phylum, Class, Order, Family, Genus, Species,
        all_of(sel), total_selected
      )
    
    if (isTRUE(input$sort_abundance)) {
      out <- out %>% arrange(desc(total_selected))
    } else {
      out <- out %>% arrange(taxon_label)
    }
    
    out
  })
  
  output$taxaTable <- renderTable({
    matching_table_data()
  }, rownames = FALSE)
  
  # ---- UpSet now uses FILTERED DATA (so counts match summary plot universe) ----
  # ---- UpSet now uses FILTERED DATA (so counts match summary plot universe) ----
  output$upsetPlot <- renderPlot({
    req(input$selected_samples, input$min_reads)
    df_logic <- filtered_data()
    
    sel <- intersect(samples(), input$selected_samples)
    
    validate(
      need(length(sel) >= 2, "Select at least two samples to draw an UpSet plot.")
    )
    
    pal <- sample_palette(samples())[sel]
    
    # ComplexUpset's internal set-size 'group' values behave like 1, 2, 3...
    # rather than always using the actual sample names. This maps those internal
    # group numbers back to the selected sample colors.
    upset_group_levels <- as.character(seq_along(sel))
    pal_for_upset_groups <- setNames(unname(pal), upset_group_levels)
    
    thr <- input$min_reads
    
    upset_df <- df_logic %>%
      select(taxid_at_target_level, all_of(sel)) %>%
      mutate(across(all_of(sel), ~ .x >= thr)) %>%
      as_tibble()
    
    validate(
      need(nrow(upset_df) > 0, "No taxa pass the current filters.")
    )
    
    p <- ComplexUpset::upset(
      upset_df,
      intersect = sel,
      name = "Taxa",
      sort_sets = FALSE,
      base_annotations = list(
        "Intersection size" = ComplexUpset::intersection_size(
          counts = TRUE,
          bar_number_threshold = 1,
          text_colors = c(
            on_background = "black",
            on_bar = "black"
          ),
          text = list(
            size = 2.8,
            angle = 90,
            hjust = -0.1,
            vjust = 0.5
          )
        ) +
          scale_y_continuous(expand = expansion(mult = c(0, 0.22)))
      ),
      set_sizes = ComplexUpset::upset_set_size(
        geom = geom_bar(
          aes(fill = group),
          width = 0.65,
          show.legend = FALSE
        )
      ),
      matrix = ComplexUpset::intersection_matrix(
        geom = geom_point(
          aes(
            fill = ifelse(
              !is.na(value) & !(tolower(as.character(value)) %in% c("false", "0")),
              "active_dot",
              "inactive_dot"
            ),
            size = !is.na(value) & !(tolower(as.character(value)) %in% c("false", "0")),
            alpha = !is.na(value) & !(tolower(as.character(value)) %in% c("false", "0"))
          ),
          shape = 21,
          color = "black",
          stroke = 0.8,
          show.legend = FALSE
        ),
        segment = geom_segment(alpha = 0)
      )
    )
    
    p <- p &
      scale_fill_manual(
        values = c(
          pal_for_upset_groups,
          active_dot = "black",
          inactive_dot = "white"
        ),
        breaks = upset_group_levels,
        labels = sel,
        drop = FALSE
      ) &
      scale_size_manual(
        values = c(`FALSE` = 2.2, `TRUE` = 4.4),
        guide = "none"
      ) &
      scale_alpha_manual(
        values = c(`FALSE` = 0.35, `TRUE` = 1),
        guide = "none"
      ) &
      guides(
        fill = "none",
        size = "none",
        alpha = "none"
      )
    
    p + patchwork::plot_annotation(
      title = plot_title_or_default(
        input$upset_title,
        "UpSet Plot of Taxa Overlap (Filtered Taxa)"
      ),
      caption = plot_caption_or_null(),
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.caption = element_text(hjust = 0, size = 8)
      )
    )
  })
  
  output$nonMatchingTaxaTable <- renderTable({
    non_matching_table_data()
  }, rownames = FALSE)
  
  output$vennPlot <- renderPlot({
    sets <- venn_sets()
    sel <- names(sets)
    pal <- sample_palette(samples())[sel]
    
    ggvenn::ggvenn(
      sets,
      fill_color = unname(pal),
      fill_alpha = 0.45,
      stroke_color = "black",
      stroke_size = 0.7,
      set_name_size = 4.5,
      text_size = 4,
      show_percentage = FALSE
    ) +
      labs(
        title = plot_title_or_default(
          input$venn_title,
          "Venn Diagram of Taxa Overlap (Filtered Taxa)"
        ),
        caption = plot_caption_or_null()
      ) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.caption = element_text(hjust = 0, size = 8)
      )
  })
  
  # ---- Damage uses the filtered taxa set AND the min_reads threshold ----
  damage_plot_obj <- reactive({
    req(df_long(), filtered_data(), input$selected_samples, input$min_reads)
    
    validate(
      need("ds_avg" %in% names(df_long()), "No ds_avg column found in uploaded CSVs."),
      need(any(!is.na(df_long()$ds_avg)), "No usable ds_avg values found in uploaded CSVs.")
    )
    
    sel_taxids <- filtered_data()$taxid_at_target_level
    sel_samples <- intersect(input$selected_samples, samples())
    thr <- input$min_reads
    pal <- sample_palette(samples())[sel_samples]
    
    dmg <- df_long() %>%
      filter(
        taxid_at_target_level %in% sel_taxids,
        sample_id %in% sel_samples,
        read_count >= thr
      ) %>%
      group_by(sample_id) %>%
      summarise(avg_damage = mean(ds_avg, na.rm = TRUE), .groups = "drop") %>%
      mutate(sample_id = factor(sample_id, levels = sel_samples))
    
    validate(
      need(nrow(dmg) > 0, "No damage data pass the current filters."),
      need(any(!is.nan(dmg$avg_damage)), "No usable ds_avg values pass the current filters.")
    )
    
    ggplot(dmg, aes(x = sample_id, y = avg_damage, fill = sample_id)) +
      geom_col(show.legend = FALSE, width = 0.65) +
      geom_text(aes(label = round(avg_damage, 3)), vjust = -0.4, size = 4) +
      scale_fill_manual(values = pal, limits = sel_samples, drop = FALSE) +
      labs(
        title = plot_title_or_default(
          input$damage_title,
          "Average DNA Damage (ds_avg) for Filtered Taxa"
        ),
        x = "Sample",
        y = "Average ds_avg",
        caption = plot_caption_or_null()
      ) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5),
        plot.caption = element_text(hjust = 0, size = 8)
      ) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.12)))
  })
  
  output$damagePlot <- renderPlot({
    damage_plot_obj()
  })
  # ---- Alignment Metrics Viewer uses filtered taxa set AND min_reads threshold ----
  alignment_metrics_plot_obj <- reactive({
    req(df_long(), filtered_data(), input$selected_samples, input$min_reads)
    
    metric_cols <- c("nm_avg", "as_avg", "xm_avg")
    
    validate(
      need(all(metric_cols %in% names(df_long())), "Alignment metric columns nm_avg, as_avg, and xm_avg were not found."),
      need(
        any(!is.na(df_long()$nm_avg)) ||
          any(!is.na(df_long()$as_avg)) ||
          any(!is.na(df_long()$xm_avg)),
        "No usable nm_avg, as_avg, or xm_avg values found in uploaded CSVs."
      )
    )
    
    metric_labels <- c(
      nm_avg = "Edit Distance (nm_avg)",
      as_avg = "Alignment Score (as_avg)",
      xm_avg = "Mismatches (xm_avg)"
    )
    
    sel_taxids <- filtered_data()$taxid_at_target_level
    sel_samples <- intersect(input$selected_samples, samples())
    thr <- input$min_reads
    pal <- sample_palette(samples())[sel_samples]
    
    aln <- df_long() %>%
      filter(
        taxid_at_target_level %in% sel_taxids,
        sample_id %in% sel_samples,
        read_count >= thr
      ) %>%
      select(sample_id, all_of(metric_cols)) %>%
      pivot_longer(
        cols = all_of(metric_cols),
        names_to = "metric",
        values_to = "value"
      ) %>%
      mutate(
        value = suppressWarnings(as.numeric(value)),
        sample_id = factor(sample_id, levels = sel_samples),
        metric_label = factor(metric_labels[metric], levels = unname(metric_labels))
      ) %>%
      group_by(sample_id, metric, metric_label) %>%
      summarise(avg_value = mean(value, na.rm = TRUE), .groups = "drop") %>%
      filter(!is.nan(avg_value))
    
    validate(
      need(nrow(aln) > 0, "No alignment metric data pass the current filters.")
    )
    
    ggplot(aln, aes(x = sample_id, y = avg_value, fill = sample_id)) +
      geom_col(show.legend = FALSE, width = 0.65) +
      geom_text(aes(label = round(avg_value, 3)), vjust = -0.4, size = 3.5) +
      facet_wrap(~ metric_label, scales = "free_y", ncol = 1) +
      scale_fill_manual(values = pal, limits = sel_samples, drop = FALSE) +
      labs(
        title = plot_title_or_default(
          input$alignment_metrics_title,
          "Average Alignment Metrics for Filtered Taxa"
        ),
        x = "Sample",
        y = "Average value",
        caption = plot_caption_or_null()
      ) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5),
        plot.caption = element_text(hjust = 0, size = 8),
        strip.text = element_text(face = "bold")
      ) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
  })
  
  output$alignmentMetricsPlot <- renderPlot({
    alignment_metrics_plot_obj()
  })
  
  output$alignmentMetricsStats <- renderPrint({
    req(df_long(), filtered_data(), input$selected_samples, input$min_reads)
    
    metric_cols <- c("nm_avg", "as_avg", "xm_avg")
    
    if (!all(metric_cols %in% names(df_long()))) {
      cat("Alignment metric columns nm_avg, as_avg, and xm_avg were not found.\n")
      return()
    }
    
    metric_labels <- c(
      nm_avg = "Edit Distance (nm_avg)",
      as_avg = "Alignment Score (as_avg)",
      xm_avg = "Mismatches (xm_avg)"
    )
    
    sel_taxids <- filtered_data()$taxid_at_target_level
    sel_samples <- intersect(input$selected_samples, samples())
    thr <- input$min_reads
    
    all_metrics <- df_long() %>%
      filter(sample_id %in% sel_samples, read_count >= thr) %>%
      select(all_of(metric_cols)) %>%
      pivot_longer(
        cols = all_of(metric_cols),
        names_to = "metric",
        values_to = "value"
      ) %>%
      mutate(value = suppressWarnings(as.numeric(value))) %>%
      group_by(metric) %>%
      summarise(avg_all_taxa = mean(value, na.rm = TRUE), .groups = "drop")
    
    selected_metrics <- df_long() %>%
      filter(
        taxid_at_target_level %in% sel_taxids,
        sample_id %in% sel_samples,
        read_count >= thr
      ) %>%
      select(all_of(metric_cols)) %>%
      pivot_longer(
        cols = all_of(metric_cols),
        names_to = "metric",
        values_to = "value"
      ) %>%
      mutate(value = suppressWarnings(as.numeric(value))) %>%
      group_by(metric) %>%
      summarise(avg_selected_taxa = mean(value, na.rm = TRUE), .groups = "drop")
    
    stats <- full_join(selected_metrics, all_metrics, by = "metric") %>%
      mutate(metric_label = metric_labels[metric]) %>%
      select(metric_label, avg_selected_taxa, avg_all_taxa)
    
    for (i in seq_len(nrow(stats))) {
      cat(stats$metric_label[i], "\n")
      cat("  Average Selected Taxa:", round(stats$avg_selected_taxa[i], 4), "\n")
      cat("  Average All Taxa:     ", round(stats$avg_all_taxa[i], 4), "\n\n")
    }
  })
  
  output$damageStats <- renderPrint({
    req(df_long(), filtered_data(), input$selected_samples, input$min_reads)
    if (!("ds_avg" %in% names(df_long()))) {
      cat("No ds_avg column found in uploaded CSVs.\n")
      return()
    }
    
    sel_taxids <- filtered_data()$taxid_at_target_level
    sel_samples <- intersect(input$selected_samples, samples())
    thr <- input$min_reads
    
    all_damage <- df_long() %>%
      filter(sample_id %in% sel_samples, read_count >= thr) %>%
      pull(ds_avg)
    
    selected_damage <- df_long() %>%
      filter(taxid_at_target_level %in% sel_taxids, sample_id %in% sel_samples, read_count >= thr) %>%
      pull(ds_avg)
    
    cat("Average Damage (Selected Taxa):", round(mean(selected_damage, na.rm = TRUE), 4), "\n")
    cat("Average Damage (All Taxa):     ", round(mean(all_damage, na.rm = TRUE), 4), "\n")
  })
  
  output$download_taxa <- downloadHandler(
    filename = function() paste0("matching_taxa_", Sys.Date(), ".csv"),
    content = function(file) {
      write.csv(matching_table_data(), file, row.names = FALSE)
    }
  )
  
  output$download_nonmatching_taxa <- downloadHandler(
    filename = function() paste0("nonmatching_taxa_", Sys.Date(), ".csv"),
    content = function(file) {
      write.csv(non_matching_table_data(), file, row.names = FALSE)
    }
  )
  
  output$download_summary <- downloadHandler(
    filename = function() paste0("summary_plot_", Sys.Date(), ".png"),
    content = function(file) {
      ggsave(file, plot = summary_plot_obj(), dpi = 300, width = 10, height = 8)
    }
  )
  
  output$download_upset <- downloadHandler(
    filename = function() paste0("upset_plot_", Sys.Date(), ".png"),
    content = function(file) {
      df_logic <- isolate(filtered_data())
      sel <- isolate(intersect(samples(), input$selected_samples))
      
      if (length(sel) < 2) {
        stop("Select at least two samples to download an UpSet plot.")
      }
      
      pal <- sample_palette(samples())[sel]
      
      upset_group_levels <- as.character(seq_along(sel))
      pal_for_upset_groups <- setNames(unname(pal), upset_group_levels)
      
      thr <- isolate(input$min_reads)
      
      upset_df <- df_logic %>%
        select(taxid_at_target_level, all_of(sel)) %>%
        mutate(across(all_of(sel), ~ .x >= thr)) %>%
        as_tibble()
      
      if (nrow(upset_df) == 0) {
        stop("No taxa pass the current filters.")
      }
      
      p <- ComplexUpset::upset(
        upset_df,
        intersect = sel,
        name = "Taxa",
        sort_sets = FALSE,
        base_annotations = list(
          "Intersection size" = ComplexUpset::intersection_size(
            counts = TRUE,
            bar_number_threshold = 1,
            text_colors = c(
              on_background = "black",
              on_bar = "black"
            ),
            text = list(
              size = 2.8,
              angle = 90,
              hjust = -0.1,
              vjust = 0.5
            )
          ) +
            scale_y_continuous(expand = expansion(mult = c(0, 0.22)))
        ),
        set_sizes = ComplexUpset::upset_set_size(
          geom = geom_bar(
            aes(fill = group),
            width = 0.65,
            show.legend = FALSE
          )
        ),
        matrix = ComplexUpset::intersection_matrix(
          geom = geom_point(
            aes(
              fill = ifelse(
                !is.na(value) & !(tolower(as.character(value)) %in% c("false", "0")),
                "active_dot",
                "inactive_dot"
              ),
              size = !is.na(value) & !(tolower(as.character(value)) %in% c("false", "0")),
              alpha = !is.na(value) & !(tolower(as.character(value)) %in% c("false", "0"))
            ),
            shape = 21,
            color = "black",
            stroke = 0.8,
            show.legend = FALSE
          ),
          segment = geom_segment(alpha = 0)
        )
      )
      
      p <- p &
        scale_fill_manual(
          values = c(
            pal_for_upset_groups,
            active_dot = "black",
            inactive_dot = "white"
          ),
          breaks = upset_group_levels,
          labels = sel,
          drop = FALSE
        ) &
        scale_size_manual(
          values = c(`FALSE` = 2.2, `TRUE` = 4.4),
          guide = "none"
        ) &
        scale_alpha_manual(
          values = c(`FALSE` = 0.35, `TRUE` = 1),
          guide = "none"
        ) &
        guides(
          fill = "none",
          size = "none",
          alpha = "none"
        )
      
      p <- p + patchwork::plot_annotation(
        title = plot_title_or_default(
          input$upset_title,
          "UpSet Plot of Taxa Overlap (Filtered Taxa)"
        ),
        caption = plot_caption_or_null(),
        theme = theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
          plot.caption = element_text(hjust = 0, size = 8)
        )
      )
      
      ggsave(file, plot = p, dpi = 300, width = 13, height = 8)
    }
  )
  
  output$download_venn <- downloadHandler(
    filename = function() paste0("venn_diagram_", Sys.Date(), ".png"),
    content = function(file) {
      sets <- isolate(venn_sets())
      sel <- names(sets)
      pal <- sample_palette(samples())[sel]
      
      p <- ggvenn::ggvenn(
        sets,
        fill_color = unname(pal),
        fill_alpha = 0.45,
        stroke_color = "black",
        stroke_size = 0.7,
        set_name_size = 4.5,
        text_size = 4,
        show_percentage = FALSE
      ) +
        labs(
          title = plot_title_or_default(
            input$venn_title,
            "Venn Diagram of Taxa Overlap (Filtered Taxa)"
          ),
          caption = plot_caption_or_null()
        ) +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
          plot.caption = element_text(hjust = 0, size = 8)
        )
      
      ggsave(file, plot = p, dpi = 300, width = 8, height = 8)
    }
  )
  
  output$download_damage <- downloadHandler(
    filename = function() paste0("damage_plot_", Sys.Date(), ".png"),
    content = function(file) {
      ggsave(file, plot = damage_plot_obj(), dpi = 300, width = 13, height = 8)
    }
  )
  
  output$download_alignment_metrics <- downloadHandler(
    filename = function() paste0("alignment_metrics_plot_", Sys.Date(), ".png"),
    content = function(file) {
      ggsave(file, plot = alignment_metrics_plot_obj(), dpi = 300, width = 13, height = 10)
    }
  )
}

shinyApp(ui, server)
