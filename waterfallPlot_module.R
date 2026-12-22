# UI function for the waterfall plot module
wfPlotUI <- function(id, label = "Gene expression plot parameters"){
  
  ns <- NS(id) # Setting a unique namespace for this module
  
  # Creating a list of dropdown choices for the plot type selection
  choices <- as.list(filter(colMapping, Module_Code != "Mutation" & !is.na(Final_Column_Label))$Final_Column_Name)
  names(choices) <- filter(colMapping, Module_Code != "Mutation" & !is.na(Final_Column_Label))$Final_Column_Label
  
  # Using tagList() instead of fluidPage() to allow for the ADC/CAR T-cell therapy button to change the tab
  
  tagList(
    useShinyjs(),
    tags$head(
      tags$style(HTML("
        .sidebar-container {
          display: flex;
          height: 100vh;
        }
        .custom-sidebar {
          background-color: #f8f9fa;
          padding: 15px;
          width: 250px;
          flex-shrink: 0;
        }
        .main-content {
          flex-grow: 1;
          padding: 15px;
        }
        /* Hovered or keyboard-selected option */
        .selectize-dropdown-content .option.active {
          background-color: #2096f6 !important; /* red */
          color: white !important;
        }
      
        /* Currently selected option when dropdown opens */
        .selectize-dropdown-content .option.selected {
          background-color: #2096f6 !important; /* red */
          color: white !important;
        }
        /* Remove orange focus border on pickerInput */
        .bootstrap-select .dropdown-toggle:focus,
        .bootstrap-select .dropdown-toggle:active,
        .bootstrap-select.btn-group .dropdown-toggle:focus,
        .bootstrap-select > .dropdown-toggle.bs-placeholder:focus {
          outline: none !important;
          box-shadow: none !important;
          border-color: #ced4da !important;
        }
        /* Style pickerInput to match selectInput */
        .bootstrap-select .dropdown-toggle {
          border: 1px solid #ced4da !important;
          border-radius: 4px !important;
          box-shadow: none !important;
          background-color: #ffffff !important;
          color: #495057 !important;
        }
        
        .bootstrap-select .dropdown-toggle:hover {
          border-color: #adb5bd !important;
          box-shadow: none !important;
        }
        
        .bootstrap-select .dropdown-toggle:focus,
        .bootstrap-select .dropdown-toggle:active,
        .bootstrap-select.btn-group .dropdown-toggle:focus,
        .bootstrap-select > .dropdown-toggle.bs-placeholder:focus {
          outline: none !important;
          box-shadow: none !important;
          border-color: #ced4da !important;
        }
      "))
    ),
    fluidPage(
      theme = shinythemes::shinytheme(theme = "paper"),
      div(class = "sidebar-container",
          div(class = "custom-sidebar",
              selectInput(ns("grouping_var"),
                          label = "Select a grouping variable",
                          choices = choices),
              

          
          radioButtons(ns("plot_type"),
                       label = "Select a type of plot to generate",
                       choices = list("Waterfall plot" = "wf",
                                      "Box plot" = "bx",
                                      "Strip plot" = "str",
                                      "Scatter plot" = "sctr")),
          
          conditionalPanel(
            condition = paste0("input['", ns("plot_type"), "'] == 'sctr'"),
            textInput(ns("gene2"),
                      label = "2nd gene for comparison")
          ),
          
          conditionalPanel(
            condition = paste0("input['", ns("plot_type"), "'] == 'bx' || input['", ns("plot_type"), "'] == 'str'"),
            checkboxInput(ns("labels"), "Add x-axis labels", FALSE)
          ),
          
          checkboxInput(ns("log"), "Log2 transform the data", FALSE),
          
          conditionalPanel(
            condition = paste0("input['", ns("test"), "'] == 1"),
            checkboxGroupInput(ns("comparisons"),
                               label = "Select 2 groups to compare",
                               choices = c("A", "B", "C", "D"))
          ),
          
          tags$hr(style = "margin: 15px 0;"),
          
          helpText("The grouping variable will be used to arrange patients along the x axis (for waterfall plots)
            or to group patients together (for box and violin plots)..."),
          
          helpText("NOTE: If cell lines is selected, please reference the 'Summary Stats' tab..."),
          
          tags$hr(style = "margin: 15px 0;"),
          
          # Targeted therapies button
          shinyjs::hidden(
            div(style = "margin-bottom: 10px;",
                actionButton(ns("adc_flag"),
                             label = "See targeted therapies",
                             class = "btn-primary btn-sm w-100"))
          ),
          
          # Plot download button
          # div(style = "margin-bottom: 10px;",
          #     downloadButton(ns("plot_download"),
          #                    label = "Download Plot",
          #                    class = "btn-primary btn-sm w-100")),
          # shinyBS::bsTooltip(ns("plot_download"),
          #                    title = "Click here to download the plot",
          #                    placement = "right",
          #                    trigger = "hover"),
          
          shinyWidgets::pickerInput(
            inputId  = ns("selected_groups"),
            label    = "Select or De-select Groups to Plot",
            choices  = NULL,          # populated from server
            multiple = TRUE,
            options  = shinyWidgets::pickerOptions(
              actionsBox       = TRUE,
              liveSearch       = FALSE,
              selectedTextFormat = "count > 3",
              countSelectedText  = "{0} groups selected"
            )
          ),
          
          div(style = "margin-bottom: 10px;",
              fluidRow(
                column(6, numericInput(ns("min_expressors"),
                                       label = "Min TPM",
                                       value = 0,
                                       min   = 0,
                                       step  = 0.5)),
                column(6, numericInput(ns("max_expressors"),
                                       label = "Max TPM",
                                       value = NA,
                                       min   = 0,
                                       step  = 0.5))
              )),
          
          # Conditional Sample key button
          conditionalPanel(
            condition = paste0("input['", ns("grouping_var"), "'] == 'Disease.Group'"),
            div(style = "margin-bottom: 10px;",
                actionButton(ns("key_button"),
                             label = "Sample Key",
                             icon = icon("info-circle"),
                             class = "btn btn-sm w-100",
                             style = "background: #FD7370; color: #FFFFFF;")),
            shinyBS::bsTooltip(ns("key_button"),
                               title = "Click for a sample type key",
                               placement = "right",
                               trigger = "hover")
          )),
        
        
        ###############################################################
        #----------------------- MAIN PLOT PANEL ---------------------#
        ###############################################################
        
        mainPanel(
          position = "right",
          width = 10,
          tabsetPanel(
            
            #-------------------- Waterfall plot -----------------------#
            tabPanel("Plot",           # This is the title of the tab panel, NOT the name of the plot object!
                     br(),
                     br(),             # Linebreaks to help center the plot on the page
                     fluidRow(
                       column(12, offset = 0, align = "left",                   # This will be a reactive object that is linked to an item in the
                              plotlyOutput(ns("plot"), height = "70vh")           # output list, created in the "server" script
                       )
                     )
            ),
            
            #-------------------- Summary table -----------------------#
            tabPanel("Summary stats",
                     br(),
                     br(),
                     fluidRow(
                       column(12, offset = 0, align = "left",
                              DT::dataTableOutput(ns("table")))
                     )
            )
          )
        )
      )
    )
  )
}



# ── Helpers ────────────────────────────────────────────────────────────────

# Waterfall plot drawn directly in plotly (no ggplot -> ggplotly conversion).
# `df` must already be sorted in the order the bars should appear.
# Styling mirrors the previous theme_classic(base_size = bs) version.
make_waterfall <- function(df, group, expCol, expLabel, yaxLab, subtype = FALSE) {

  df    <- df[!is.na(df[[group]]), , drop = FALSE]
  grp   <- droplevels(factor(df[[group]]))
  value <- df[[expCol]]
  x     <- seq_len(nrow(df))
  cols  <- setNames(scales::hue_pal()(nlevels(grp)), levels(grp))

  hover <- paste0("PatientID: ", df$PatientID,
                  "<br>", expLabel, ": ", round(value, 3),
                  "<br>", gsub("\\.", "", group), ": ", grp)
  if (subtype) hover <- paste0(hover, "<br>Subtype: ", df$Subtype)

  px <- function(pt) pt * 96 / 72    # ggplot points -> plotly pixels
  font <- function(pt) list(size = px(pt), family = "Helvetica", color = "black")

  # main plot occupies the top; the colour strip sits underneath it
  main_bottom <- 0.07
  strip_top   <- 0.022

  p <- plot_ly()
  for (g in levels(grp)) {
    i <- which(grp == g)
    p <- add_bars(p, x = I(x[i]), y = I(value[i]), width = 1, name = g,
                  marker = list(color = cols[[g]], line = list(width = 0)),
                  text = I(hover[i]), textposition = "none", hoverinfo = "text")
  }

  # colour strip + white dividers: a few rectangles instead of one bar per patient
  rect <- function(x0, x1, fill) {
    list(type = "rect", xref = "x", yref = "paper", x0 = x0, x1 = x1,
         y0 = 0, y1 = strip_top, fillcolor = fill, line = list(width = 0))
  }
  first <- tapply(x, grp, min)
  last  <- tapply(x, grp, max)
  strip    <- lapply(levels(grp), function(g) rect(first[[g]] - 0.5, last[[g]] + 0.5, cols[[g]]))
  dividers <- lapply(head(unname(last), -1), function(e) {
    list(type = "line", xref = "x", yref = "paper", x0 = e + 0.5, x1 = e + 0.5,
         y0 = 0, y1 = strip_top, line = list(color = "white", width = 1))
  })
  axis_line <- list(type = "line", xref = "paper", yref = "paper", x0 = 0, x1 = 1,
                    y0 = main_bottom, y1 = main_bottom,
                    line = list(color = "black", width = 1))

  top <- max(value, 0)
  if (top == 0) top <- 1

  layout(p,
         barmode = "overlay", bargap = 0,
         font = font(bs),
         shapes = c(strip, dividers, list(axis_line)),
         xaxis = list(visible = FALSE, range = c(0.4, length(x) + 0.6)),
         yaxis = list(title = list(text = gsub("^\n|\n$", "", yaxLab), font = font(bs), standoff = 10),
                      domain = c(main_bottom, 1), range = c(0, 1.05) * top,
                      tickfont = modifyList(font(bs), list(color = "rgb(77,77,77)")), ticks = "outside", ticklen = 5,
                      tickcolor = "rgb(51,51,51)", showline = TRUE, linecolor = "black",
                      showgrid = FALSE, zeroline = FALSE, automargin = TRUE),
         showlegend = TRUE,
         legend = list(orientation = "h", y = -0.05, x = 0.5, xanchor = "center",
                       title = list(text = gsub("\\.", " ", group), font = font(bs)),
                       font = font(bs - 4)),
         margin = list(t = 20, b = 0, l = 0, r = 30))
}

# Same symbol clean-up that server.R applies to the main gene box
normalize_gene <- function(x) {
  x <- trimws(x)
  if (grepl("^(hsa-)?mir-", x, ignore.case = TRUE)) return(sub("mir-", "miR-", x, ignore.case = TRUE))
  if (grepl("orf", x, ignore.case = TRUE)) return(sub("orf", "orf", x, ignore.case = TRUE))
  toupper(x)
}

# Server function for the waterfall plot module
wfPlot <- function(input, output, session, clinData, expData, adc_cart_targetData, gene, aligner, dataset, parent){
  
  library(ggpubr)
  
  # bs <- 17 # Base font size for figures
  #print(target_id())
  #print(gene())
  
  # 2nd gene: case-insensitive, and debounced so we don't redraw on every keystroke.
  # (Normalised here instead of rewriting the text box, which fired the input twice.)
  gene2 <- debounce(reactive(normalize_gene(input$gene2)), 600)

  #################################################################
  #-------------------- DATA PREPARATION -------------------------#
  #################################################################
  
  # Setting up a list of grouping variables that are available for each dataset.
  dropdown_choices <- filter(colMapping, Module_Code != "Mutation" & !is.na(Final_Column_Label))$Final_Column_Name
  names(dropdown_choices) <- filter(colMapping, Module_Code != "Mutation" & !is.na(Final_Column_Label))$Final_Column_Label
  
  # Some dropdown choices are not available for all datasets - this function will filter the options
  # depending on which dataset the user has selected.
  disabled_choices <- reactive({
    x <- filter(colMapping, Module_Code != "Mutation" & is.na(!!sym(dataset())))$Final_Column_Name
    names(x) <- filter(colMapping, Module_Code != "Mutation" & is.na(!!sym(dataset())))$Final_Column_Label
    return(x)
  })
  
  #Updating the options for significance testing to reflect the
  #grouping variable chosen by the user.
  # observe({
  #   x <- unique(plotData()[[input$grouping_var]])
  #   x <- x[!is.na(x)]
  #   updateCheckboxGroupInput(session,
  #                            inputId = "comparisons",
  #                            label = "Select 2 of the following to compare",
  #                            choices = x)
  # })
  
  # Updating plot dropdown options based on the dataset selected by the user
  observeEvent(dataset(), {
    available <- dropdown_choices[!dropdown_choices %in% disabled_choices()]
    updateSelectInput(
      session = session,
      inputId = "grouping_var",
      choices = available,
      # keep the current grouping if the new cohort has it (avoids a second redraw)
      selected = intersect(c(input$grouping_var, available), available)[1])
  }, ignoreInit = T)
  
  observeEvent(input$key_button, {
    showModal(
      modalDialog(
        title = "Sample Type Key",
        HTML(
          paste(
            "AML: Acute Myeloid Leukemia",
            "APL: Acute Promyelocytic Leukemia",
            "JMML: Juvenile Myelomonocytic Leukemia",
            "TMD: Transient Myeloproliferative Disorder",
            "Cell line: Cell line",
            "CB: Cord Blood",
            "CD34+ PB: CD34+ Peripheral Blood",
            "DS: Down Syndrome AML",
            "MPN: Myeloproliferative Neoplasm",
            "NBM: Normal Bone Marrow",
            "MSNBM: Myeloid Sorted Normal Bone Marrow",
            "LSNBM: Lymphoid Sorted Normal Bone Marrow",
            sep = "<br>")
        ),
        easyClose = TRUE)
    )
  })
  
  #################################################################
  #------------------------- FUNCTIONS ---------------------------#
  #################################################################
  
  reLevel_cols <- function(col) {
    new_col <- col
    if (any(grepl("Other AML", col))) {
      new_col <- forcats::fct_relevel(new_col, "Other AML", after = Inf)
    }
    if (any(grepl("No Relevant CNV", col))) {
      new_col <- forcats::fct_relevel(col, "No Relevant CNV", after = Inf)
    }
    return(new_col)
  }
  
  # Filtering the ADC & CAR T-cell therapy data to select therapies targeting the gene of interest.
  # This will be used for the conditional button that links to the therapeutic database tab.
  therapyData <- reactive({
    filter(adc_cart_targetData, `Gene target` == gene())
  })
  
  # # transforming the counts data if using the star aligner method
  # waterData <- reactive({
  #   if (dataset() == "TARGET" && aligner() == "star"){
  #     genenames <- expData()$name
  #     exp_matrix <- expData()[,c(-1:-2)]
  #     rownames(exp_matrix) <- genenames
  #   } else {
  #     exp_matrix <- expData()
  #   }
  #   return(exp_matrix)
  # })
  
  # Pulls only the requested gene row(s), for samples that have clinical data.
  # Indexing the rows directly avoids copying the whole expression matrix.
  geneData <- reactive({
    mat <- expData()
    validate(
      need(gene(), "Please enter a gene symbol or miRNA in the text box to the left.") %then%
        need(gene() %in% rownames(mat), paste0(gene(), " does not exist in the counts data!\nDouble-check the symbol or ID, or try an alias/synonym."))
    )

    genes <- gene()
    if (input$plot_type == "sctr") {
      validate(
        need(gene2() != "", "Please enter a 2nd gene symbol or miRNA in the new text box.") %then%
          need(gene2() != gene(), "Please enter a different 2nd gene symbol.") %then%
          need(gene2() %in% rownames(mat), paste0(gene2(), " does not exist in the counts data!"))
      )
      genes <- c(genes, gene2())
    }

    samples <- intersect(clinData()$PatientID, colnames(mat))
    data.frame(Gene = genes, mat[genes, samples, drop = FALSE], check.names = FALSE)
  })

  # Transforming the counts into a long-format dataframe (to use with ggplot).
  plotData <- reactive({
    
    # Should prevent the user from selecting "Malignancy" or "Tissue" as the grouping variable for the initialized TARGET dataset 
    # Needed to add in some additional checks as it is the case that when the user has a selected filter and then switches datasets
    # it might not be available for the new dataset
    validate(
      need(!((dataset() %in% c("TARGET", "BeatAML", "SWOG", "TCGA", "StJude", "GMKF", "CCLE", "PCGP AML", "PCGP", "CLL", "MM", "MLL MDS", "MLL AML")) && (input$grouping_var %in% disabled_choices())), "That grouping option is not available for this dataset.\nPlease select another option."))
    
    plotDF <- geneData() %>%
      pivot_longer(names_to = "PatientID", values_to = "Expression", -Gene) %>%
      drop_na(Expression) %>% # Removing samples without expression data from the dataset
      mutate(across(Expression, ~as.numeric(.))) %>%
      left_join(., clinData(), by = "PatientID") %>%
      mutate(Log2 = log2(Expression + 1))
    
    # filter by min/max expression cutoffs if provided
    if (!is.na(input$min_expressors) && input$min_expressors > 0) {
      plotDF <- plotDF %>% filter(Expression >= input$min_expressors)
    }
    if (!is.na(input$max_expressors)) {
      plotDF <- plotDF %>% filter(Expression <= input$max_expressors)
    }
    
    # Modifying the chosen grouping variable to keep the NBMs and PBs from being categorized as NA.
    # This keeps them on the plot - if they're recategorized as NA, they will be removed from the final plot.
    plotDF <- plotDF %>%
      mutate_at(vars(any_of(!!input$grouping_var), -one_of("Age.Category", "Cell.Line")), ~case_when(Disease.Group == "NBM" ~ "NBM",
                                                                                        Disease.Group == "MSNBM" ~ "MSNBM",
                                                                                        Disease.Group == "LSNBM" ~ "LSNBM",
                                                                                        Disease.Group == "CD34+ PB" ~ "CD34+ PB",
                                                                                        TRUE ~ .)) %>%
      mutate(across(any_of(c("MLL.Fusion", "Rare.Fusion", "Primary.Fusion", "SNVs", "Primary.CNV")), ~reLevel_cols(.)))
  
    normals <- c("CD34+ PB", "NBM", "MSNBM", "LSNBM")
    
    if (!(input$grouping_var %in% c("Cell.Line", "Age.Category", "Risk"))) {
      plotDF[[input$grouping_var]] <- forcats::fct_relevel(
        as.factor(plotDF[[input$grouping_var]]),
        normals,
        after = Inf
      )
    }
    
    # Category ordering for each cohort is defined in cohorts.R
    plotDF <- apply_level_order(plotDF, dataset(), normals)

      # Setting the patient order using factor levels, so they won't be rearranged
      # alphabetically by ggplot (this step is required for waterfall plots made w/ ggplot)
    if (input$grouping_var == "SNVs") {
        # Mutation columns of interest
        mutation_cols <- c("WT1.Mutation", "NPM1.Mutation", "FLT3.ITD", "CEBPA.Mutation")
        
        # Remove existing SNVs column if present
        if ("SNVs" %in% colnames(plotDF)) {
          plotDF <- plotDF %>% dplyr::select(-SNVs)
        }
        
        # Reshape data to long format for mutations
        long_df <- plotDF %>%
          pivot_longer(cols = all_of(mutation_cols), names_to = "SNVs", values_to = "Value") %>%
          filter(Value == "Yes") %>%
          dplyr::select(-Value)
        
        # Identify patients with mutations
        patients_with_mutations <- unique(long_df$PatientID)
        
        # Identify control samples to always include
        control_samples <- plotDF %>%
          filter(Disease.Group %in% c("CD34+ PB", "NBM", "MSNBM", "LSNBM"))
        
        # Create entries for control samples that should have "No Mutation"
        control_samples_no_mutation <- control_samples %>%
          filter(!PatientID %in% patients_with_mutations) %>%
          mutate(SNVs = Disease.Group) %>%
          dplyr::select(PatientID, SNVs, Expression, Log2)
        
        # Create entries for other patients without mutations
        other_no_mutation_df <- plotDF %>%
          filter(!PatientID %in% patients_with_mutations,
                 !PatientID %in% control_samples$PatientID) %>%
          mutate(SNVs = NA) %>%
          dplyr::select(PatientID, SNVs, Expression, Log2)
        
        # Combine all data: mutation data, control samples without mutation, and other patients without mutation
        plotDF <- bind_rows(long_df, control_samples_no_mutation, other_no_mutation_df)
        
        # Clean up SNVs column to remove ".Mutation" from mutation column names
        plotDF$SNVs <- sub("\\.Mutation$", "", plotDF$SNVs)
        plotDF$SNVs <- fct_relevel(plotDF$SNVs, c("CEBPA", "FLT3.ITD", "NPM1", "WT1", "CD34+ PB", "NBM", "MSNBM", "LSNBM"))
      }

  if (input$plot_type == "wf") {
    plotDF <- plotDF %>%
      arrange(!!sym(input$grouping_var), Expression) %>%
      mutate(SampleID = row_number())  # unique ID per row
    
    # Now use SampleID for factoring instead of PatientID
    plotDF$SampleID <- factor(plotDF$SampleID, levels = plotDF$SampleID)
  }
    return(plotDF)
  })
  
  # ── Group picker ──────────────────────────────────────────────────────────
  # We remember which groups the user has UN-ticked, rather than which are ticked.
  # A stale selection left over from the previous grouping variable then can't
  # cause a partial plot to be drawn first.
  excluded <- reactiveVal(character())

  # All groups available for the current grouping variable (ignores TPM cutoffs
  # only when they leave nothing to show)
  groups <- reactiveVal(character())

  observeEvent(list(input$grouping_var, dataset()), excluded(character()),
               priority = 20)

  observe({
    # Fetch the data on its own line: with Bioconductor packages loaded, levels()
    # is an S4 generic and would turn a quiet validate() message into a real error
    df <- plotData()
    grps <- levels(droplevels(factor(df[[input$grouping_var]])))
    groups(grps)   # reactiveVal: only notifies if the set of groups changed
  }, priority = 10)

  observeEvent(list(groups(), input$grouping_var, dataset()), {
    shinyWidgets::updatePickerInput(
      session  = session,
      inputId  = "selected_groups",
      choices  = groups(),
      selected = setdiff(groups(), excluded())
    )
  })

  observeEvent(input$selected_groups, {
    # nothing ticked = show everything (same as before)
    excluded(if (length(input$selected_groups) == 0) character()
             else setdiff(groups(), input$selected_groups))
  }, ignoreNULL = FALSE, ignoreInit = TRUE, priority = 15)

  # ── Everything the plot and table need, in one place ──────────────────────
  build_spec <- function() {
    df <- plotData()
    df <- df[!df[[input$grouping_var]] %in% excluded(), , drop = FALSE]
    validate(need(nrow(df) > 0, "No samples match the current filters."))
    list(data    = df,
         group   = input$grouping_var,
         type    = input$plot_type,
         gene    = gene(),
         gene2   = if (input$plot_type == "sctr") gene2() else "",
         dataset = dataset())
  }

  # A reactiveVal only invalidates when its value actually changes, so the chain of
  # input updates after a cohort/grouping switch can't redraw an identical plot.
  spec_val <- reactiveVal(NULL)
  observe({
    spec_val(tryCatch(build_spec(), shiny.silent.error = function(e) e))
  })
  spec <- reactive({
    s <- spec_val()
    req(!is.null(s))
    if (inherits(s, "condition")) stop(s)   # re-show the validation message
    s
  })


  #----------------- Plot generation function -------------------#
  plotFun <- reactive({
    s <- spec()
    filteredData <- s$data
    
    add_download_config <- function(p) {
      p %>% plotly::config(
        toImageButtonOptions = list(
          format = "png",
          filename = paste0(s$dataset, "_", s$gene, "_", s$group, "_", s$type),
          width    = 1600,
          height   = 800,
          scale    = 3.5     # 3x pixel density — crisp at any size
        )
      )
    }
    
    if (grepl("^(hsa-)?(mir|let)-|^MIMAT", s$gene, ignore.case = TRUE)) {
      units <- "RPM"
    } else {
      units <- "TPM"
    }
    
    # Selecting units to display on the y-axis
    if (input$log == TRUE) {
      expCol   <- "Log2"
      expLabel <- paste0("log2(", units, " + 1)")
      yaxLab   <- paste0("\n", s$gene, " Expression (log2 ", units, " + 1)\n")
    } else {
      expCol   <- "Expression"
      expLabel <- units
      yaxLab   <- paste0("\n", s$gene, " Expression (", units, ")\n")
    }
    
    # Customizing the x-axis labels based on user input
    xaxLabs <- if (input$labels == TRUE) {
      element_text(hjust = 1, vjust = 1, angle = 90)
    } else {
      element_blank()
    }
    
    # Removes the plot legend if you turn on x-axis labels
    plotLegend <- ifelse(input$labels == TRUE, FALSE, TRUE)
    
    if (s$type == "bx") { # Generating box plots
      # Check data before plotting
      data_check <- filteredData %>%
        drop_na(s$group)  # Make sure grouping var and expCol are valid
      
      # Dynamically refer to the expCol column using tidy eval (!!sym())
      p <- data_check %>%
        ggplot(aes_string(x = s$group, y = expCol, fill = s$group)) +
        theme_classic(base_size = bs, base_family = "Helvetica") +
        labs(x = NULL, y = yaxLab, fill = gsub("\\.", " ", s$group)) +
        theme(axis.title.y = element_text(size = bs),
              axis.text.x = xaxLabs,
              axis.text.y = element_text(size = bs),
              plot.title = element_text(size = bs + 2, hjust = 0.5),
              legend.position = "bottom",
              legend.text = element_text(size = bs - 4),
              legend.title = element_blank()) +
        geom_boxplot(width = 0.2, outlier.shape = NA, aes_string(fill = s$group), color = "black") + 
        guides(color = "none")
      
      # Try to convert to a plotly plot with interactive tooltips
      p <- ggplotly(p, tooltip = c("y", "color"), dynamicTicks = TRUE)
      
      # Adjust legend position in plotly
      p <- layout(p,
                  showlegend = plotLegend,
                  legend = list(orientation = "h", 
                                y = -0.1, 
                                x = 0.5, 
                                xanchor = "center"
                  ),
                  xaxis = list(tickfont = list(size = bs)),
                  margin  = list(t = 20, b = 0, l = 0, r = 30))
      
      p
      add_download_config(p)
      
    } else if (s$type == "str") {
      plot_df <- filteredData %>%
        drop_na(!!sym(s$group)) %>%
        mutate(
          grouping_var = as.factor(.data[[s$group]]),
          tooltip = paste0(
            "PatientID: ", PatientID, "\n",
            "Expression: ", round(.data[[expCol]], 3), " ", expLabel, "\n",
            "Group: ", .data[[s$group]]
          )
        )
      
      p <- ggplot(plot_df, aes(
        x = grouping_var,
        y = !!sym(expCol),
        color = grouping_var,
        text = tooltip
      )) +
        geom_jitter(position = position_jitter(width = 0.2, height = 0), size = 0.75) +
        
        # Add one black median line per group
        stat_summary(
          fun = median,
          geom = "crossbar",
          width = 0.5,
          color = "black",
          fatten = 0.8,
          aes(group = grouping_var)
        ) +
        
        labs(x = NULL, y = yaxLab, color = gsub("\\.", " ", s$group)) +
        theme_classic(base_size = bs, base_family = "Helvetica") +
        theme(
          axis.title.y = element_text(size = bs),
          axis.text.x = xaxLabs,
          axis.text.y = element_text(size = bs),
          plot.title = element_text(size = bs + 2, hjust = 0.5),
          legend.position = "bottom",
          legend.text = element_text(size = bs - 4),
          legend.title = element_blank()
        )
      
      p <- ggplotly(p, tooltip = "text")
      
      # Loop over traces and update only those with a legend entry
      for (i in seq_along(p$x$data)) {
        if (!is.null(p$x$data[[i]]$name) && p$x$data[[i]]$mode == "markers") {
          p$x$data[[i]]$marker$size <- 6  # Adjust this number to increase legend dot size
          p$x$data[[i]]$showlegend <- TRUE
        }
      }
      
      # Adjust the legend layout if needed
      p <- layout(
        p,
        showlegend = plotLegend,
        legend = list(
          orientation = "h",
          y = -0.1,
          x = 0.5,
          xanchor = "center",
          itemsizing = "constant",
          margin  = list(t = 20, b = 0, l = 0, r = 30)
        )
      )
      
      p
      
      add_download_config(p)
    } else if (s$type == "wf") {

      p <- make_waterfall(df = filteredData, group = s$group, expCol = expCol,
                          expLabel = expLabel, yaxLab = yaxLab,
                          subtype = s$dataset == "PCGP")
      add_download_config(p)

    } else if (s$type == "sctr") { # Generating a scatter plot
      
      p <- filteredData %>%
        drop_na(s$group) %>%
        filter(Disease.Group == c("AML")) %>%
        ungroup() %>%
        dplyr::select(PatientID, Gene, Expression, !!sym(s$group)) %>%
        pivot_wider(names_from = "Gene", values_from = "Expression")
      
      if (input$log == TRUE) {
        p <- p %>%
          mutate(expCol_1 = log2(!!sym(s$gene) + 1),
                 expCol_2 = log2(!!sym(s$gene2) + 1))
        xaxLab <- paste0("\n", s$gene, " (log2 ", units, " + 1)")
        yaxLab <- paste0(s$gene2, " (log2 ", units, " + 1)\n")
      } else {
        xaxLab <- paste0("\n", s$gene, " (", units, ")")
        yaxLab <- paste0(s$gene2, " (", units, ")\n")
        p <- p %>%
          dplyr::rename(expCol_1 = !!sym(s$gene),
                 expCol_2 = !!sym(s$gene2))
      }
      
      # Calculate correlation and p-value
      correlation <- cor.test(p$expCol_1, p$expCol_2, method = "pearson")
      p_value <- round(correlation$p.value, 6)
      
      p <- p %>%
        ggpubr::ggscatter(.,  x = "expCol_1", y = "expCol_2",
                          cor.coef = FALSE,
                          cor.coef.size = 7,
                          cor.method = "spearman",
                          xlab = xaxLab,
                          ylab = yaxLab,
                          size = 2,
                          add = "reg.line",
                          conf.int = TRUE,
                          color = s$group,
                          add.params = list(color = "black", fill = "grey90", size = 1)) +
        guides(color = guide_legend(override.aes = list(size = 5, shape = 16))) +
        theme(axis.title = element_text(size = bs),
              axis.text = element_text(size = bs),
              legend.text = element_text(size = bs - 4),
              legend.title = element_blank(),
              legend.position = "bottom")
      
      p <- ggplotly(p, dynamicTicks = TRUE)
      
      # Add p-value annotation
      p <- p %>% 
        layout(annotations = list(
          x = 1,
          y = 1,
          text = paste("p-value =", p_value),
          xref = "paper",
          yref = "paper",
          showarrow = FALSE,
          font = list(size = 22)
        ))
      
      # Adjust legend position in plotly
      p <- layout(p, 
                  legend = list(orientation = "h", 
                                y = -0.2, 
                                x = 0.5, 
                                xanchor = "center",
                                margin  = list(t = 20, b = 0, l = 0, r = 30)
                  ))
      p
      add_download_config(p)
      
    }
    
    ### Perform Statistical Comparison ###
  #   if (length(input$comparisons) > 1) {
  #     validate(
  #       need(length(input$comparisons > 1), "Please select 2 groups to compare."))
  #     # c <- ggpubr::stat_compare_means(method = "wilcox.test", comparisons = list(input$comparisons)) ### This no longer works when using ggplotly (fails to recognize added geom)
  #     
  #     ### Manually generate the comparison and add to plot ###
  #     
  #     # Sort plot data for the comparitors of interest
  #     df <- filteredData() %>% 
  #       drop_na(input$grouping_var) %>%
  #       filter(!!as.name(input$grouping_var) %in% input$comparisons) %>%
  #       ungroup()
  #     
  #     # Create the formula
  #     grouping_var <- input$grouping_var
  #     formula <- as.formula(paste0("Expression ~ ", grouping_var))
  #     test <- compare_means(formula = formula, data = df, method = "wilcox.test")
  #     
  #     p_value <- test$p
  #     
  #     # Add the result from the statistical test as an annotation to the plot
  #     y = ifelse(input$log == TRUE, max(filteredData()$Log2) + 1, max(filteredData()$Expression) + 1)
  #     
  #     p <- p %>% add_annotations(
  #       text = paste("p-value:", format(p_value, digits = 3)),
  #       x = 1.5, y = y,
  #       showarrow = FALSE
  #     )
  #     
  #   } else {
  #     p # Return the plot as-is with no additional geom layers
  #   }
  })
  
  #----------------- Summary table function -------------------#
  # Function to generate an expression summary table from the plot data
  
  ### Needs to be treated a little differently for cell line data, we don't want to group by Disease.Group
  ### Instead want to plot all cell lines individually for sorting. E.g., don't use Disease.Group as a grouping variable.
  
  # Function to generate an expression summary table from the plot data
  tableFun <- reactive({
    s <- spec()
    data <- s$data %>%
      drop_na(all_of(s$group))
    
    grouped_data <- if (s$dataset == "CCLE" && s$group == "Disease.Group") {
      group_by(data, Name)
    } else {
      group_by(data, !!as.name(s$group))
    }
    
    summarized_data <- grouped_data %>%
      dplyr::summarize(
        N = n(),
        Gene = s$gene,
        `Mean (TPM)` = round(mean(Expression, na.rm = TRUE), 2),
        `Median (TPM)` = round(median(Expression, na.rm = TRUE), 2),
        `Range (TPM)` = paste0(round(min(Expression), 2), " - ", round(max(Expression), 2)),
        `N >= 5 (TPM)` = sum(Expression >= 5, na.rm = TRUE),
        `% >= 5 (TPM)` = round(sum(Expression >= 5, na.rm = TRUE) / n() * 100, 2),
        .groups = "keep"
      )
    
    if (s$dataset == "PCGP" && "Subtype" %in% colnames(data)) {
      summarized_data <- left_join(summarized_data, data %>%
                                     group_by(!!as.name(s$group)) %>%
                                     summarize(Subtype = paste(unique(Subtype), collapse = ", "), .groups = "drop"), 
                                   by = s$group)
    }
    
    summarized_data
  })
  
  
  
  
  #################################################################
  #-------------------- FINAL MODULE OUTPUTS ---------------------#
  #################################################################
  
  #-------------------- Plot tab -----------------------#
  
  # Saving the plot to the output list object so it can be run & saved reactively
  output$plot <- renderPlotly({
    plotFun()
  }) %>% bindEvent(spec_val(), input$log, input$labels,
                   ignoreNULL = FALSE, ignoreInit = FALSE)
  
  # Adding a download button widget for the plot
  output$plot_download <- downloadHandler(
    filename = function() {
      paste0(dataset(), "_AML_", gene(), "_", input$grouping_var, "_", input$plot_type, "_generated_", format(Sys.time(), "%m.%d.%Y"), ".png")
    },
    content = function(file) {
      ggsave(filename = file, plot = plotFun(), width = 6, height = 4.5, device = "png", dpi = 250)
    }
  )
  
  output$ggplot_download <- downloadHandler(
    filename = function() {
      paste0(dataset(), "_AML_", gene(), "_", input$grouping_var, "_ggplotObject_generated_", format(Sys.time(), "%m.%d.%Y"), ".RDS")
    },
    content = function(file) {
      withProgress(message = "Preparing RDS file", detail = "This may take a while...", value = 0, {
        for (i in 1:50) {
          incProgress(1/70)
          Sys.sleep(0.25)
        }
      })
      saveRDS(object = plotFun(), file = file, compress = F)
    }
  )
  
  #-------------------- Data tab -----------------------#
  
  # https://glin.github.io/reactable/articles/examples.html#conditional-styling
  output$table <- DT::renderDataTable({
    
    DT::datatable(tableFun(),
                  class = "compact nowrap hover row-border order-column", # Defines the CSS formatting of the final table, can string multiple options together
                  callback = DT::JS("$('table.dataTable.no-footer').css('border-bottom', 'none');"),
                  extensions = 'Buttons', # See https://rstudio.github.io/DT/extensions.html for more extensions & features
                  options = list(scrollY = "70vh",
                                 dom = 'Bfrtip',
                                 buttons = list(
                                   list(extend = 'excel', filename = paste0(dataset(), "_AML_", gene(), "_Summary_Table_generated_", format(Sys.time(), "%m.%d.%Y")))),
                                 scrollX = TRUE,
                                 searchHighlight = TRUE,
                                 pageLength = 5000
                  ),
                  escape = F) %>%
      DT::formatStyle(columns = c(1,2,4), fontSize = "100%")
  })
  
  # This will hide the ADC/CAR T action buttons if the gene isn't the target of any clinical trials
  observeEvent(gene(), {
    shinyjs::toggle("adc_flag", condition = nrow(therapyData()) > 0)
  })
  
  # The server side of the ADC/CAR T action button that will switch the user
  # when clicked
  observeEvent(input$adc_flag, {
    newval <- "extData"
    updateTabItems(session = parent, "sdbr", selected = newval)
  })
  
}
