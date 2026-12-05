# Define UI for data upload app ----
VERSION <- "v1.28"
DEBUG <- T
ENABLE_PEPTIDE_ANALYSIS <- T
if (ENABLE_PEPTIDE_ANALYSIS) {
  analysis_options <- c("LFQ"="LFQ", "TMT"="TMT", "DIA"="DIA",
                        "LFQ (peptide)"="LFQ-peptide", "TMT (peptide)"="TMT-peptide", "DIA (peptide)"= "DIA-peptide",
                        "LFQ (site)"="LFQ-site", "TMT (site)"= "TMT-site", "DIA (site)"= "DIA-site")
} else {
  analysis_options <- c("LFQ"="LFQ", "TMT"="TMT", "DIA"="DIA")
}

ui <- function(request){shinyUI(
  dashboardPage(
    skin = "blue",
    dashboardHeader(title = "FragPipe-Analyst"),
    # disable = TRUE),# Disable title bar
    dashboardSidebar(
      sidebarMenu(
        id="tabs_selected",
        convertMenuItem(
          tabName = "home",
          menuItem('Home', icon=icon("home"), selected = TRUE, tabName = "home")
        ),
        convertMenuItem(
          tabName = 'analysis',
          menuItem("Analysis", tabName="analysis", icon=icon("flask"),
                   selectInput("exp", "Data type:", analysis_options, selected = "LFQ"),
                   conditionalPanel(
                     condition = "input.exp == 'LFQ'",
                     fileInput('lfq_expr', 'Upload combined_protein.tsv',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     fileInput('lfq_manifest', 'Upload experiment annotation',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     radioButtons("lfq_type",
                                  "Intensity Type",
                                  choices = c("Intensity"="Intensity",
                                              "MaxLFQ Intensity"="MaxLFQ",
                                              "Spectral Count"="Spectral Count"),
                                              selected = "Intensity"),
                     tags$hr(),
                     downloadLink("lfq_example", label="Example LFQ data"),
                     br(),
                     downloadLink("lfq_annotation", label="Example annotation")),
                   conditionalPanel(
                     condition = "input.exp == 'TMT'",
                     fileInput('tmt_expr', 'Upload gene-level or protein-level TMT-I report *.tsv',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     fileInput('tmt_annot', 'Upload experiment annotation',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv'))
                     ),
                   conditionalPanel(
                     condition = "input.exp == 'DIA'",
                     fileInput('dia_expr', 'Upload protein group (PG) matrix *.tsv or abundance_protein_*.tsv',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     fileInput('dia_manifest', 'Upload experiment annotation',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv'))),
                   conditionalPanel(
                     condition = "input.exp == 'LFQ-peptide'",
                     fileInput('lfq_pept_expr', 'Upload combined_peptide.tsv',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     fileInput('lfq_pept_annot', 'Upload experiment annotation',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     radioButtons("lfq_pept_type",
                                  "Intensity Type",
                                  choices = c("Intensity"="Intensity",
                                              "MaxLFQ Intensity"="MaxLFQ",
                                              "Spectral Count"="Spectral Count"),
                                  selected = "Intensity"),
                   ),
                   conditionalPanel(
                     condition = "input.exp == 'LFQ-site'",
                     fileInput('lfq_site_expr', 'Upload combined_site_*.tsv',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     fileInput('lfq_site_annot', 'Upload experiment annotation',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     radioButtons("lfq_site_type",
                                  "Intensity Type",
                                  choices = c("Intensity"="Intensity",
                                              "MaxLFQ Intensity"="MaxLFQ"),
                                  selected = "Intensity"),
                   ),
                   conditionalPanel(
                     condition = "input.exp == 'TMT-peptide'",
                     fileInput('tmt_pept_expr', 'Upload peptide-level TMT-I report *.tsv',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     fileInput('tmt_pept_annot', 'Upload experiment annotation',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv'))
                   ),
                   conditionalPanel(
                     condition = "input.exp == 'TMT-site'",
                     fileInput('tmt_site_expr', 'Upload single-site TMT-I report *.tsv',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     fileInput('tmt_site_annot', 'Upload experiment annotation',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv'))
                   ),
                   conditionalPanel(
                     condition = "input.exp == 'DIA-peptide'",
                     fileInput('dia_pept_expr', 'Upload peptide-level report *.tsv',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     fileInput('dia_pept_annot', 'Upload experiment annotation',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv'))
                   ),
                   conditionalPanel(
                     condition = "input.exp == 'DIA-site'",
                     fileInput('dia_site_expr', 'Upload DIA single-site report *.tsv',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv')),
                     fileInput('dia_site_annot', 'Upload experiment annotation',
                               accept=c('text/tsv',
                                        'text/tab-separated-values,text/plain',
                                        '.tsv'))
                   ),
                 tags$hr(),
                 menuItem("Advanced Options",tabName="advanced", icon = icon("cogs"),
                          checkboxInput("contam_rm", "Remove contaminant proteins", value = TRUE),
                          numericInput("min_global_appearance",
                                       "Min percentage of non-missing values globally",
                                       min = 0, max = 100, value = 0),
                          numericInput("min_appearance_each_condition",
                                       "Min percentage of non-missing values in at least one condition",
                                       min = 0, max = 100, value = 0),
                          radioButtons("DE_type",
                                       "Type of DE analysis",
                                       choices = c("all pairs"="all", "test vs control"="control", "one vs others"="others",
                                                   "custom comparisons"="manual")),
                          conditionalPanel(
                            condition = "input.DE_type != 'manual'",
                            textInput("control_condition",
                                      "Name(s) of control condition",
                                      value="")
                          ),
                          conditionalPanel(
                            condition = "input.DE_type == 'manual'",
                            textInput("custom_comparisons",
                                      "Comparisons (test_vs_control), separated by ';'",
                                      value="",
                                      placeholder="A_vs_B;C_vs_D")
                          ),
                          # checkboxInput("paired",
                          #               "Paired test", FALSE),
                          numericInput("p", 
                                       "DE Adjusted p-value cutoff",
                                       min = 0, max = 0.1, value = 0.05),
                          numericInput("lfc",
                                       "DE Log2 fold change cutoff",
                                       min = 0, max = 10, value = 1),
                          radioButtons("normalization",
                                       "Normalization type",
                                       choices = c("No normalization"="none",
                                                   "Variance stabilizing normalization (LFQ and DIA only)"="vsn",
                                                   "Median centered"="MD"
                                                   ), selected = "none"),
                          radioButtons("imputation",
                                       "Imputation type",
                                       choices = c("No imputation"="none", "Perseus-type"="man", "knn"="knn",
                                                   # "bpca"="bpca", "RF"="RF",
                                                   "MLE"="MLE", "min"="min", "zero"="zero"),
                                       selected = "man"),
                          radioButtons("fdr_correction",
                                       "Type of FDR correction",
                                       choices =  c("Benjamini Hochberg"="BH",
                                                    "Local and tail area-based"="fdrtool"
                                       ), selected= "BH")
                          # numericInput("k_number",
                          #              "Number of clusters in heatmap",
                          #              min = 1, max = 10, value = 3)
                 ),
               tags$hr(),
               actionButton("analyze", "Run"),
               #actionButton("load_data", "Load example data")
               tags$script(HTML("
                 $(document).ready(function() {
                    $('#analyze').on('click', function(){$(this).blur()});
                  });
                "))
        )),
        # convertMenuItem(menuItem('Demo', icon=icon("eye"), tabName = "demo"), tabName = "demo"),
        convertMenuItem(
          tabName = "info",
          menuItem('Documentation', icon=icon("question"),
                    tabName = "info"))
        )
    ), # sidebar close

 ################################################################ 
    ## DASHBOARD BODY
 ################################################################ 
    
    dashboardBody(
      useShinyjs(), #imp to use shinyjs functions

      # comment out when testing on local
      tags$head(includeHTML(("google_analytics.html"))),
     
      tags$head(
        tags$link(rel = "stylesheet", type = "text/css", href = "./css/custom.css")
      ),
      
      tags$head(tags$script(HTML(
        ifelse(DEBUG, '', '// Enable navigation prompt
          window.onbeforeunload = function() {
          return "Changes that you made may not be saved.";
        };')
      ))),

      ## Add side menu
      tabItems(
        tabItem(tabName = "home",
                fluidRow(
                  box(
                    title = "Overview",
                    width = 12,
                    solidHeader = TRUE,
                    status = "primary",
                    h3("FragPipe-Analyst"),
                    p(HTML(paste0(
                      "FragPipe-Analyst is an easy-to-use, interactive web application developed to perform",
                      " differential expression analysis with &ldquo;one click&rdquo; and to visualize quantitative proteomic datasets analyzed using ",
                      a(href="https://fragpipe.nesvilab.org/", target="_blank", "FragPipe"), " computational platform.",
                      " It is compatible with the LFQ-MBR, TMT, and DIA quantification workflows in FragPipe,",
                      " and supports analysis at the protein, peptide, and site levels (including phosphoproteomics and other PTM site-level analyses).",
                      " FragPipe-Analyst is based on the original ",
                      a(href="https://bioinformatics.erc.monash.edu/apps/LFQ-Analyst/", target="_blank", "LFQ-Analyst"),
                      " code."))),
                    br(),
                    fluidRow(
                      column(width = 4,
                        h4("Features"),
                        tags$ul(
                          tags$li("Support for LFQ (protein, peptide, site), TMT (protein, peptide, site), and DIA (protein, peptide, site) workflows"),
                          tags$li("Differential expression analysis"),
                          tags$li("Enrichment analysis (GO/Pathways)"),
                          tags$li("Imputation (optional)"),
                          tags$li("Data visualization"),
                          tags$ul(
                            tags$li("PCA"),
                            tags$li("Sample correlation"),
                            tags$li("Heatmaps"),
                            tags$li("Missing values inspection"),
                            tags$li("Sample coverage"),
                            tags$li("Intensity plots for selected protein/peptide/site(s)"),
                            tags$li("Imputation effect evaluation")
                          ),
                        )
                      ),
                      column(width = 8,
                        h4("Example Results"),
                        fluidRow(
                          style='margin: 0px;',
                          column(width = 6, box(width="100%", img(src="PCA_plot.png", style="width: 100%;"))),
                          column(width = 6, box(width="100%", img(src="heatmap.png", style="width: 100%;")))
                        )
                      )
                    ),
                    br(),
                    fluidRow(
                      column(width = 4,
                        h4("Sidebar tabs"),
                        tags$ul(
                          tags$li(tags$b("Analysis: "),"perform your own analysis"),
                          tags$li(tags$b("Documentation: "), "Learn more about how to use FragPipe-Analyst")
                          # tags$li(tags$b("Demo: "),"familiarise yourself with FragPipe-Analyst by browsing through pre-analysed results"),
                        )
                      ),
                      column(width = 8,
                        h4("Support"),
                        tags$ul(
                          tags$li(tags$b("Questions/Suggestions/Bug reports: "), "Ask us in ", tags$a(href="https://github.com/Nesvilab/FragPipe-Analyst-doc", target="_blank", "our GitHub forum"), "."),
                          tags$li(tags$b("Documentation/Tutorials: "), "Learn more ", tags$a(href="https://fragpipe-analyst-doc.nesvilab.org/", target="_blank", "here"), "."),
                          tags$li(tags$b("Servers:"), "Our production (stable) server is at ", tags$a(href="https://fragpipe-analyst.org/", target="_blank", "https://fragpipe-analyst.org/"), "but we also provide our latest dev server ", tags$a(href="http://fragpipe-analyst.nesvilab.org/", target="_blank", "http://fragpipe-analyst.nesvilab.org/"), "with most recent updates and bug fixes."),
                        )
                      )
                    )
                  ) # box 1 closed
                 ) # fluidRow close
                ), # home tab close
      tabItem(tabName = "analysis",
      div(id="quickstart_info",
                    fluidPage(
                      box(
                        title = "Getting Started",
                        h3(tags$b(span("Quick Start", style="text-decoration:underline"))),
                        tags$ul(
                          tags$li("Choose the type of experiment you performed. Currently, DDA-based LFQ (MS1-based or spectral count), TMT, and DIA are supported. Users could also choose to perform analysis at the protein, peptide, or site levels."),
                          tags$li("For DDA LFQ:",
                                  tags$ul(
                                    tags$li("For protein:", "Select", tags$b("LFQ"), "as the data type.",
                                            "Then, upload ", tags$b("combined_protein.tsv "), "generated by ",
                                                      tags$a(href="https://github.com/Nesvilab/IonQuant", target="_blank", "IonQuant"),
                                                      " in ", tags$a(href="https://fragpipe.nesvilab.org/", target="_blank", "FragPipe")),
                                    tags$li("For peptide:", "Select", tags$b("LFQ (peptide)"), "as the data type.",
                                            "Then, upload ", tags$b("combined_peptide.tsv "), "generated by ",
                                                      tags$a(href="https://github.com/Nesvilab/IonQuant", target="_blank", "IonQuant"),
                                                      " in ", tags$a(href="https://fragpipe.nesvilab.org/", target="_blank", "FragPipe")),
                                    tags$li("For site:", "Select", tags$b("LFQ (site)"), "as the data type.",
                                            "Then, upload ", tags$b("combined_site_[mod].tsv "),
                                                      "(e.g., ", tags$b("combined_site_STY_79.9663.tsv"), ") generated by ",
                                                      tags$a(href="https://github.com/Nesvilab/IonQuant", target="_blank", "IonQuant"),
                                                      " in ", tags$a(href="https://fragpipe.nesvilab.org/", target="_blank", "FragPipe")),
                                    tags$li("Upload ", tags$b("experiment_annotation.tsv"), "file. Edit the template file generated by FragPipe;",
                                                    " Check ", tags$a(href="https://github.com/MonashProteomics/FragPipe-Analyst/tree/main/docs", target="_blank", "here"),
                                                    " for details."),
                                    tags$li("Select quantification method (MS1-based Intensity or MaxLFQ Intensity, or spectral counts).")
                                  )
                          ),
                          tags$li("For TMT:",
                                  tags$ul(
                                    tags$li("For protein or gene:", "Select", tags$b("TMT"), "as the data type and upload gene-level report",
                                            tags$b("[abundance/ratio]_gene_[normalization].tsv"), "or protein-level report",
                                            tags$b("[abundance/ratio]_protein_[normalization].tsv"), "generated by ",
                                            tags$a(href="https://tmt-integrator.nesvilab.org/", target="_blank", "TMT-Integrator (TMT-I)"), "in ",
                                            tags$a(href="https://fragpipe.nesvilab.org/", target="_blank", "FragPipe"),
                                            "(we recommend ", tags$b("abundance_gene_MD.tsv"), "file)."),
                                    tags$li("For peptide:", "Select", tags$b("TMT (peptide)"), "as the data type and upload peptide-level report",
                                            tags$b("[abundance/ratio]_peptide_[normalization].tsv"), "generated by ",
                                            tags$a(href="https://tmt-integrator.nesvilab.org/", target="_blank", "TMT-Integrator (TMT-I)"), "in ",
                                            tags$a(href="https://fragpipe.nesvilab.org/", target="_blank", "FragPipe"),
                                            "(we recommend ", tags$b("abundance_peptide_MD.tsv"), "file)."),
                                    tags$li("For site:", "Select", tags$b("TMT (site)"), "as the data type and upload single-site report",
                                            tags$b("[abundance/ratio]_single-site_[normalization].tsv"), "generated by ",
                                            tags$a(href="https://tmt-integrator.nesvilab.org/", target="_blank", "TMT-Integrator (TMT-I)"), "in ",
                                            tags$a(href="https://fragpipe.nesvilab.org/", target="_blank", "FragPipe"),
                                            "(we recommend ", tags$b("abundance_single-site_MD.tsv"), "file)."),
                                    tags$li("Upload", tags$b("experiment_annotation.tsv"), "file. Edit the template file generated by FragPipe;",
                                            " Check ", tags$a(href="https://github.com/MonashProteomics/FragPipe-Analyst/tree/main/docs", target="_blank", "here"),
                                            " for details.")
                                  )
                          ),
                          tags$li("For DIA:",
                                  tags$ul(
                                    tags$li("For protein:", "Select", tags$b("DIA"), "as the data type and protein group (PG) matrix (", tags$b("report.pg_matrix.tsv"), ") generated by ",
                                            tags$a(href="https://github.com/vdemichev/DiaNN", target="_blank", "DIA-NN"),
                                            " in ", tags$a(href="https://fragpipe.nesvilab.org/", target="_blank", "FragPipe")),
                                    tags$li("For peptide:", "Select", tags$b("DIA (peptide)"), "as the data type and  peptide-level report (", tags$b("abundance_peptide_[MS1/MS2quant]_[normalization].tsv"), ") generated by ",
                                            " by ", tags$a(href="https://fragpipe.nesvilab.org/", target="_blank", "FragPipe"),
                                            "(we recommend ", tags$b("abundance_peptide_MS2quant_Norm.tsv"), "file)."),
                                    tags$li("For site:", "select", tags$b("DIA (site)"), "as the data type and upload single site report (", tags$b("abundance_single-site_[normalization].tsv"), ") generated by ",
                                            tags$a(href="https://fragpipe.nesvilab.org/", target="_blank", "FragPipe")),
                                    tags$li("Upload ", tags$b("experiment_annotation.tsv"), "file.",
                                            "Check ", tags$a(href="https://github.com/MonashProteomics/FragPipe-Analyst/tree/main/docs", target="_blank", "here"),
                                            " for details.")
                                  )
                          ),
                          tags$li(tags$b("Optional: "),
                                  "Adjust the missing value filter, normalization, missing value imputation, p-value cut-off, the log2 fold change cut-off, FDR correction method",
                                  "in the", tags$b("Advanced Options"),
                                  '. Note that the missing value imputation method is set by default to "Perseus-like" for DDA LFQ (including site-level) and DIA, and to "No imputation" for TMT.'),
                          tags$li("Press ", tags$b("'Run' ")),
                          tags$li(tags$b("Hint: "), " Check the ", tags$b("Documentation")," tab for a detailed explanation of inputs, 
                                advanced options and outputs"),
                        ),
                        br(),
                        # HTML('<center><img src="./LFQ_analyst.svg" width="500px"></center>'),
                        width = 12,
                        solidHeader = TRUE,
                        status = "danger"
                      )
                    )
        ), # QUICKSTART INFO CLOSE
      shinyjs::hidden(
        div(id="panel_list",
            tabsetPanel(id = "tab_panels",
                        type = "tabs",
                        selected = "LFQ-Analyst",
                        tabPanel("Quantification",
                                 value = "quantification_panel",
                                 br(),
                          fluidRow(id = "top_action_row",
                              box(
                                column(6,uiOutput("downloadTable"),offset = 1),
                                column(4,uiOutput("downloadButton")), # make the button on same line
                                width = 4),
                              box(
                                column(12, uiOutput("significantBox")),  width = 4
                              ),
                              box(
                                column(5,uiOutput("downloadreport")), # offset for dist between buttons
                                column(5,uiOutput("downloadLog")),
                                #tags$br(),
                                #column(5,uiOutput('downloadPlots')),
                                width = 4),
                          ), #close first fluidrow
                          # align save button
                          tags$style(type='text/css', "#downloadButton { width:100%; margin-top: 25px;}"), 
                          tags$style(type='text/css', "#downloadreport { width:100%; margin-top: 25px; margin-bottom: 25px;}"),
                          tags$style(type='text/css', "#downloadLog { width:100%; margin-top: 25px; margin-bottom: 25px;}"),
                          #tags$style(type='text/css', "#downloadPlots { width:100%; margin-top: 25px;}"),
                          tags$br(), # Blank lines
                          
                          ## Data table and result plots box
                          fluidRow(id="results_tab",
                              tags$style(type="text/css",
                                         ".datatables.html-widget.html-widget-static-bound {
                                            height: auto !important;
                                            width: 90vw !important;
                                          }
                              .dataTables_scrollBody {
                                height: unset !important;
                                max-height: none !important;
                              }
                              #contents .dataTables_wrapper.no-footer .dataTables_scroll .dataTables_scrollBody {
                                transform:rotateX(180deg);
                              }
                              #contents .dataTables_wrapper.no-footer .dataTables_scroll .dataTables_scrollBody table{
                                transform:rotateX(180deg);
                              }
                              #volcano_dropdown_row .col-sm-6 .box{
                                margin: 0;
                              }
                              #volcano_comparison {
                                padding: 0;
                              }
                              #volcano_font_size {
                                padding: 0;
                              }
                              #volcano_checkbox_row .col-sm-6 .box{
                                margin: 0;
                              }
                              .volcano_option {
                                padding: 0;
                              }
                              #volcano_help {
                                padding: 0;
                              }
                              #volcano_help p{
                                margin: 0;
                              }
                                         "),
                              box(
                                title = "Results Table",
                                shinycssloaders::withSpinner(DTOutput("contents"),
                                                             color = "#3c8dbc"),
                                #  actionButton("clear", "Deselect Rows"),
                                actionButton("original", "Refresh Table"),
                                width = 6,
                                status = "success",
                                #color=""
                                solidHeader = TRUE
                              ),
                              # column(
                              box(
                                width = 6,
                                collapsible = F,
                                #status="primary",
                                #solidHeader=TRUE,
                                tabBox(
                                  title = "Result Plots",
                                  width = 12,
                                  tabPanel(title = "Volcano plot",
                                           fluidRow(
                                             id="volcano_dropdown_row",
                                             box(id="volcano_comparison", uiOutput("volcano_cntrst"), width = 6),
                                             box(id="volcano_font_size", numericInput("fontsize",
                                                              "Font size",
                                                              min = 0, max = 8, value = 4), width = 6)),
                                           fluidRow(
                                             id="volcano_checkbox_row",
                                             box(class="volcano_option",
                                                 checkboxInput("check_names",
                                                               "Display names",
                                                               value = T),
                                                 checkboxInput("p_adj",
                                                               "Adjusted p values",
                                                               value = T), width = 6),
                                             box(class="volcano_option",
                                                 checkboxInput("show_gene",
                                                               "Show gene names",
                                                               value = T),
                                                 checkboxInput("disable_peptides",
                                                               "Don't color peptides from the same protein",
                                                               value = F), width = 6),
                                             box(
                                               id="volcano_help",
                                               tags$p("Select features from Results Table to highlight them on the plot"),
                                                 #  OR drag the mouse on plot to show expression of features in Table
                                                 width = 12)
                                             ),
                                           fluidRow(
                                             shinycssloaders::withSpinner(
                                               plotOutput("volcano",
                                                          height = 600,
                                                          brush = "protein_brush" # click = "protein_click"
                                                        ), color = "#3c8dbc"),
                                             downloadButton('downloadVolcano', 'Save Highlighted Plot'),
                                             actionButton("resetPlot", "Clear Selection")
                                           )),
                                  tabPanel(title= "Heatmap",
                                           fluidRow(
                                             box(checkboxInput("show_row_names",
                                                               "Show rownames",
                                                               value = F),
                                                 width = 6
                                             )
                                           ),
                                           fluidRow(
                                             shinycssloaders::withSpinner(plotOutput("heatmap", height = 600), color = "#3c8dbc")
                                           ),
                                           fluidRow(
                                             # box(numericInput("cluster_number",
                                             #                  "Cluster to download",
                                             #                  min=1, max=6, value = 3), width = 6),
                                             box(
                                               # downloadButton('downloadCluster',"Save Cluster"),
                                                downloadButton('download_hm_svg', "Save svg"), width = 5),
                                             box(downloadButton('download_heatmap_matrix', "Save clustered matrix"), width = 5)
                                           )
                                           # align save button
                                           # tags$style(type='text/css', "#downloadCluster {margin-top: 25px;}"),
                                           # tags$style(type='text/css', "#download_hm_svg {margin-top: 25px;}")
                                  ),
                                  tabPanel(title = "Feature Plot",
                                           fluidRow(
                                             box(radioButtons("type",
                                                              "Plot type",
                                                              choices = c("Box Plot"= "boxplot",
                                                                          "Violin Plot"="violin"),
                                                              selected = "boxplot", 
                                                              inline = TRUE),
                                                 width = 4
                                             ),
                                             box(checkboxInput("check_impute",
                                                               "Show imputed values",
                                                               value = F),
                                                 width = 4
                                             ),
                                             box(checkboxInput("show_gene_feature",
                                                           "Show gene names",
                                                           value = T),
                                                 width = 4)
                                           ),
                                           fluidRow(
                                             box(
                                                 tags$p("Select one or more rows from Results Table to plot individual 
                                                    protein intesities across conditions and replicates"),
                                                 width = 12
                                             )
                                           ),
                                           fluidRow(
                                             shinycssloaders::withSpinner(plotlyOutput("feature_plot"), color = "#3c8dbc")
                                             # downloadButton('downloadProtein', 'Download Plot')
                                             )
                                           ),
                                  tabPanel(title = "Dual Comparison",
                                           fluidRow(
                                             box(uiOutput("dual_cntrst_1"), width = 5),
                                             box(uiOutput("dual_cntrst_2"), width = 5),
                                             box(
                                               shinyWidgets::dropdownButton(
                                                 circle = TRUE, status = "default", right = TRUE,
                                                 icon = icon("gear"), width = "300px",
                                                 numericInput("dual_alpha",
                                                              "p-value cutoff",
                                                              min = 0, max = 1, value = 0.05),
                                                 numericInput("dual_lfc",
                                                              "Log2 fold change cutoff",
                                                              min = 0, max = 10, value = 1),
                                                 checkboxInput("dual_p_adj",
                                                               "Use adjusted p-values",
                                                               value = TRUE),
                                                 tooltip = tooltipOptions(placement = "left",
                                                                          title = "customize settings")
                                               ),
                                               width = 2
                                             )
                                           ),
                                           fluidRow(
                                             box(
                                               tags$p("Points colored red are significant in both, orange in comparison 1 only,
                                                      blue in comparison 2 only, and grey in neither."),
                                               width = 12
                                             )
                                           ),
                                           fluidRow(
                                             shinycssloaders::withSpinner(
                                               plotOutput("dual_comparison_plot", height = 500),
                                               color = "#3c8dbc")
                                           ),
                                           fluidRow(
                                             column(6, downloadButton("download_dual_comparison",
                                                            "Download results table")),
                                             column(6, downloadButton("download_dual_comparison_plot",
                                                            "Download scatter plot"))
                                           )
                                           )
                              ) # tabBox end
                            ) # box or column end
         ), # result fluidRow close
        
        ## QC Box
        fluidRow(
          id="qc_tab",
          box(width = 6,
              tabBox(title = "QC Plots", width = 12, id="qc_tabBox", height=800,
                     tabPanel(title = "PCA Plot",
                              fluidRow(
                                column(6, checkboxInput("pca_imputed",
                                                "Show imputed version",
                                                value = F)),
                                column(6, checkboxInput("pca_scale",
                                                        "Show scaled version",
                                                        value = T))
                              ),
                              fluidRow(shinycssloaders::withSpinner(plotlyOutput("pca_plot", height = 600), color = "#3c8dbc")),
                              conditionalPanel(
                                condition = "input.exp == 'TMT'",
                                fluidRow(column(12, radioButtons("pca_color_by", "Color by:",
                                                                 choices = c("Condition" = "condition", "Plex" = "plex"),
                                                                 selected = "condition", inline = TRUE)))
                              )
                              ),
                     tabPanel(title="Sample Correlation",
                              fluidRow(box(checkboxInput("cor_imputed",
                                                         "Show imputed version",
                                                         value = F),
                                           width = 6
                              )),
                              fluidRow(shinycssloaders::withSpinner(plotOutput("sample_corr", height = 600), color = "#3c8dbc")),
                              fluidRow(downloadButton('download_corr_svg', "Save svg"))
                              ),
                     tabPanel(title= "Sample CVs",
                              fluidRow(
                                box(checkboxInput("cvs_full_range",
                                                  "Show full range",
                                                  value = F),
                                    width = 6
                                )
                              ),
                              fluidRow(
                                shinycssloaders::withSpinner(plotOutput("sample_cvs", height = 600), color = "#3c8dbc")
                              ),
                              fluidRow(
                                downloadButton('download_cvs_svg', "Save svg")
                              )),
                     tabPanel(title = "Feature Numbers",
                              shinycssloaders::withSpinner(plotOutput("numbers", height = 600), color = "#3c8dbc"),
                              downloadButton('download_num_svg', "Save svg")),
                     tabPanel(title = "Sample coverage", value="sample_coverage_tab",
                              shinycssloaders::withSpinner(plotOutput("coverage", height = 600), color = "#3c8dbc"),
                              downloadButton('download_cov_svg', "Save svg")),
                     tabPanel(title = "Missing values - Heatmap", value="missingval_heatmap_tab",
                              shinycssloaders::withSpinner(plotOutput("missval", height = 600), color = "#3c8dbc"),
                              downloadButton('download_missval_svg', "Save svg")
                              ),
                     tabPanel(title = "Density plot", value="density_tab",
                              shinycssloaders::withSpinner(plotOutput("density", height = 600), color = "#3c8dbc"),
                              downloadButton('download_density_svg', "Save svg")
                              )
                     # ,
                     # tabPanel(title = "p-value Histogram",
                     #          plotOutput("p_hist", height = 600)
                     # )
              ) # Tab box close
          ),
          box(
            width=6,
              tabBox(title = "Enrichment", width = 12, height=800,
                     tabPanel(title= "Pathway enrichment",
                              fluidRow(
                                column(4,uiOutput("contrast_1")),
                                column(4, selectInput("pathway_database", "Pathway database:",
                                                      c("Hallmark"="Hallmark",
                                                        "KEGG"="KEGG",
                                                        "Reactome"="Reactome",
                                                        "WikiPathways"="WikiPathways",
                                                        "KEGG (Mouse)"="KEGG (Mouse)",
                                                        "WikiPathways (Mouse)"="WikiPathways (Mouse)"))),
                                column(3, radioButtons("pathway_direction",
                                                       "Direction",
                                                       choices = c("Up"="UP", "Down"="DOWN"),
                                                       inline = T,
                                                       selected = "UP")),
                                column(1, shinyWidgets::dropdownButton(
                                  circle = TRUE, status = "default", right = T,
                                  icon = icon("gear"), width = "300px",
                                  numericInput("p_path",
                                               "DE p-value cutoff",
                                               min = 0, max = 1, value = 0.05),
                                  numericInput("lfc_path",
                                               "DE log2 fold change cutoff",
                                               min = 0, max = 10, value = 1),
                                  checkboxInput("path_adjust_DE",
                                                "Apply adjusted p-values to select DE results",
                                                value = T),
                                  checkboxInput("path_adjust",
                                                "Show adjusted p-values from enrichment",
                                                value = F),
                                  checkboxInput("pathway_whole_proteome",
                                                "Whole proteome as background",
                                                value = T),
                                  tooltip = tooltipOptions(placement="left",
                                                           title = "customize settings"))
                                )
                              ),
                              fluidRow(
                                column(4, actionButton("pathway_analysis", "Run Enrichment")),
                                column(6, tags$p("Note: Currently, only human (default) and mouse data are supported."))
                              ),
                              fluidRow(box(width = 12, uiOutput("spinner_pa"), height = 500)),
                              fluidRow(column(12, downloadButton('downloadPA', 'Download Table')))
                     ),
                     tabPanel(title="Gene Ontology",
                              fluidRow(
                                column(4, uiOutput("contrast")),
                                column(4, selectInput("go_database", "GO database:",
                                                      c("Molecular Function"="MF",
                                                        "Cellular Component"="CC",
                                                        "Biological Process"="BP"))),
                                column(3, radioButtons("go_direction",
                                                       "Direction",
                                                       choices = c("Up"="UP", "Down"="DOWN"),
                                                       inline=T,
                                                       selected = "UP")),
                                column(1, shinyWidgets::dropdownButton(
                                  circle = TRUE, status = "default", right = T,
                                  icon = icon("gear"), width = "300px",
                                  numericInput("p_go",
                                               "DE p-value cutoff",
                                               min = 0, max = 1, value = 0.05),
                                  numericInput("lfc_go",
                                               "DE log2 fold change cutoff",
                                               min = 0, max = 10, value = 1),
                                  checkboxInput("go_adjust_DE",
                                                "Apply adjusted p-values to select DE results",
                                                value = T),
                                  checkboxInput("go_adjust",
                                                "Show adjusted p-values from enrichment",
                                                value = F),
                                  checkboxInput("go_whole_proteome",
                                                "Whole proteome as background",
                                                value = T),
                                  tooltip = tooltipOptions(placement="left",
                                                           title = "customize settings")
                                ))
                                ),
                              fluidRow(
                                column(4, actionButton("go_analysis", "Run Enrichment")),
                                column(6, tags$p("Note: Currently, only human data is supported"))
                              ),
                              fluidRow(box(width = 12, uiOutput("spinner_go"), height = 500)),
                              fluidRow(column(12, downloadButton('downloadGO', 'Download Table')))
                              )
                     ) # Tab box close
            ) # box end
          ) # fluidrow qc close
        ),# lfq-analyst panel close
        tabPanel('Absence/Presence',
                 value = "occ_panel",
                 br(),
                 fluidRow(
                   tags$style(
                     ".box {
                                 border-top: none;
                                 box-shadow: 0 0px 0px rgb(0 0 0 / 10%);
                                 }"
                   ),
                   column(3,
                          box(width =NULL,
                              title = "Filter Options",
                              tags$p("Filtering your identification result based on predeefined filter conditions,
                                                    and/or changing the sliders of each condition below"),
                              br(),
                              div(id = "venn_filter",
                                  tags$h4("Subset Results Table"),
                                  shinyWidgets::prettyCheckboxGroup("filtered_condition_fragpipe",
                                                                    "Filters",
                                                                    choices = c('Proteins with more than two peptides'),
                                                                    shape = "round",
                                                                    selected = NULL)
                                  ),
                              tags$hr(),
                              tags$h4("Number of samples present"),
                              tags$style(type = "text/css", ".irs-grid-pol.small {height: 0px;}"), # hide minor ticks of a sliderInput
                              uiOutput('sidebar'),
                              status = "success",
                              solidHeader = TRUE)
                   ), # slider bar column closed
                   column(9,
                          box(width = NULL,
                              collapsible = T,
                              title = "Filtered Results Table",
                              shinycssloaders::withSpinner(DT::dataTableOutput("contents_occ"), color = "#3c8dbc"),
                              downloadButton('download_attendance', 'Download Table'),
                              status = "success",
                              solidHeader = TRUE),
                          
                          tabBox(
                            width = NULL,
                            height = 640,
                            tabPanel(
                              title = "Venn Plot",
                              tags$p('Select conditions/groups to generate the Venn plot. By default, more than three conditions/groups generates a 3D Venn plot,
                                            set Condition 3 as "NONE" to generate a 2D Venn plot'),
                              column(12,
                                     box(width = 4,id = "con_1",uiOutput("condition_1")),
                                     box(width = 4,id = "con_2", uiOutput("condition_2")),
                                     box(width = 4,id = "con_3", uiOutput("condition_3"))),
                              column(12,
                                     shinycssloaders::withSpinner(plotOutput("venn_plot"), color = "#3c8dbc")),
                              downloadButton('download_venn_svg', "Save svg")
                            ),
                            tabPanel(
                              title = "UpSet Plot",
                              shinycssloaders::withSpinner(plotOutput("upset_plot",width = "100%", height = 540), 
                                                           color = "#bec8da"),
                              downloadButton('download_upset_svg', "Save svg")
                            ),
                            tabPanel(
                              title = "Jaccard Similarity",
                              shinycssloaders::withSpinner(plotOutput("Jaccard",width = "100%", height = 540),
                                                           color = "#bec8da")
                              )
                          )
                          # box(width = NULL,
                          #     title = "Venn Plot",
                          #     tags$p('Select conditions/groups to generate the Venn plot. By default, more than three conditions/groups generates a 3D Venn plot,
                          #                   set Condition 3 as "NONE" to generate a 2D Venn plot'),
                          #     column(12,
                          #            box(width = 4,id = "con_1",uiOutput("condition_1")),
                          #            box(width = 4,id = "con_2", uiOutput("condition_2")),
                          #            box(width = 4,id = "con_3", uiOutput("condition_3"))),
                          #     column(12,
                          #            shinycssloaders::withSpinner(plotOutput("venn_plot"), color = "#3c8dbc")),
                          #     column(12, downloadButton('download_venn_svg', "Save svg")),
                          #     status = "success",
                          #     solidHeader = TRUE)
                   ) # Venn plot column closed
                 ) # fuildRow closed
              )  # occurrence panel closed
            ,
            # ============================================================
            ## KNOWLEDGE BASED ANALYSIS panel
            # ============================================================
            tabPanel("Knowledge Based Analysis",
                     value = "kb_panel",
                     br(),

              # --- Row 1: Volcano + Gene Set Explorer ---
              fluidRow(
                box(title = "Volcano Plot", width = 6,
                  # Volcano controls
                  fluidRow(
                    column(6, uiOutput("kb_contrast_selector")),
                    column(3, numericInput("kb_fontsize", "Font size",
                                          min = 0, max = 8, value = 4)),
                    column(3,
                      shinyWidgets::dropdownButton(
                        circle = TRUE, status = "default", right = TRUE,
                        icon   = icon("gear"), width = "260px",
                        numericInput("kb_lfc",   "LFC cutoff",
                                     min = 0, max = 10, value = 1, step = 0.5),
                        numericInput("kb_alpha", "p-value cutoff",
                                     min = 0, max = 1,  value = 0.05, step = 0.01),
                        tooltip = tooltipOptions(placement = "left",
                                                 title = "DE cutoff settings")
                      )
                    )
                  ),
                  fluidRow(
                    column(4, checkboxInput("kb_check_names", "Display names",     value = TRUE)),
                    column(4, checkboxInput("kb_p_adj",       "Adjusted p values", value = TRUE)),
                    column(4, checkboxInput("kb_show_gene",   "Show gene names",   value = TRUE))
                  ),
                  shinycssloaders::withSpinner(
                    plotOutput("kb_volcano", height = 430,
                               brush = brushOpts(id = "kb_protein_brush", resetOnNew = TRUE)),
                    color = "#3c8dbc"
                  ),
                  downloadButton("kb_downloadVolcano", "Save Plot"),
                  actionButton("kb_resetPlot", "Clear Selection")
                ),

                # === Gene Set Explorer ===
                box(title = "Gene Set Explorer", width = 6,
                  tabsetPanel(id = "kb_gs_tabset",
                    # ---- Gene-level ORA tab ----
                    tabPanel("Gene-level ORA",
                      fluidRow(
                        column(5, uiOutput("kb_gs_database_ui")),
                        column(4, checkboxGroupInput("kb_gs_direction", "Direction",
                                               choices = c("Up" = "UP", "Down" = "DOWN"),
                                               inline = TRUE, selected = c("UP", "DOWN"))),
                        column(3, shinyWidgets::dropdownButton(
                          circle = TRUE, status = "default", right = TRUE,
                          icon = icon("gear"), width = "300px",
                          numericInput("kb_gs_p_cutoff", "DE p-value cutoff",
                                       min = 0, max = 1, value = 0.05),
                          numericInput("kb_gs_lfc_cutoff", "DE log2 fold change cutoff",
                                       min = 0, max = 10, value = 1),
                          checkboxInput("kb_gs_adjust_de",
                                        "Apply adjusted p-values to select DE results",
                                        value = TRUE),
                          tooltip = tooltipOptions(placement = "left",
                                                   title = "DE cutoff settings")
                        ))
                      ),
                      fluidRow(
                        column(3, actionButton("kb_gs_run_ora", "Run ORA",
                                               icon = icon("play")))
                      ),
                      uiOutput("kb_gs_color_legend"),
                      tags$div(style = "overflow-x: auto;",
                        DT::dataTableOutput("kb_gs_table")
                      ),
                      br(),
                      downloadButton("kb_dl_ora_table", "Download Table (.csv)")
                    ),
                    # ---- PTM-SEA tab ----
                    tabPanel("PTM-SEA",
                      conditionalPanel(
                        condition = "input.exp == 'TMT-site' || input.exp == 'DIA-site'",
                        fluidRow(
                          column(4,
                            selectInput("kb_ptm_subsets", "Signatures (PTMsigDB v2.0):",
                                        choices = c("Perturbation" = "PERT",
                                                    "Pathway"      = "PATH",
                                                    "Disease"      = "DISEASE",
                                                    "Kinase"       = "KINASE"),
                                        selected = c("PERT", "PATH", "DISEASE", "KINASE"),
                                        multiple = TRUE)
                          ),
                          column(2,
                            selectInput("kb_ptm_species", "Species:",
                                        choices = c("Human" = "human",
                                                    "Mouse" = "mouse",
                                                    "Rat"   = "rat"),
                                        selected = "human")
                          ),
                          column(3,
                            selectInput("kb_ptm_mod_type", "Modification:",
                                        choices = c("Phosphorylation" = "p",
                                                    "Acetylation"     = "ac",
                                                    "Ubiquitination"  = "ub",
                                                    "Methylation"     = "me",
                                                    "Sumoylation"     = "sm"),
                                        selected = "p")
                          ),
                          column(3, shinyWidgets::dropdownButton(
                            circle = TRUE, status = "default", right = TRUE,
                            icon = icon("gear"), width = "300px",
                            numericInput("kb_ptm_nperm", "Permutations",
                                         min = 1000, max = 100000, value = 1000, step = 1000),
                            numericInput("kb_ptm_min_size", "Min set size",
                                         min = 1, max = 50, value = 5),
                            tooltip = tooltipOptions(placement = "left",
                                                     title = "PTM-SEA settings")
                          ))
                        ),
                        fluidRow(
                          column(3,
                            actionButton("kb_ptm_run_sea", "Run PTM-SEA",
                                         icon = icon("play")),
                            uiOutput("kb_ptm_status", inline = TRUE)
                          )
                        ),
                        uiOutput("kb_ptm_color_legend"),
                        tags$div(style = "overflow-x: auto;",
                          DT::dataTableOutput("kb_ptm_table")
                        ),
                        br(),
                        downloadButton("kb_dl_ptm_table", "Download Table (.csv)")
                      ),
                      conditionalPanel(
                        condition = "input.exp != 'TMT-site' && input.exp != 'DIA-site'",
                        tags$div(style = "text-align:center; padding:40px 20px; color:#888;",
                          icon("info-circle", style = "font-size:24px;"),
                          tags$p(style = "margin-top:10px;",
                            "PTM-SEA requires site-level data.",
                            tags$br(),
                            "Select TMT (site) or DIA (site) as the data type.")
                        )
                      )
                    ),
                    # ---- Kinase Activity tab ----
                    tabPanel("Kinase Activity",
                      conditionalPanel(
                        condition = "input.exp == 'TMT-site' || input.exp == 'DIA-site'",
                        fluidRow(
                          column(4,
                            tags$p(style = "margin-top:8px;",
                              tags$strong("Database:"),
                              " Curated KS library (414 kinases, human)",
                              tags$br(),
                              tags$span(style = "font-size:11px; color:#888;",
                                "Müller-Dott et al., Nat Commun 2025"))
                          ),
                          column(3,
                            numericInput("kb_ka_min_targets", "Min substrates",
                                         min = 1, max = 50, value = 3)
                          ),
                          column(3,
                            actionButton("kb_ka_run", "Run Kinase Activity",
                                         icon = icon("play"))
                          )
                        ),
                        tags$div(style = "overflow-x: auto;",
                          DT::dataTableOutput("kb_ka_table")
                        ),
                        br(),
                        downloadButton("kb_dl_ka_table", "Download Table (.csv)")
                      ),
                      conditionalPanel(
                        condition = "input.exp != 'TMT-site' && input.exp != 'DIA-site'",
                        tags$div(style = "text-align:center; padding:40px 20px; color:#888;",
                          icon("info-circle", style = "font-size:24px;"),
                          tags$p(style = "margin-top:10px;",
                            "Kinase Activity inference requires site-level data.",
                            tags$br(),
                            "Select TMT (site) or DIA (site) as the data type.")
                        )
                      )
                    )
                  )
                )
              ),

              # --- Row 2: ORA Pathway Heatmap ---
              fluidRow(
                box(title = "ORA Pathway Heatmap", width = 12,
                  fluidRow(
                    column(6, uiOutput("kb_ora_database_ui")),
                    column(6, shinyWidgets::dropdownButton(
                      circle = TRUE, status = "default", right = TRUE,
                      icon = icon("gear"), width = "320px",
                      selectInput("kb_ora_value_type", "Heatmap cell value:",
                                  choices = c(
                                    "log2 Odds Ratio"  = "log2OR",
                                    "p-value (-log10)" = "pvalue",
                                    "Size (hit count)" = "size"
                                  ),
                                  selected = "log2OR"),
                      numericInput("kb_ora_alpha", "p-value cutoff",
                                   min = 0, max = 1, value = 0.05, step = 0.01),
                      tags$small(style = "color:#888;",
                        "Only show terms significant in at least one contrast"),
                      checkboxInput("kb_ora_use_adjp",
                                    "Use adjusted p-value for cutoff",
                                    value = TRUE),
                      checkboxInput("kb_ora_ctrl_only",
                                    "Only include control-related comparisons",
                                    value = TRUE),
                      uiOutput("kb_ora_control_ui"),
                      tooltip = tooltipOptions(placement = "left",
                                               title = "Heatmap settings")
                    ))
                  ),
                  uiOutput("kb_ora_status_ui"),
                  uiOutput("kb_ora_heatmap_ui"),
                  downloadButton("kb_dl_ora_heatmap", "Save Plot (.pdf)")
                )
              ),

              # --- Row 3: Network Analysis ---
              fluidRow(
                box(title = "Network Analysis", width = 6,
                  tabsetPanel(id = "kb_net_tabset",

                    # ---- Single-bait PPI Network tab ----
                    tabPanel("PPI Network",
                      br(),
                      fluidRow(
                        column(6,
                          p("Uses the comparison selected in the volcano plot above.",
                            style = "color:#777; font-size:12px; margin-bottom:0;")
                        ),
                        column(3, checkboxInput("kb_ppi_bait_only",
                                                "Bait-connected only", value = FALSE)),
                        column(3,
                          actionButton("kb_run_ppi", "Fetch PPI",
                                       class = "btn-info btn-block")
                        )
                      ),
                      fluidRow(
                        column(12,
                          tags$details(
                            tags$summary(style = "cursor:pointer; color:#3c8dbc; font-size:12px;",
                                         icon("sliders"), " Advanced settings"),
                            fluidRow(
                              column(2, selectInput("kb_ppi_species", "Species:",
                                                    choices = c("Human" = "9606", "Mouse" = "10090"),
                                                    selected = "9606")),
                              column(2, numericInput("kb_ppi_score", "STRING score",
                                                     min = 0, max = 1, value = 0.4, step = 0.05)),
                              column(2, numericInput("kb_ppi_lfc", "LFC cutoff",
                                                     min = 0, max = 10, value = 1, step = 0.5)),
                              column(2, numericInput("kb_ppi_alpha", "p cutoff",
                                                     min = 0, max = 1, value = 0.05, step = 0.01)),
                              column(4, checkboxInput("kb_ppi_use_adjp", "Use adj. p-value", value = TRUE))
                            )
                          )
                        )
                      ),
                      uiOutput("kb_ppi_ui"),
                      uiOutput("kb_ppi_legend_ui"),
                      br(),
                      downloadButton("kb_dl_ppi_net", "Export Network (.html)")
                    ),

                    # ---- Multi-bait PPI comparison tab ----
                    tabPanel("Multi-bait",
                      br(),
                      fluidRow(
                        column(7, uiOutput("kb_multi_contrasts_ui")),
                        column(3, checkboxInput("kb_multi_bait_only",
                                                "Bait-connected only", value = FALSE)),
                        column(2,
                          actionButton("kb_run_multi_ppi", "Fetch PPI",
                                       class = "btn-info btn-block")
                        )
                      ),
                      fluidRow(
                        column(12,
                          tags$details(
                            tags$summary(style = "cursor:pointer; color:#3c8dbc; font-size:12px;",
                                         icon("sliders"), " Advanced settings"),
                            fluidRow(
                              column(2, selectInput("kb_multi_species", "Species:",
                                                    choices = c("Human" = "9606", "Mouse" = "10090"),
                                                    selected = "9606")),
                              column(2, numericInput("kb_multi_score", "STRING score",
                                                     min = 0, max = 1, value = 0.4, step = 0.05)),
                              column(2, numericInput("kb_multi_lfc", "LFC cutoff",
                                                     min = 0, max = 10, value = 1, step = 0.5)),
                              column(2, numericInput("kb_multi_alpha", "p cutoff",
                                                     min = 0, max = 1, value = 0.05, step = 0.01)),
                              column(4, checkboxInput("kb_multi_use_adjp", "Use adj. p-value", value = TRUE))
                            )
                          )
                        )
                      ),
                      uiOutput("kb_multi_ppi_ui"),
                      uiOutput("kb_multi_legend_ui"),
                      br(),
                      downloadButton("kb_dl_multi_ppi_net", "Export Network (.html)")
                    ),

                    # ---- Kinase-Substrate Network tab ----
                    tabPanel("Kinase-Substrate",
                      br(),
                      p("Builds a kinase-substrate network using PTM-SEA or Kinase Activity results. ",
                        "Run the chosen analysis in the Gene Set Explorer first.",
                        style = "color:#777; font-size:12px;"),
                      fluidRow(
                        column(9,
                          fluidRow(
                            column(4,
                              selectInput("kb_ks_source", "Data source:",
                                          choices = c("PTM-SEA" = "ptmsea",
                                                      "Kinase Activity (Z-score)" = "zscore"),
                                          selected = "ptmsea")
                            )
                          ),
                          tags$details(open = "open",
                            tags$summary(style = "cursor:pointer; color:#3c8dbc; font-size:12px;",
                                         icon("sliders"), " Kinase settings"),
                            fluidRow(
                              column(3, numericInput("kb_ks_nes_cutoff", "Score cutoff (|NES|/|Z|)",
                                                     min = 0, max = 10, value = 5, step = 0.5)),
                              column(3, numericInput("kb_ks_p_cutoff", "Kinase p cutoff",
                                                     min = 0, max = 1, value = 0.05, step = 0.01)),
                              column(3, checkboxInput("kb_ks_use_adjp", "Kinase: adj. p", value = TRUE)),
                              column(3, checkboxInput("kb_ks_hide_empty", "Hide kinase w/o substrate", value = TRUE))
                            )
                          ),
                          tags$details(open = "open",
                            tags$summary(style = "cursor:pointer; color:#3c8dbc; font-size:12px;",
                                         icon("sliders"), " Substrate settings"),
                            fluidRow(
                              column(3, numericInput("kb_ks_site_lfc", "Site |LFC| cutoff",
                                                     min = 0, max = 10, value = 1, step = 0.5)),
                              column(3, numericInput("kb_ks_site_p", "Site p cutoff",
                                                     min = 0, max = 1, value = 0.05, step = 0.05)),
                              column(3, checkboxInput("kb_ks_site_use_adjp", "Substrate: adj. p", value = TRUE))
                            )
                          )
                        ),
                        column(3,
                          actionButton("kb_run_ks_net", "Build Network",
                                       class = "btn-info btn-block")
                        )
                      ),
                      uiOutput("kb_ks_net_ui"),
                      uiOutput("kb_ks_legend_ui"),
                      br(),
                      downloadButton("kb_dl_ks_net", "Export Network (.html)")
                    )

                  ) # tabsetPanel close
                )
              )
            ) # kb_panel close

            ) # panel_list close
          ) # div close
      #bookmarkButton()
        )), #analysis tab close

      tabItem(tabName = "info",
              fluidRow( 
               box(
                   title = "Documentation",
                   h3("Need help?"),
                   tags$ul(
                     tags$li("Read our documentation and tutorial ", a(href = 'https://fragpipe-analyst-doc.nesvilab.org/', target='_blank', tags$b('here')), "."), 
                     tags$li("Report issues and ask questions ", a(href = 'https://github.com/Nesvilab/FragPipe-Analyst-doc', target='_blank', tags$b('here')), "."), 
                     tags$li("FragPipe-Analyst is open-source! You are more than welcome to ",a(href = 'https://github.com/MonashProteomics/FragPipe-Analyst', target='_blank', tags$b('contribute')), "."),
                     tags$li('Learn more about our FragPipe', a(href = 'https://fragpipe.nesvilab.org/', target='_blank', tags$b('here')), "."),
                     tags$li("The user manual of original LFQ-Analyst can be accessed",
                             a(href = 'https://bioinformatics.erc.monash.edu/apps/LFQ-Analyst/LFQ-Analyst_manual.pdf', target='_blank', tags$b("here")), ".")
                   ),

                   h4("Contact Us"),
                   p("For any feedback or question regarding FragPipe-Analyst, please contact the 
                     Proteomics & Integrative Bioinformatics Lab (P.I. Alexey Nesvizhskii; University of Michigan):"),
                   tags$ul(
                     tags$li("Yi Hsiao: ", a(href="mailto: yihsiao@umich.edu", target='_blank', "yihsiao@umich.edu")),
                     tags$li("Professor Alexey Nesvizhskii: ", a(href="mailto: nesvi@med.umich.edu", target='_blank', "nesvi@med.umich.edu"))),
                   h4("News and Updates"),
                   tags$ul(
                     tags$li("03-11-2024: ", a(href = 'https://www.biorxiv.org/content/10.1101/2024.03.05.583643v1', target='_blank', tags$b("Preprint of FragPipe-Analyst")), " is available in bioRxiv."),
                     tags$li("12-02-2022: FragPipe-Analyst is first released for beta testing."),
                     tags$li("07-13-2022: FragPipe-Analyst is first created.")
                    ),
                   width = 12,
                   solidHeader = TRUE,
                   status = "primary"
                )
              )
          )# info tab close
     #     , tabItem(tabName = "demo",
     #        div(id="downloadbox_dm",
     #                      fluidRow(
     #                        box(
     #                          column(6,uiOutput("downloadTable_dm"),offset = 1), 
     #                          column(4,uiOutput("downloadButton_dm")), # make the button on same line
     #                          width = 4),
     #                        
     #                        infoBoxOutput("significantBox_dm",width = 4),
     #                        box(
     #                          column(5,uiOutput("downloadreport_dm")), # offset for dist between buttons
     #                          #tags$br(),
     #                         # column(5,uiOutput('downloadPlots_dm')),
     #                          width = 4
     #                        )
     #                      )), #close div and first row 
     #  
     #  # align save button
     #  tags$style(type='text/css', "#downloadButton_dm { width:100%; margin-top: 25px;}"), 
     #  tags$style(type='text/css', "#downloadreport_dm { width:100%; margin-top: 25px; margin-bottom: 25px;}"),
     # # tags$style(type='text/css', "#downloadPlots_dm { width:100%; margin-top: 25px;}"),
     #  
     #  tags$br(), # Blank lines
     #  tags$br(),
     #  
     #  ## Data table and result plots box
     #  fluidRow(
     #    div(id="results_tab_dm",
     #                        box(
     #                          title = "LFQ Results Table",
     #                          DT::dataTableOutput("contents_dm"),
     #                          #  actionButton("clear", "Deselect Rows"),
     #                          actionButton("original_dm", "Refresh Table"),
     #                          width = 6,
     #                          status = "success",
     #                          #color=""
     #                          solidHeader = TRUE
     #                        ),
     #                        # column(
     #                        box(
     #                          width= 6,
     #                          collapsible = TRUE,
     #                          #status="primary",
     #                          #solidHeader=TRUE,
     #                          tabBox(
     #                            title = "Result Plots",
     #                            width = 12,
     #                            tabPanel(title = "Volcano plot",
     #                                     fluidRow(
     #                                       box(uiOutput("volcano_cntrst_dm"), width = 5),
     #                                       box(numericInput("fontsize_dm",
     #                                                        "Font size",
     #                                                        min = 0, max = 8, value = 4),
     #                                           width = 3),
     #                                       box(checkboxInput("check_names_dm",
     #                                                         "Display names",
     #                                                         value = FALSE),
     #                                           checkboxInput("p_adj_dm",
     #                                                         "Adjusted p values",
     #                                                         value = FALSE),
     #                                           width = 4),
     #                                       tags$p("Select protein from LFQ Results Table to highlight on the plot OR 
     #                                              drag the mouse on plot to show expression of proteins in Table")
     #                                       #Add text line
     #                                       # tags$p("OR"),
     #                                       #  tags$p("Drag the mouse on plot to show expression of proteins in Table") 
     #                                       ),
     #                                     
     #                                     fluidRow(
     #                                       plotOutput("volcano_dm", height = 600,
     #                                                  # hover = "protein_hover"),
     #                                                  #),
     #                                                  # click = "protein_click"),
     #                                                  brush = "protein_brush_dm",
     #                                                  click = "protein_click_dm"),
     #                                       downloadButton('downloadVolcano_dm', 'Save Highlighted Plot'),
     #                                       actionButton("resetPlot_dm", "Clear Selection")
     #                                       #)),
     #                                     )),
     #                            tabPanel(title= "Heatmap",
     #                                     fluidRow(
     #                                       plotOutput("heatmap_dm", height = 600)
     #                                     ),
     #                                     fluidRow(
     #                                       box(numericInput("cluster_number_dm",
     #                                                        "Cluster to download",
     #                                                        min=1, max=6, value = 1), width = 6),
     #                                       box(downloadButton('downloadCluster_dm',"Save Cluster"),width = 3)
     #                                     )
     #                            ),
     #                            tabPanel(title = "Protein Plot",
     #                                     fluidRow(
     #                                       box(radioButtons("type_dm",
     #                                                        "Plot type",
     #                                                        choices = c("Box Plot"= "boxplot",
     #                                                                    "Violin Plot"="violin", 
     #                                                                    "Interaction Plot"= "interaction",
     #                                                                    "Intensity Plot"="dot"
     #                                                        ),
     #                                                        selected = "boxplot", 
     #                                                        inline = TRUE),
     #                                           width = 12
     #                                       ),
     #                                       tags$p("Select one or more rows from LFQ Results Table to plot individual 
     #                                              protein intesities across conditions and replicates")
     #                                       ),
     #                                     fluidRow(
     #                                       plotOutput("protein_plot_dm"),
     #                                       downloadButton('downloadProtein_dm', 'Download Plot')
     #                                     )
     #                                     )
     #                            # verbatimTextOutput("protein_info"))
     #                        )
     #                        ) # box or column end
     #    )),
     #  
     #  ## QC Box
     #  fluidRow(
     #    div(id="qc_tab_dm",
     #                        column(
     #                          width=6,
     #                          tabBox(title = "QC Plots", width = 12,
     #                            tabPanel(title = "PCA Plot",
     #                                     plotOutput("pca_plot_dm"), height=600),
     #                            tabPanel(title="Sample Correlation",
     #                                     plotOutput("sample_corr_dm", height = 600)),
     #                            tabPanel(title= "Sample CVs",
     #                                     plotOutput("sample_cvs_dm", height = 600)),
     #                            conditionalPanel(condition="input.exp != 'TMT'",
     #                                             tabPanel(title = "Protein Numbers",
     #                                                      plotOutput("numbers_dm", height = 600))),
     #                            conditionalPanel(condition="input.exp != 'TMT'",
     #                                             tabPanel(title = "Sample coverage",
     #                                                      plotOutput("coverage_dm", height = 600))),
     #                            tabPanel(title = "Normalization",
     #                                     plotOutput("norm_dm", height = 600)),
     #                            # tabPanel(title = "Missing values - Quant",
     #                            #          plotOutput("detect_dm", height = 600)
     #                            # ),
     #                            tabPanel(title = "Missing values - Heatmap",
     #                                     plotOutput("missval_dm", height = 600)),
     #                            tabPanel(title = "Imputation",
     #                                     plotOutput("imputation_dm", height = 600))
     #                            #,
     #                            # tabPanel(title = "p-value Histogram",
     #                            #          plotOutput("p_hist_dm", height = 600)
     #                            # )
     #                          ) # Tab box close
     #                        ),
     #                        column(
     #                          width=6,
     #                          tabBox(title = "Enrichment", width = 12,
     #                                 tabPanel(title="Gene Ontology",
     #                                          box(uiOutput("contrast_dm"), width = 5),
     #                                        box(
     #                                          selectInput("go_database_dm", "GO database:",
     #                                                    c("Molecular Function"="GO_Molecular_Function_2017b",
     #                                                      "Cellular Component"="GO_Cellular_Component_2017b",
     #                                                      "Biological Process"="GO_Biological_Process_2017b")),
     #                                          width= 5),
     #                                       actionButton("go_analysis_dm", "Run Enrichment"),
     #                                          plotOutput("go_enrichment_dm", height=600),
     #                                          downloadButton('downloadGO_dm', 'Download Table'),
     #                                       height=600
     #                                 ),
     #                                 tabPanel(title= "Pathway enrichment",
     #                                          box(uiOutput("contrast_dm_1"), width = 5),
     #                                          box(
     #                                            selectInput("pathway_database_dm", "Pathway database:",
     #                                                        c("KEGG"="KEGG_2016",
     #                                                          "Reactome"="Reactome_2016")),
     #                                            width= 5),
     #                                          actionButton("pathway_analysis_dm", "Run Enrichment"),
     #                                          plotOutput("pathway_enrichment_dm", height=600),
     #                                          downloadButton('downloadPA_dm', 'Download Table'),
     #                                          height=600
     #                                 ) #### Tab demo closed
     #                                 
     #                          ) # Tab box close
     #    ))) # fluidrow qc close
     #  ) # Tab items close
    ),
        fluidRow(
          tags$div(
            tags$footer(
              tags$p("Proteomics & Integrative Bioinformatics Lab at the University of Michigan (P.I. Alexey Nesvizhskii) and the Monash Proteomics & Metabolomics Facility, Monash University (P.I. Ralf Schittenhelm)."),
              align = "left",
              style = "margin-left: 20px;")
              # style = "position:absolute;
              #         bottom:0;
              #         width:100%;
              #         height:50px;   /* Height of the footer */")
            ),
          shiny.info::version(position = "bottom left")
          )
      ) # Dasbboardbody close
    ) #Dashboard page close
  )#Shiny U Close
}
