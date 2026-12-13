#----------------------------------------------------------------------
# UI components for the benchmarkJunctions appStep module
#----------------------------------------------------------------------

# module ui function
benchmarkJunctionsUI <- function(id, options) {

    # initialize namespace
    ns <- NS(id)
    
    # override missing options to module defaults
    options <- setDefaultOptions(options, stepModuleInfo$benchmarkJunctions)

    # return the UI contents
    standardSequentialTabItem(

        # page header text
        options$longLabel,
        options$leaderText,

        # page header links, uncomment as needed
        id = id,
        # documentation = TRUE,
        # terminal = TRUE,
        console = serverEnv$IS_DEVELOPER,
        code = serverEnv$IS_DEVELOPER,
        settings = FALSE,

        # appStep UI elements, populate as needed
        dataSourceTableUI(
            ns("dataSource"), 
            "Data Source", 
            width = 12, 
            collapsible = TRUE
        ),
        fluidRow(
            box(
                title = NULL,
                width = 12,
                solidHeader = FALSE,
                status = "primary",
                collapsible = TRUE,
                fluidRow(
                    column(
                        width = 2,
                        selectInput(
                            ns("alnOri"), 
                            "Aln. Ori.", 
                            choices = c(
                                "any",
                                "Colinear",
                                "Inversion",
                                "Translocation"
                            ), 
                            selected = "Colinear"
                        )
                    ),
                    column(
                        width = 2,
                        selectInput(
                            ns("svType"), 
                            "SV Type", 
                            choices = c(
                                "any",
                                "DEL",
                                "DUP",
                                "INS",
                                "INV",
                                "TRANS"
                            ), 
                            selected = "any"
                        )
                    ),
                    column(
                        width = 2,
                        selectInput(
                            ns("calledBy"), 
                            "Called By", 
                            choices = c(
                                "any",
                                "all",
                                "HiFiRe3",
                                "Sniffles",
                                "CuteSV",
                                "HiFiRe3_only",
                                "Sniffles_only",
                                "CuteSV_only",
                                "HiFiRe3_missing",
                                "Sniffles_missing",
                                "CuteSV_missing"
                            ), 
                            selected = "any"
                        )
                    ),
                    column(
                        width = 1,
                        numericInput(
                            ns("minObserved"), 
                            "Min. Reads", 
                            value = 0, 
                            min = 0, 
                            step = 1
                        )
                    ),
                    column(
                        width = 1,
                        numericInput(
                            ns("minSvSize"), 
                            "Min. Size", 
                            value = 0, 
                            min = 0, 
                            step = 50
                        )
                    ),
                    column(
                        width = 2,
                        checkboxInput(
                            ns("showSimpleRepeat"), 
                            "Show Simple Repeat", 
                            value = TRUE
                        )
                    ),
                    column(
                        width = 2,
                        numericInput(
                            ns("nearbyTolerance"), 
                            "Nearby Tolerance", 
                            value = 10000, 
                            min = 0, 
                            step = 500
                        )
                    ),
                    NULL
                ),
                # fluidRow(
                #     column(
                #         width = 1,
                #         numericInput(
                #             ns("xxxx"), 
                #             "xxxx", 
                #             value = 1000, 
                #             min = 0, 
                #             step = 500
                #         )
                #     ),
                #     NULL
                # ),
                NULL
            ),
        ),
        fluidRow(
            bufferedTableUI(
                ns("aggregatedTable"),
                title = "Aggregated Junctions",
                width = 12,
                solidHeader = TRUE,
                status = "primary",
                collapsible = TRUE,
                collapsed = TRUE,
                download = TRUE,
                NULL
            ),
        ),
        fluidRow(
            bufferedTableUI(
                ns("admixedTable"),
                title = "(Nearby) Admixed Junctions",
                width = 12,
                solidHeader = TRUE,
                status = "primary",
                collapsible = TRUE,
                collapsed = TRUE,
                download = TRUE,
                NULL
            ),
            NULL
        ),
        fluidRow(
            bufferedTableUI(
                ns("hf3JxnsTable"),
                title = "HF3 Junctions in Region",
                width = 12,
                solidHeader = TRUE,
                status = "primary",
                collapsible = TRUE,
                collapsed = TRUE,
                download = TRUE,
                NULL
            ),
        ),
        fluidRow(
            bufferedTableUI(
                ns("algorithmSummaryTable"),
                title = "AlgorithmSummary",
                width = 2,
                solidHeader = TRUE,
                status = "primary",
                collapsible = TRUE,
                download = TRUE,
                NULL
            ),
            mdiInteractivePlotBoxUI(
                ns('fragSizeCorrelationPlot'), 
                "Frag Size Correlation",
                data = FALSE,
                width = 4,
                solidHeader = TRUE,
                status = "primary",
                collapsible = TRUE,
                collapsed = FALSE
            ),
            staticPlotBoxUI(
                ns('svSizeVsFragSizePlot'), 
                "SV Detection by SV Size and Frag Size",
                width = 6,
                solidHeader = TRUE,
                status = "primary",
                collapsible = TRUE,
                collapsed = FALSE
            ),
            NULL
        ),
        NULL
    )
}
