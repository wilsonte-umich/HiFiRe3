#----------------------------------------------------------------------
# server components for the benchmarkJunctions appStep module
#----------------------------------------------------------------------

#----------------------------------------------------------------------
# BEGIN MODULE SERVER
#----------------------------------------------------------------------
benchmarkJunctionsServer <- function(id, options, bookmark, locks) { 
    moduleServer(id, function(input, output, session) {    
#----------------------------------------------------------------------

#----------------------------------------------------------------------
# initialize module
#----------------------------------------------------------------------
module <- 'benchmarkJunctions'
appStepDir <- getAppStepDir(module)
options <- setDefaultOptions(options, stepModuleInfo[[module]])
# settings <- activateMdiHeaderLinks( # uncomment as needed
#     session,
#     # url = getDocumentationUrl("path/to/docs/README", domain = "xxx"), # for documentation
#     # dir = appStepDir, # for terminal emulator
#     envir = environment(), # for R console
#     baseDirs = appStepDir, # for code viewer/editor
#     settings = NULL, # file.path(app$sources$suiteGlobalDir, "settings", "jxn_filters.yml"), #id, # for step-level settings
#     size = "m"
# )
aggregatedCallsType <- "aggregatedCalls"
admixedCallsType <- "admixedCalls"
dpi <- 96

#----------------------------------------------------------------------
# load SV junctions
#----------------------------------------------------------------------
sourceId <- dataSourceTableServer("dataSource", selection = "single") 
aggregatedJxns <- reactive({
    sourceId <- req(sourceId())
    startSpinner(session, message = "loading aggregated")
    jxns <- hf3_getBenchmarkJxns(sourceId, aggregatedCallsType)
    # aggregated junctions collapse all matching algorithms to a single SV row
    # after aggregation, filtering in the pipeline applied min_n_observed, min_map, min_sv_len
    # also require here that either 1) HF3 and/or 2) BOTH of SNF and CSV called an SV
    jxns <- jxns[hf3 > 0 | (snf > 0 & csv > 0)]
    jxns
})
admixedJxns <- reactive({
    sourceId <- req(sourceId())
    startSpinner(session, message = "loading admixed")
    # admixed junctions are listed one row per algorithm and are not as aggressively filtered
    hf3_getBenchmarkJxns(sourceId, admixedCallsType)
})
hf3Jxns <- reactive({
    sourceId <- req(sourceId())
    startSpinner(session, message = "loading HF3")
    jxns <- hf3_getJunctions_all_source(sourceId)
    jxns[, ":="(
        chrom1 = hf3_getChromNames(jxns$sourceId, chrom_index1_1),
        chrom2 = hf3_getChromNames(jxns$sourceId, chrom_index1_2)
    )]
    jxns
})
aggregatedJxns_filtered <- reactive({
    jxns <- req(aggregatedJxns())
    if (input$alnOri != "any") jxns <- switch(
        input$alnOri,
        "Colinear"      = jxns[aln_ori == input$alnOri],
        "Inversion"     = jxns[aln_ori %in% c("InversionF", "InversionR")],
        "Translocation" = jxns[aln_ori %in% c("TranslocationFF", "TranslocationRR", "TranslocationFR", "TranslocationRF")],
    )
    if (input$svType   != "any") jxns <- jxns[sv_type == input$svType]
    if (input$calledBy != "any") jxns <- switch(
        input$calledBy,
        "all" = jxns[algorithms == hf3_svAlgorithms$All],
        "HiFiRe3"  = jxns[bitwAnd(algorithms, hf3_svAlgorithms$HiFiRe3)  != 0],
        "Sniffles" = jxns[bitwAnd(algorithms, hf3_svAlgorithms$Sniffles) != 0],
        "CuteSV"   = jxns[bitwAnd(algorithms, hf3_svAlgorithms$CuteSV)   != 0],
        "HiFiRe3_only"  = jxns[algorithms == hf3_svAlgorithms$HiFiRe3],
        "Sniffles_only" = jxns[algorithms == hf3_svAlgorithms$Sniffles],
        "CuteSV_only"   = jxns[algorithms == hf3_svAlgorithms$CuteSV],
        "HiFiRe3_missing"  = jxns[bitwAnd(algorithms, hf3_svAlgorithms$HiFiRe3)  == 0],
        "Sniffles_missing" = jxns[bitwAnd(algorithms, hf3_svAlgorithms$Sniffles) == 0],
        "CuteSV_missing"   = jxns[bitwAnd(algorithms, hf3_svAlgorithms$CuteSV)   == 0]
    )
    if (input$minObserved != 0)  jxns <- jxns[n_observed   >= input$minObserved]
    if (input$minSvSize   != 0)  jxns <- jxns[abs(sv_size) %between% c(input$minSvSize, 999999999 - 1)]
    if (!input$showSimpleRepeat) jxns <- jxns[is_simple_repeat == FALSE]
    jxns
})
admixedJxns_filtered <- reactive({
    aggJxnI <- req(aggregatedTable$rows_selected())
    aggJxns <- req(aggregatedJxns_filtered())
    aggJxn <- aggJxns[aggJxnI]
    jxns <- req(admixedJxns()) 
    jxns[
        jxn_id == aggJxn[, jxn_id] | 
        (
            # aln_ori == aggJxn[, aln_ori] &
            chrom_1 == aggJxn[, chrom_1] &
            chrom_2 == aggJxn[, chrom_2] &
            pos1_1 %between% c(
                aggJxn[, pos1_1 - input$nearbyTolerance], 
                aggJxn[, pos1_1 + input$nearbyTolerance]
            ) &
            pos1_2 %between% c(
                aggJxn[, pos1_2 - input$nearbyTolerance], 
                aggJxn[, pos1_2 + input$nearbyTolerance]
            )
        )
    ]  
})
hf3Jxns_filtered <- reactive({
    aggJxnI <- req(aggregatedTable$rows_selected())
    aggJxns <- req(aggregatedJxns_filtered())
    aggJxn <- aggJxns[aggJxnI]
    sourceId <- req(sourceId())
    jxns <- if (aggJxn[, sv_type == "TRANS"]){
        coord <- list(
            # chromosome = aggJxn[, paste0(chrom_1, "_hs1")],
            chromosome = aggJxn[, chrom_1],
            start = aggJxn[, pos1_1 - input$nearbyTolerance],
            end   = aggJxn[, pos1_1 + input$nearbyTolerance]
        )
        coord$width <- coord$end - coord$start + 1
        jxns_1 <- req(hf3_getJunctions(sourceId, coord))
        coord <- list(
            # chromosome = aggJxn[, paste0(chrom_2, "_hs1")],
            chromosome = aggJxn[, chrom_2],
            start = aggJxn[, pos1_2 - input$nearbyTolerance],
            end   = aggJxn[, pos1_2 + input$nearbyTolerance]
        )
        coord$width <- coord$end - coord$start + 1
        jxns_2 <- req(hf3_getJunctions(sourceId, coord))
        rbind(jxns_1, jxns_2)
    } else {
        coord <- list(
            # chromosome = aggJxn[, paste0(chrom_1, "_hs1")],
            chromosome = aggJxn[, chrom_1],
            start = aggJxn[, pos1_1 - input$nearbyTolerance],
            end   = aggJxn[, pos1_2 + input$nearbyTolerance]
        )
        coord$width <- coord$end - coord$start + 1
        req(hf3_getJunctions(sourceId, coord))
    }
    jxns[, ":="(
        chrom1 = hf3_getChromNames(sourceId, chrom_index1_1),
        chrom2 = hf3_getChromNames(sourceId, chrom_index1_2)
    )]
    jxns
})

#----------------------------------------------------------------------
# junction tables
#----------------------------------------------------------------------
commify <- function(x) format(x, big.mark = ",", scientific = FALSE)
aggregatedTableData <- reactive({
    jxns <- req(aggregatedJxns_filtered())
    x <- jxns[, .SD, .SDcols = names(hf3_benchmarkColumns_display[[aggregatedCallsType]])]
    setnames(x, hf3_benchmarkColumns_display[[aggregatedCallsType]])
    x[, ":="(
        leftPos = commify(leftPos),
        rightPos = commify(rightPos),
        # region = paste0(chrom1, "_hs1:", leftPos, "-", rightPos),
        region = paste0(chrom1, ":", leftPos, "-", rightPos),
        svSize = abs(svSize)
    )]
    stopSpinner(session)
    x[, .SD, .SDcols = hf3_benchmarkColumns_display[[aggregatedCallsType]]]
})
aggregatedTable <- bufferedTableServer(
    "aggregatedTable",
    id,
    input,
    aggregatedTableData,
    selection = 'single',
    options = list()
)
admixedTableData <- reactive({
    sourceId <- req(sourceId())
    jxns <- req(admixedJxns_filtered())
    x <- jxns[, .SD, .SDcols = names(hf3_benchmarkColumns_display[[admixedCallsType]])]
    setnames(x, hf3_benchmarkColumns_display[[admixedCallsType]])
    x[, ":="(
        leftPos = commify(leftPos),
        rightPos = commify(rightPos),
        # region = paste0(chrom1, "_hs1:", leftPos, "-", rightPos),
        region = paste0(chrom1, ":", leftPos, "-", rightPos),
        svSize = abs(svSize)
    )]
    stopSpinner(session)
    x[, .SD, .SDcols = hf3_benchmarkColumns_display[[admixedCallsType]]]
})
admixedTable <- bufferedTableServer(
    "admixedTable",
    id,
    input,
    admixedTableData,
    selection = 'multiple',
    selectionFn = function(selectedRows) NULL,
    options = list()
)
hf3JxnsTableData <- reactive({
    sourceId <- req(sourceId())
    jxns <- req(hf3Jxns_filtered())
    x <- jxns[, .(
        jxnType = hf3_junctions$getTypeLabelsFromBits(jxn_type, is_intergenomic),
        nObs = n_instances_dedup,
        svSize = sv_size,
        offset,
        chrom1,
        pos1 = ref_pos1_1,
        chrom2,
        pos2 = ref_pos1_2, 
        mapQ = max_min_mapq,
        de = min_max_divergence,
        alnFlag = aln_failure_flag,
        jxnFlag = jxn_failure_flag
    )]
    stopSpinner(session)
    x
})
hf3JxnsTable <- bufferedTableServer(
    "hf3JxnsTable",
    id,
    input,
    hf3JxnsTableData,
    selection = 'multiple',
    selectionFn = function(selectedRows) NULL,
    options = list()
)

#----------------------------------------------------------------------
# aggregated plots and tables
#----------------------------------------------------------------------
algorithmSummaryTableData <- reactive({
    jxns <- req(aggregatedJxns_filtered())
    x <- jxns[, .N, by = .(algorithms)]
    stopSpinner(session)
    x[order(hf3_svAlgorithms_order[algorithms])][, .(
        algorithms = hf3_svAlgorithms_rev[algorithms], 
        n_jxns = N
    )]
})
algorithmSummaryTable <- bufferedTableServer(
    "algorithmSummaryTable",
    id,
    input,
    algorithmSummaryTableData,
    selection = 'single',
    selectionFn = function(selectedRows) NULL,
    options = list()
)
#----------------------------------------------------------------------
fragSizeCorrelationPlot <- mdiInteractivePlotBoxServer(
    'fragSizeCorrelationPlot',
    click    = FALSE,
    brush    = FALSE,
    points   = TRUE, # set to TRUE to expose relevant plot options
    lines    = FALSE,
    legend   = FALSE,
    margins  = TRUE,
    title    = TRUE,
    data     = FALSE,
    size     = "m",
    settings = NULL,
    defaults = list(
        Plot_Frame = list(
            Width_Inches  = 4,
            Height_Inches = 4,
            Font_Size     = 9,
            Bottom_Margin = 4.1,
            Left_Margin   = 4.1,
            Top_Margin    = 1.1,
            Right_Margin  = 1.1
        )
    ),
    create   = function(...) {
        jxns <- req(aggregatedJxns_filtered())
        jxns <- jxns[frag_size_hf3 > 0 & frag_size_vcf > 0]
        plot <- fragSizeCorrelationPlot
        x <- jxns$frag_size_hf3
        y <- jxns$frag_size_vcf
        layout <- plot$initializePng(dpi = dpi) %>% plot$initializeFrame(
            xlim = c(0, max(x) * 1.05),
            ylim = c(0, max(y) * 1.05),
            # title = d$samples,
            xlab = "Fragment Size HiFiRe3",
            ylab = "Fragment Size Sniffles/CuteSV",
            yaxt = "n",
            xaxs = "i",
            yaxs = "i"
        )
        abline(a = 0, b = 1, col = "grey")
        plot$addPoints(
            x   = x,
            y   = y,
            col = "black"
        )
        plot$finishPng(layout)
    }
)
#----------------------------------------------------------------------
svSizeVsFragSizePlot_re <- function(plot, jxns, x, xlim){
    I <- jxns[, jxns$frag_size_hf3 > 0 | jxns$frag_size_vcf > 0]
    jxnsI <- jxns[I]
    use_vcf_size <- plot$settings$get("Sizes_Plot","Use_VCF_Size")
    yI <- if (use_vcf_size) {
        jxnsI$frag_size_vcf
    } else {
        ifelse(jxnsI$frag_size_hf3 == 0, jxnsI$frag_size_vcf, jxnsI$frag_size_hf3)
    }
    min_y <- plot$settings$get("Sizes_Plot","Min_Frag_Size")
    max_y <- plot$settings$get("Sizes_Plot","Max_Frag_Size")
    min_lib_size <- plot$settings$get("Sizes_Plot","Min_Selected_Size")
    if (min_y == 0) min_y <- min(yI)
    if (max_y == 0) max_y <- max(yI)
    layout <- plot$initializeFrame(
        xlim = xlim,
        ylim = c(min_y, max_y) / 1e3,
        xlab = "SV Size (log10 bp)",
        ylab = "Fragment Size (kb)",
        xaxs = "i",
        NULL
    )
    if (min_lib_size > 0) {
        abline(h = min_lib_size * 1:2 / 1e3, col = CONSTANTS$plotlyColors$grey)
    }
    list(
        jxnsI = jxnsI,
        xI = x[I],
        yI = yI / 1e3,
        max_y = max_y / 1e3
    )
}
svSizeVsFragSizePlot_sheared <- function(plot, jxns, x, xlim){
    y <- jxns$vaf
    layout <- plot$initializeFrame(
        xlim = xlim,
        ylim = c(0, 1),
        xlab = "SV Size (log10 bp)",
        ylab = "VAF",
        xaxs = "i",
        NULL
    )
    abline(h = c(0, 0.5, 1), col = CONSTANTS$plotlyColors$grey)
    list(
        jxnsI = jxns,
        xI = x,
        yI = y,
        max_y = 1
    )
}
svSizeVsFragSizePlot <- staticPlotBoxServer(
    "svSizeVsFragSizePlot",
    maxHeight = "400px",
    points  = TRUE,
    lines   = FALSE,
    legend  = FALSE,
    margins = TRUE,
    title   = TRUE,
    settings = list(
        Sizes_Plot = list(
            Min_SV_Size = list(
                type = "numericInput",
                value = 275,
                min = 0,
                max = 10000,
                step = 25
            ),
            Max_SV_Size = list(
                type = "numericInput",
                value = 1e6,
                min = 1e4,
                max = 1e8,
                step = 1000
            ),
            Min_Frag_Size = list(
                type = "numericInput",
                value = 0,
                min = 0,
                max = 25000,
                step = 500
            ),
            Max_Frag_Size = list(
                type = "numericInput",
                value = 0,
                min = 1000,
                max = 25000,
                step = 500
            ),
            Min_Selected_Size = list(
                type = "numericInput",
                value = 0,
                min = 0,
                max = 10000,
                step = 250
            ),
            Use_VCF_Size = list(
                type = "checkboxInput",
                value = FALSE
            ),
            Is_Sheared_Library = list(
                type = "checkboxInput",
                value = FALSE
            )
        )
    ),
    create = function() {
        jxns <- req(aggregatedJxns_filtered())
        plot <- svSizeVsFragSizePlot
        jxns <- jxns[sample(.N)]
        x <- log10(abs(jxns$sv_size))
        min_x <- log10(plot$settings$get("Sizes_Plot","Min_SV_Size"))
        max_x <- log10(plot$settings$get("Sizes_Plot","Max_SV_Size"))
        xlim <- c(min_x, max_x)
        d <- if (plot$settings$get("Sizes_Plot","Is_Sheared_Library")) { 
            svSizeVsFragSizePlot_sheared(plot, jxns, x, xlim)
        } else {
            svSizeVsFragSizePlot_re(plot, jxns, x, xlim)
        }
        lwd <- plot$settings$get("Points_and_Lines","Line_Width")
        abline(v = log10(c(300, 6000)), col = CONSTANTS$plotlyColors$purple, lwd = lwd * 1.5)
        abline(v = 1:8, col = CONSTANTS$plotlyColors$grey)
        plot$addPoints(
            x   = d$xI,
            y   = d$yI,
            col = hf3_svAlgorithms_color[d$jxnsI$algorithms]
        )
        hf3_only    <- d$jxnsI[algorithms == hf3_svAlgorithms$HiFiRe3, .N]
        hf3_missing <- d$jxnsI[algorithms == hf3_svAlgorithms$Sniffles + hf3_svAlgorithms$CuteSV, .N]
        matched <- d$jxnsI[
            algorithms == hf3_svAlgorithms$All |
            algorithms == hf3_svAlgorithms$HiFiRe3 + hf3_svAlgorithms$Sniffles |
            algorithms == hf3_svAlgorithms$HiFiRe3 + hf3_svAlgorithms$CuteSV, 
            .N
        ]
        total <- d$jxnsI[, .N]
        hf3_only_pct    <- round(hf3_only    / total * 100, 1)
        hf3_missing_pct <- round(hf3_missing / total * 100, 1)
        matched_pct     <- round(matched   / total * 100, 1)
        plot$addMarginLegend(
            max_x + (max_x - min_x) * 0.025, 
            d$max_y, 
            pch = 19, 
            pt.cex = 1.5, 
            cex = 0.9,
            legend = c(
                paste0("HF3 only (", hf3_only,    ", ", hf3_only_pct,    "%)"), 
                paste0("HF3 miss (", hf3_missing, ", ", hf3_missing_pct, "%)"), 
                paste0("Matched (",  matched,     ", ", matched_pct,     "%)")
            ),
            col = c(
                CONSTANTS$plotlyColors$blue,
                CONSTANTS$plotlyColors$red,
                CONSTANTS$plotlyColors$green
            ),
            bty = "n",
            NULL
        )
    }
)
#----------------------------------------------------------------------
# define bookmarking actions
#----------------------------------------------------------------------
bookmarkObserver <- observe({
    bm <- getModuleBookmark(id, module, bookmark, locks)
    req(bm)
    # settings$replace(bm$settings)
    # # updateSelectInput(session, "sampleSet-sampleSet", selected = bm$input[['sampleSet-sampleSet']])
    if(!is.null(bm$outcomes)) {
    #     # outcomes <<- listToReactiveValues(bm$outcomes)
        fragSizeCorrelationPlot$settings$replace(bm$outcomes$fragSizeCorrelationPlotSettings)
        svSizeVsFragSizePlot$settings$replace(bm$outcomes$svSizeVsFragSizePlotSettings)
    }
    bookmarkObserver$destroy()
})

#----------------------------------------------------------------------
# set return values as reactives that will be assigned to app$data[[stepName]]
#----------------------------------------------------------------------
list(
    input = input,
    # settings = settings$all_,
    outcomes = reactive({ list(
        fragSizeCorrelationPlotSettings = fragSizeCorrelationPlot$settings$all_(),
        svSizeVsFragSizePlotSettings = svSizeVsFragSizePlot$settings$all_()
    ) }),
    # settingsObject = settings,
    # isReady = reactive({ getStepReadiness(options$source, ...) }),
    NULL
)

#----------------------------------------------------------------------
# END MODULE SERVER
#----------------------------------------------------------------------
})}
#----------------------------------------------------------------------
