#----------------------------------------------------------------------
# benchmarkSVs_svs trackBrowser track (i.e., a browserTrack)
#----------------------------------------------------------------------
benchmarkSVs_svsTrackBuffer <- list(
    reSites  = data.table()
)

# constructor for the S3 class
new_benchmarkSVs_svsTrack <- function(...) {
    list(
        click = FALSE,
        hover = FALSE,
        brush = FALSE,
        items = TRUE,
        navigation = FALSE, 
        expand = FALSE,
        expand2 = FALSE
    )
}
 
# method for the S3 class to show a relevant trackItemsDialog or trackSamplesDialog
# used when a track can take a list of items to be plotted together and the item list icon is clicked
items.benchmarkSVs_svsTrack <- function(...) showTrackSourcesDialog(keyColumn = "Data_Package", ...)

# build method for the S3 class; REQUIRED
build.benchmarkSVs_svsTrack <- function(track, reference, coord, layout){
    req(coord, coord$chromosome)
    Use_HS1_Suffix     <- getTrackSetting(track, "SV_Calls", "Use_HS1_Suffix",    TRUE)
    Max_Window_Width   <- getTrackSetting(track, "SV_Calls", "Max_Window_Width",  2000000)
    Inches_Per_Row     <- getTrackSetting(track, "SV_Calls", "Inches_Per_Row",     0.15)
    Mark_Width_Percent <- getTrackSetting(track, "SV_Calls", "Mark_Width_Percent", 0.5)
    Span_Line_Width    <- getTrackSetting(track, "Spans", "Span_Line_Width",       5)
    if(coord$width > Max_Window_Width) return(trackInfo(track, coord, layout, ": window too wide to plot SVs"))
    markWidth <- max(c(1, coord$width * Mark_Width_Percent / 100))
    halfMarkWidth <- markWidth / 2
    dataFn <- function(track, reference, coord, sampleName, dataSource){
        benchmarkSVs_svsTrackBuffer$reSites <<- hf3_getSites_padded(dataSource$Source_ID, coord)
        jxns <- hf3_getBenchmarkJxns(dataSource$Source_ID, "admixedCalls")
        if (Use_HS1_Suffix) jxns[, ":="(
            chrom_1 = paste(chrom_1, "hs1", sep = "_"),
            chrom_2 = paste(chrom_2, "hs1", sep = "_")
        )]
        # dmsg("----------------------------------------------------------------")
        # dstr(jxns[
        #     chrom_1 == coord$chromosome &
        #     chrom_2 == coord$chromosome &
        #     pos1_1  >= coord$start & 
        #     pos1_2  <= coord$end
        # ])
        jxns <- jxns[
            chrom_1 == coord$chromosome &
            chrom_2 == coord$chromosome &
            # pos1_1 <= coord$end & 
            # coord$start <= pos1_2,
            pos1_1 >= coord$start & 
            pos1_2 <= coord$end,
            .(
                chrom = chrom_1,
                start = pos1_1 + 0.5 - 1, # 0-referenced (x1 tranformed to 1-referenced)
                end   = pos1_2 + 0.5,     # 1-referenced
                name  = jxn_id,
                score = 0.0,
                strand = ".",
                col  = "white", # handle actual plotting below
                col2 = unlist(hf3_svAlgorithms_admixedColor[source]),
                jxn_source = source,
                sv_type = sv_type,
                sv_size = sv_size,
                jxn_offset = jxn_offset
            )
        ]
        # dstr(jxns)
        jxns
    }
    build.genome_spans_track(
        track, reference, coord, layout, 
        dataFn = dataFn, 
        trackBuffer = NULL,
        scoreLabel = "Called SVs",
        inchesPerRow = Inches_Per_Row,
        overplotSpansFn = function(d){
            if (nrow(d) == 0) return(NULL)
            segments(
                x0 = d$x1 - ifelse(d$sv_type == "INS", halfMarkWidth, 0.5),
                x1 = d$x2 + ifelse(d$sv_type == "INS", halfMarkWidth, 0.5),
                y0 = d$y,
                y1 = d$y,
                lwd = Span_Line_Width,
                col = d$col2
            )
            for (i in 1:nrow(d)){
                dd <- d[i]
                if (dd$jxn_source == "HF3" && dd$jxn_offset < 0) {
                    if (dd$sv_type == "DEL"){
                        lines(
                            x = c(dd$x1 + dd$jxn_offset, dd$x1) - 0.5, 
                            y = c(dd$y, dd$y),
                            lwd = max(c(1, Span_Line_Width - 2)), 
                            lty = 3, 
                            col = dd$col2
                        )
                    } 
                    # else if(dd$sv_type == "DUP"){
                    #     lines(
                    #         x = c(dd$x1, dd$x1 - dd$jxn_offset) - 0.5, 
                    #         y = c(dd$y, dd$y),
                    #         lwd = Span_Line_Width, 
                    #         col = "white"
                    #     )
                    #     lines(
                    #         x = c(dd$x1, dd$x1 - dd$jxn_offset) - 0.5, 
                    #         y = c(dd$y, dd$y),
                    #         lwd = max(c(1, Span_Line_Width - 2)), 
                    #         lty = 3, 
                    #         col = dd$col2
                    #     )
                    # }
                }                
            }
            insSize <- ifelse(
                d$sv_type == "INS", 
                d$sv_size,
                ifelse(
                    d$jxn_source == "HF3" & d$jxn_offset > 0,
                    d$jxn_offset,
                    NA
                )
            )
            insSize <- ifelse(is.na(insSize), "", paste0("(+", insSize, ")"))
            text(
                x = d$x2 + 0.5 + halfMarkWidth / 2,
                y = d$y,
                labels = paste(d$jxn_source, d$sv_type, insSize),
                pos = 4
            )
            abline(v = benchmarkSVs_svsTrackBuffer$reSites$sitePos1 - 0.5, col = "grey20", lwd = 1)
        }
        # # legendNames = function(track){
        # #     sapply(track$settings$items(), function(dt){
        # #         x <- sub(".analyze.SVs", "", dt$Data_Package[1])
        # #         x <- sub(".compare.SVs", "", x)
        # #              sub(".merge.SVs",   "", x)
        # #     })
        # }
    )
}
