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
    Use_HS1_Suffix   <- getTrackSetting(track, "SV_Calls", "Use_HS1_Suffix", TRUE)
    Max_Window_Width <- getTrackSetting(track, "Alignments", "Max_Window_Width", 2000000)
    if(coord$width > Max_Window_Width) return(trackInfo(track, coord, layout, ": window too wide to plot SVs"))
    dataFn <- function(track, reference, coord, sampleName, dataSource){
        markWidth <- coord$width / 125
        halfMarkWidth <- markWidth / 2
        benchmarkSVs_svsTrackBuffer$reSites <<- hf3_getSites_padded(dataSource$Source_ID, coord)
        jxns <- hf3_getBenchmarkJxns(dataSource$Source_ID, "admixedCalls")
        if (Use_HS1_Suffix) jxns[, ":="(
            chrom_1 = paste(chrom_1, "hs1", sep = "_"),
            chrom_2 = paste(chrom_2, "hs1", sep = "_")
        )]
        jxns[
            chrom_1 == coord$chromosome &
            chrom_2 == coord$chromosome &
            # pos1_1 <= coord$end & 
            # coord$start <= pos1_2,
            pos1_1 >= coord$start & 
            pos1_2 <= coord$end,
            .(
                chrom = chrom_1,
                start = pos1_1 - ifelse(sv_type == "INS", halfMarkWidth, 0),
                end   = pos1_2 + ifelse(sv_type == "INS", halfMarkWidth, 0),
                name  = jxn_id,
                score = 0.0,
                strand = ".",
                col = unlist(hf3_svAlgorithms_admixedColor[source]),
                jxn_source = source,
                sv_type = sv_type
            )
        ]
    }
    build.genome_spans_track(
        track, reference, coord, layout, 
        dataFn = dataFn, 
        trackBuffer = NULL,
        scoreLabel = "Called SVs",
        inchesPerRow = track$settings$get("SV_Calls", "Inches_Per_Row"),
        overplotSpansFn = function(d){
            padding <- coord$width / 125
            text(
                x = d$x2 + padding,
                y = d$y,
                labels = paste(d$jxn_source, d$sv_type),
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
