#----------------------------------------------------------------------
# benchmarkSVs_alns trackBrowser track (i.e., a browserTrack)
#----------------------------------------------------------------------
benchmarkSVs_alnsTrackBuffer <- list(
    cigarOps = list(),
    reSites  = data.table()
)

# constructor for the S3 class
new_benchmarkSVs_alnsTrack <- function(...) {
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
items.benchmarkSVs_alnsTrack <- function(...) showTrackSourcesDialog(
    keyColumn = "Data_Package", ...
)

# build method for the S3 class; REQUIRED
build.benchmarkSVs_alnsTrack <- function(track, reference, coord, layout){
    req(coord, coord$chromosome)
    Read_Source        <- getTrackSetting(track, "Alignments", "Read_Source", "truthset")
    Max_Window_Width   <- getTrackSetting(track, "Alignments", "Max_Window_Width",   2000000)
    Inches_Per_Row     <- getTrackSetting(track, "Alignments", "Inches_Per_Row",     0.04)
    Mark_Width_Percent <- getTrackSetting(track, "Alignments", "Mark_Width_Percent", 0.5)
    Clip_Threshold     <- getTrackSetting(track, "Alignments", "Clip_Threshold",     10)
    Indel_Threshold    <- getTrackSetting(track, "Alignments", "Indel_Threshold",    3)
    Span_Line_Width    <- getTrackSetting(track, "Spans", "Span_Line_Width",         3)
    if(coord$width > Max_Window_Width) return(trackInfo(track, coord, layout, ": window too wide to plot alignments"))
    markWidth <- max(c(1, coord$width * Mark_Width_Percent / 100))
    halfMarkWidth <- markWidth / 2
    dataFn <- function(track, reference, coord, sampleName, dataSource){
        # jxns <- hf3_getBenchmarkJxns(dataSource$Source_ID, "admixedCalls")
        # qnames <- if(nrow(jxns) > 1) jxns[
        #     chrom_1 == coord$chromosome &
        #     pos1_1 >= coord$start & 
        #     pos1_2 <= coord$end
        # ][1, strsplit(qnames, ",")] else character()
        benchmarkSVs_alnsTrackBuffer$reSites <<- hf3_getSites_padded(dataSource$Source_ID, coord)
        sortedBam <- switch(
            Read_Source,
            HiFiRe3 = {
                dir <- getSourcePackageOption(dataSource$Source_ID, "benchmark-compare", "hf3-sample-dir")
                sample <- basename(dir)
                truthsetBam <- paste0(dir, "/", sample, ".sorted.bam") 
            },
            truthset = {
                dir <- getSourcePackageOption(dataSource$Source_ID, "benchmark-compare", "truthset-dir")
                sample <- basename(dir)
                truthsetBam <- paste0(dir, "/", sample, ".benchmark.coordinate.bam")                
            }
        )
        parseAln <- function(aln, aln_i) {
            cigarOps <- data.table(
                n  = as.numeric(unlist(regmatches(aln$cigar, gregexpr('\\d+', aln$cigar)))),
                op =            unlist(regmatches(aln$cigar, gregexpr('\\D',  aln$cigar)))
            )
            n_ref_bases_aln <- cigarOps[op %in% c("M", "D"), sum(n)]
            endPos <- aln$pos + n_ref_bases_aln - 1
            if (aln$pos <= coord$end && coord$start <= endPos) {
                benchmarkSVs_alnsTrackBuffer$cigarOps[[aln_i]] <<- cigarOps
                data.table(
                    chrom = coord$chromosome,
                    start = aln$pos + 0.5 - 1, # 0-referenced (x1 tranformed to 1-referenced)
                    end   = endPos  + 0.5,     # 1-referenced
                    name  = aln$qname,
                    score = 0.0,
                    strand = if (bitwAnd(aln$flag, 16) == 0) "+" else "-",
                    col = "grey80",
                    left_clip  = cigarOps[ 1, if (op == "S") n else 0],
                    right_clip = cigarOps[.N, if (op == "S") n else 0],
                    aln_i = aln_i
                    # , 
                    # sort_value = aln$qname %in% qnames
                )
                # [order(sort_value)]
            } else {
                NULL
            }
        }    
        alns <- req(getBamRangeData(sortedBam, coord))
        req(nrow(alns) > 0)
        benchmarkSVs_alnsTrackBuffer$cigarOps <<- list()
        alns <- do.call(rbind, lapply(1:nrow(alns), function(i) parseAln(alns[i], i)))
        alns
    }
    build.genome_spans_track(
        track, reference, coord, layout, 
        dataFn = dataFn, 
        trackBuffer = NULL,
        scoreLabel = "Alignments",
        inchesPerRow = Inches_Per_Row,
        overplotSpansFn = function(d){
            x <- d[, {
                cigarOps <- benchmarkSVs_alnsTrackBuffer$cigarOps[[aln_i]]
                n_ref_bases <- cigarOps[, ifelse(op %in% c("M", "D"), n, 0)]
                offsets <- cumsum(c(0, n_ref_bases))[1:nrow(cigarOps)] 
                op_x1 <- x1 + offsets 
                op_x2 <- op_x1 + n_ref_bases - 1
                .(
                    x1 = op_x1,
                    x2 = op_x2,
                    y  = y,
                    op = cigarOps$op,
                    n  = cigarOps$n
                )
            }, by = .(aln_i)]

            dd <- x[op == "I" & n >= Indel_Threshold]
            segments(
                x0 = dd$x1 - halfMarkWidth - 1, # insertions plot on the previous aligned base
                x1 = dd$x1 + halfMarkWidth - 1,
                y0 = dd$y,
                y1 = dd$y,
                lwd = Span_Line_Width,
                col = "purple"
            )
            dd <- x[op == "D" & n >= Indel_Threshold]
            segments(
                x0 = dd$x1 - 0.5,
                x1 = dd$x2 + 0.5,
                y0 = dd$y,
                y1 = dd$y,
                lwd = Span_Line_Width,
                col = "blue"   
            )

            dd <- d[left_clip > Clip_Threshold]
            segments(
                x0 = dd$x1 - 0.5,
                x1 = dd$x1 - 0.5 + markWidth,
                y0 = dd$y,
                y1 = dd$y,
                lwd = Span_Line_Width,
                col = "red2"
            )
            dd <- d[right_clip > Clip_Threshold]
            segments(
                x0 = dd$x2 + 0.5 - markWidth,
                x1 = dd$x2 + 0.5,
                y0 = dd$y,
                y1 = dd$y,
                lwd = Span_Line_Width,
                col = "red2"
            )
            abline(v = benchmarkSVs_alnsTrackBuffer$reSites$sitePos1 - 0.5, col = "grey20", lwd = 1)
        }
        # legendNames = function(track){
        #     sapply(track$settings$items(), function(dt){
        #         x <- sub(".analyze.SVs", "", dt$Data_Package[1])
        #         x <- sub(".compare.SVs", "", x)
        #              sub(".merge.SVs",   "", x)
        #     })
        # },
    )
}
