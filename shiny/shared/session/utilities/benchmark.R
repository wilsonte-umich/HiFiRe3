# generic support for benchmark data formats and retrieval

# algorithm bits
hf3_svAlgorithms <- list(
    HiFiRe3  = 1,
    Sniffles = 2,
    CuteSV   = 4,
    All      = 7
)
hf3_svAlgorithms_admixedColor <- list(
    HF3 = CONSTANTS$plotlyColors$green,
    SNF = CONSTANTS$plotlyColors$blue,
    CSV = CONSTANTS$plotlyColors$purple
)
hf3_svAlgorithms_rev <- c(
    "HiFiRe3 only",
    "Sniffles only",
    "CuteSV missing",
    "CuteSV only",
    "Sniffles missing",
    "HiFiRe3 missing",
    "All"
)
hf3_svAlgorithms_order <- c(
    1,
    2,
    6,
    3,
    5,
    4,
    7
)
hf3_svAlgorithms_color <- c(
    CONSTANTS$plotlyColors$blue,
    CONSTANTS$plotlyColors$purple,
    CONSTANTS$plotlyColors$green,
    CONSTANTS$plotlyColors$purple,
    CONSTANTS$plotlyColors$green,
    CONSTANTS$plotlyColors$red,
    CONSTANTS$plotlyColors$green
)

# column definitions
hf3_benchmarkColumns <- list(
    admixedCalls = c(
        jxn_id =  "integer",

        aln_ori = "character",
        # aln5_end3 =  "integer",
        # aln3_end5 =  "integer",

        sv_type = "character",
        strands = "character",

        source =  "character",
        chrom_1 = "character",
        pos1_1 =  "integer",
        chrom_2 = "character",
        pos1_2 =  "integer", 

        frag_size =    "integer",
        stem_length =  "integer",

        is_simple_repeat = "logical",

        ref_offset = "integer",
        jxn_offset = "integer",
        sv_size =    "integer",
        jxn_seq =    "character",

        n_observed = "integer",
        mapq = "integer",
        divergence = "double",

        jxn_fail = "integer",
        aln_fail = "integer",
        all_chimeric = "integer",

        mosaic = "logical",
        vaf = "double",
    
        qnames = "character",
        NULL
    ),
    aggregatedCalls = c(
        jxn_id =  "integer",

        aln_ori = "character",
        # aln5_end3 =  "integer",
        # aln3_end5 =  "integer",

        sv_type = "character",
        strands = "character",

        n_algorithms = "integer",
        algorithms = "integer",
        hf3 =  "integer", # n_observed
        snf =  "integer",
        csv =  "integer",

        chrom_1 = "character",
        pos1_1 =  "integer",
        chrom_2 = "character",
        pos1_2 =  "integer", # VCF as is, HiFiRe3 adjusted to Sniffles

        frag_size_hf3 = "integer",
        frag_size_vcf = "integer",

        is_simple_repeat = "logical",

        ref_offset = "integer",
        jxn_offset = "integer",
        sv_size =    "integer",
        jxn_seq =    "character",

        mapq = "integer",
        divergence = "double",

        jxn_fail = "integer",
        aln_fail = "integer",
        all_chimeric = "integer",

        mosaic = "logical",
        vaf = "double",
    
        qnames = "character",
        NULL
    ),
    vcf = list(
        chrom = "character",
        pos1 = "integer",
        jxn_id = "character",
        ref_bases = "character",
        alt_bases = "character",
        qual = "character",
        filter = "character",
        info = "character",
        format = "character",
        genotype = "character",
        NULL
    ),
    NULL
)

# column display definitions
hf3_benchmarkColumns_display <- list(
    admixedCalls = c(
        jxn_id =  "jxnId",

        aln_ori = "ori",
        # aln5_end3 =  "integer",
        # aln3_end5 =  "integer",

        sv_type = "svType",
        strands = "str",

        source =  "src",

        n_observed = "nObs",

        sv_size =    "svSize",
        ref_offset = "refOffset",
        jxn_offset = "jxnOffset",

        chrom_1 = "chrom1",
        pos1_1 =  "leftPos",
        # pos1_1 =  "leftPosAdj",
        chrom_2 = "chrom2",
        pos1_2 =  "rightPos", 
        # pos1_2_csv =  "rightCsv",
        chrom_1 = "region",

        frag_size =    "fragSize",
        # stem_length =  "integer",
        # jxn_seq =    "character",
        mapq = "mapq",
        # divergence = "double",

        # jxn_fail = "integer",
        # aln_fail = "integer",
        # all_chimeric = "integer",

        # mosaic = "logical",
        vaf = "vaf",
    
        # qnames = "character",
        NULL
    ),
    aggregatedCalls = c(
        jxn_id =  "jxnId",

        aln_ori = "ori",
        # aln5_end3 =  "integer",
        # aln3_end5 =  "integer",

        sv_type = "svType",
        strands = "str",

        # n_algorithms = "integer",
        # algorithms = "calledBy",
        hf3 =  "HF3", # n_observed
        snf =  "SNF",
        csv =  "CSV",

        sv_size =    "svSize",
        ref_offset = "refOffset",
        jxn_offset = "jxnOffset",

        chrom_1 = "chrom1",
        pos1_1 =  "leftPos",
        # pos1_1 =  "leftPosAdj",
        chrom_2 = "chrom2",
        pos1_2 =  "rightPos", 
        # pos1_2_csv =  "rightCsv",
        chrom_1 = "region",

        frag_size_hf3 = "fragSizeHf3",
        frag_size_vcf = "fragSizeVcf",
        # jxn_seq =    "character",

        mapq = "mapq",
        # divergence = "double",

        # jxn_fail = "integer",
        # aln_fail = "integer",
        # all_chimeric = "integer",

        # mosaic = "logical",
        vaf = "vaf",
    
        # qnames = "character",
        NULL
    ),
    NULL
)

# loading entire benchmark tables, cached in sessionCache
hf3_bmCreate <- "once"
hf3_bmForce  <- TRUE
hf3_getBenchmarkJxns <- function(sourceId, fileType){
    filePath <- loadPersistentFile(
        sourceId = sourceId, # ... or source
        contentFileType = fileType,
        force = hf3_bmForce,
        header = TRUE,
        colClasses = unname(hf3_benchmarkColumns[[fileType]]), 
        col.names = names(hf3_benchmarkColumns[[fileType]]), # additional argument passed to fread
        quote = "", # additional argument passed to fread
        postProcess = function(jxns){
            # startSpinner(session, message = "post-process junctions")
            if (fileType == "aggregatedCalls"){
                jxns[, ":="(
                    n_observed = pmax(hf3, snf, csv)
                )]                
            }
            jxns[order(jxn_id)]
        }
    )
    persistentCache[[filePath]]$data
}
