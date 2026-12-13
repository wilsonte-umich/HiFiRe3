//  actions:
//      split long-reads at long CIGAR indels into supplemental alns when min_sv_len > 0
//  input:
//      SAM stream from reference minimap2 alignment on STDIN
//  output: 
//      modified SAM on STDOUT, with ds:A:1 set on 3'-distal split alignments

// imports
use std::error::Error;
use mdi::pub_key_constants;
use mdi::workflow::{Workflow, Config, Counters};
use mdi::RecordStreamer;
use genomex::sam::{SamRecord, LargeIndelSplitter};

// constants
const TOOL: &str = "split_alignments";
pub_key_constants!(
    // from environment variables
    GENOME_FASTA
    ALIGNMENT_MODE
    MIN_SV_LEN
    // derived configuration values
    IS_MAP_HIFI
    // counter keys
    N_READS
    N_UNSPLIT_ALNS
    N_ALNS
    N_LARGE_CIGAR_INDELS
);

// tool function called by hf3_tools main()
pub fn stream() -> Result<(), Box<dyn Error>> {

    // get config from environment variables
    let mut cfg = Config::new();
    cfg.set_string_env(&[GENOME_FASTA, ALIGNMENT_MODE]);
    cfg.set_usize_env(&[MIN_SV_LEN]);

    // set derived config values
    cfg.set_bool( IS_MAP_HIFI, cfg.equals_string(ALIGNMENT_MODE, "map-hifi"));

    // initialize counters
    let ctrs = Counters::new(TOOL, &[
        (N_READS,        "input reads"),
        (N_UNSPLIT_ALNS, "input alignments prior to CIGAR splitting"),
        (N_ALNS,         "output alignments after CIGAR splitting"),
        (N_LARGE_CIGAR_INDELS, "large indels in CIGAR strings split to supplemental alignments"),
    ]);

    // initialize the tool
    let mut w = Workflow::new(TOOL, cfg, ctrs);
    w.log.initializing();

    // build tool support resources
    let mut indel_splitter = LargeIndelSplitter::new(
        *w.cfg.get_usize(MIN_SV_LEN), 
        20, // TODO: expose as option?
        ['d', 's'],
        *w.cfg.get_bool(IS_MAP_HIFI),
        w.cfg.get_string(GENOME_FASTA),
    );

    // initialize the record streamer
    let mut rs = RecordStreamer::new();
    rs
        .comment(b'@') // pass SAM header lines
        .no_trim()
        .flexible();   // to support variable numbers of tags

    // process groups of SAM records for each read in a stream
    w.log.print("processing reads from SAM records");
    rs.group_by_owned_serial(
        |alns: Vec<SamRecord>| parse_read(alns, &mut w, &mut indel_splitter), 
        &["qname"]
    );

    // report counter values
    w.ctrs.print_grouped(&[
        &[N_READS, N_UNSPLIT_ALNS, N_ALNS, N_LARGE_CIGAR_INDELS],
    ]);
    Ok(())
}

// process all alignments for a read
fn parse_read(
    mut alns: Vec<SamRecord>, 
    w: &mut Workflow,
    indel_splitter: &mut LargeIndelSplitter,
) -> Result<Vec<SamRecord>, Box<dyn Error>> {

    // split alignments at large indels
    let n_unsplit_alns = alns.len();
    alns = indel_splitter.split_large_indels(alns);
    let n_alns = alns.len();    
    
    // increment counters
    w.ctrs.increment(N_READS);
    w.ctrs.add_to(N_UNSPLIT_ALNS, n_unsplit_alns);
    w.ctrs.add_to(N_ALNS, n_alns);
    w.ctrs.add_to(N_LARGE_CIGAR_INDELS, n_alns - n_unsplit_alns);

    // print all alignments for the read, regardless of outcome
    // any sorting must be applied downstream
    Ok(alns)
}
