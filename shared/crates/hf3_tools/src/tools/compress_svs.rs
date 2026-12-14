//! Aggressively merge SVs in final junctions files to suppress false singletons.
//! The strategy used is similar to `benchmark::compare_sv_calls` and deploys
//! wider breakpoint tolerances with overlap assessment.

// dependencies
use std::error::Error;
use mdi::pub_key_constants;
use mdi::workflow::{Workflow, Config, Counters};
use mdi::InputCsv;
use crate::junctions::FinalJunction;
use crate::benchmark::*;

// constants for environment variable, config, and counter keys, etc.
const TOOL: &str = "compress_svs";
pub_key_constants!(
    // from environment variables
    N_CPU
    BREAKPOINT_TOLERANCE
    OVERLAP_TOLERANCE
    SV_FINAL_JUNCTIONS_FILE_1
    SV_COMPRESSED_JUNCTIONS_FILE_1
    SV_COMPRESSED_JUNCTIONS_FILE_2
    // counter keys
    N_INPUT_JXNS
    N_OUTPUT_JXNS
);

/// Tool for processing VCF SV calls.
pub struct CompressionTool {
    final_jxns_file: String,
    breakpoint_tolerance: u32, // a wide tolerance during initial breakpoint-level matching
    overlap_tolerance: u32, // a narrow tolerance to allow closely adjacent spans to be overlapping
}

// function called by hf3_tools main()
pub fn main() -> Result<(), Box<dyn Error>> {

    // get config from environment variables
    let mut cfg = Config::new();
    cfg.set_usize_env( &[N_CPU, BREAKPOINT_TOLERANCE, OVERLAP_TOLERANCE]);
    cfg.set_string_env(&[
        SV_FINAL_JUNCTIONS_FILE_1, 
        SV_COMPRESSED_JUNCTIONS_FILE_1, SV_COMPRESSED_JUNCTIONS_FILE_2,
    ]);

    // initialize counters
    let ctrs = Counters::new(TOOL, &[
        (N_INPUT_JXNS,  "number of input final junctions"),
        (N_OUTPUT_JXNS, "number of output compressed junctions"),
    ]);

    // initialize the tool
    let mut w = Workflow::new(TOOL, cfg, ctrs);
    w.log.initializing();

    // create the digestion tool
    let mut tool = CompressionTool {
        final_jxns_file:       w.cfg.get_string(SV_FINAL_JUNCTIONS_FILE_1).to_string(),
        breakpoint_tolerance: *w.cfg.get_usize(BREAKPOINT_TOLERANCE) as u32,
        overlap_tolerance:    *w.cfg.get_usize(OVERLAP_TOLERANCE) as u32,
    };

    // run the workflow
    let jxns = load_hf3_jxns(&mut w, &mut tool)?;
    w.ctrs.add_to(N_INPUT_JXNS, jxns.len());
    let jxns = compress_junctions(jxns, &mut w, &mut tool);
    w.ctrs.add_to(N_OUTPUT_JXNS, jxns.len());
    FinalJunction::write_sorted(
        jxns, 
        *w.cfg.get_usize(N_CPU) as u32, 
        &w.cfg.get_string(SV_COMPRESSED_JUNCTIONS_FILE_1).to_string(), 
        &w.cfg.get_string(SV_COMPRESSED_JUNCTIONS_FILE_2).to_string(), 
    );

    // print counts
    w.ctrs.print_grouped(&[
        &[N_INPUT_JXNS,  N_OUTPUT_JXNS],
    ]);
    Ok(())
}
fn load_hf3_jxns(
    w: &Workflow, 
    tool: &CompressionTool
) -> Result<Vec<(AligmmentOrientation, FinalJunction)>, Box<dyn Error>>{
    w.log.print("loading HiFiRe3 junctions");
    let mut csv = InputCsv::open(&tool.final_jxns_file);

    // process junction lines
    let mut jxns: Vec<(AligmmentOrientation, FinalJunction)> = Vec::new();
    for result in csv.deserialize::<FinalJunction>() {
        let jxn = result?;
        let (aln_ori, _nodes) = 
            AligmmentOrientation::from_type_and_strands(
                &SvType::from_final_junction(&jxn), 
                &jxn.get_strand_encoding(), 
                jxn.ref_pos1_1, 
                jxn.ref_pos1_2, 
                0
        );
        jxns.push((aln_ori, jxn));
    }
    Ok(jxns)
}
fn compress_junctions(
    mut jxns: Vec<(AligmmentOrientation, FinalJunction)>,
    w: &Workflow, 
    tool: &CompressionTool
) -> Vec<FinalJunction> {
    w.log.print("aggressively grouping junctions");
    let mut jxns_out:Vec<FinalJunction> = Vec::with_capacity(jxns.len());

    // fuzzy group by aln_orientation, chrom_1, pos_1
    // this tracks DEL, DUP and INS in one process
    // use a wide tolerance to ensure matching of variably-placed junctions
    jxns.sort_unstable_by_key(|(aln_ori, jxn)| (
        aln_ori.clone(), jxn.chrom_index1_1, jxn.ref_pos1_1
    ));
    for jxns in jxns.chunk_by_mut(|a, b|{
        a.0 == b.0 && a.1.chrom_index1_1 == b.1.chrom_index1_1 && 
        b.1.ref_pos1_1 - a.1.ref_pos1_1 <= tool.breakpoint_tolerance
    }){

        // fuzzy group by chrom_2, pos_2
        jxns.sort_unstable_by_key(|(_, jxn)| (
            jxn.chrom_index1_2, jxn.ref_pos1_2
        ));
        for jxns in jxns.chunk_by_mut(|a, b|{
            a.1.chrom_index1_2 == b.1.chrom_index1_2 && 
            b.1.ref_pos1_2 - a.1.ref_pos1_2 <= tool.breakpoint_tolerance
        }){

            // parse junctions into groups with mutually overlapping members
            let mut jxn_groups: Vec<Vec<usize>> = Vec::new();            
            if jxns.len() == 1 || jxns[0].0.is_translocation() {
                jxn_groups.push((0..jxns.len()).collect());
            } else {
                jxns.sort_unstable_by_key(|(_, jxn)| (jxn.ref_pos1_1, jxn.ref_pos1_2));
                let mut current_group = vec![0];
                let mut current_max_end = jxns[0].1.ref_pos1_2;
                for i0 in 1..jxns.len() {
                    if jxns[i0].1.ref_pos1_1 <= current_max_end + tool.overlap_tolerance {
                        current_group.push(i0);
                        if jxns[i0].1.ref_pos1_2 > current_max_end {
                            current_max_end = jxns[i0].1.ref_pos1_2;
                        }
                    } else {
                        jxn_groups.push(current_group);
                        current_group = vec![i0];
                        current_max_end = jxns[i0].1.ref_pos1_2;
                    }
                }
                jxn_groups.push(current_group);
            }

            // commit the overlap groups as single output junctions
            for jxn_group in jxn_groups {
                if jxn_group.len() == 1 {
                    jxns_out.push(jxns[jxn_group[0]].1.clone());
                } else {
                    let jxns: Vec<FinalJunction> = jxn_group.iter()
                        .map(|&i0| jxns[i0].1.clone())
                        .collect();
                    jxns_out.push(FinalJunction::from_merged_junctions(&jxns))
                }
            }
        }
    }
    jxns_out
}
