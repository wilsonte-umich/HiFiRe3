//! Compare SVs as called by:
//!     - HiFiRe3 (FinalJunctions) as the test set
//!     - Sniffles2 and CuteSV (VCF) at two truth sets
//! Options from `library-properties`, `restriction-enzyme`, and `targets` are
//! applied to the HiFiRe3 test set to establish operating parameters, i.e., to
//! restrict attention to SV junctions from the truth sets that could have been 
//! called by the test set. The truth sets are used to establish the external
//! list of expected SVs and their RE fragment behavior. Thus, `compare_sv_calls` 
//! supports comparisons of:
//!     - HiFiRe3 and Sniffles2/CuteSV run on the same data, as well as
//!     - HiFiRe3 run on HiFiRe3 data and Sniffles2/CuteSV run on external truth data.
//! to benchmark both the HiFiRe3 pipeline alone and the library+pipeline 
//! combination. Along the way, Sniffles2 and CuteSV are also implicitly compared,
//! although exact comparisons are confounded by different encoding between the
//! SV callers while neither reports a detailed assessment of junction properties.

// dependencies
use std::error::Error;
use std::fs;
use std::path::PathBuf;
use rustc_hash::{FxHashMap, FxHashSet};
use rust_htslib::bcf;
use rust_htslib::bcf::Read as VcfRead;
use mdi::pub_key_constants;
use mdi::workflow::{Workflow, Config, Counters};
use mdi::{InputCsv, OutputCsv};
use genomex::genome::{Chroms, TargetRegions, Exclusions};
use crate::junctions::FinalJunction;
use crate::benchmark::*;
use crate::junctions::*;

// constants for environment variable, config, and counter keys, etc.
const TOOL: &str = "compare_sv_calls";
pub_key_constants!(
    // from environment variables
    MIN_N_OBSERVED
    MIN_SV_MAPQ
    MIN_SV_LEN
    MIN_SIMPLE_REPEAT_LEN
    SIMPLE_REPEAT_PADDING
    GENOME_REPEAT_MASKER_BED
    GENOME_SIMPLE_REPEAT_BED
    BREAKPOINT_TOLERANCE
    OVERLAP_TOLERANCE
    HF3_SAMPLE_DIR
    ENZYME_NAME
    IS_COMPOSITE_GENOME
    TRUTHSET_DIR
    TRUTHSET_IS_COMPOSITE_GENOME
    PRIMARY_GENOME_EXCLUSIONS
    BENCHMARK_ADMIXED_CALLS
    BENCHMARK_AGGREGATED_CALLS
    // counter keys
    N_INPUT_JXNS_HF3
    N_INPUT_JXNS_SNF
    N_INPUT_JXNS_CSV
    N_OUTPUT_JXNS_HF3
    N_OUTPUT_JXNS_SNF
    N_OUTPUT_JXNS_CSV
);

/// Tool for processing VCF SV calls.
pub struct ComparisonTool {
    min_n_observed: u16,
    min_sv_mapq: u8,
    min_sv_len: u32,
    breakpoint_tolerance: u32, // a wide tolerance during initial breakpoint-level matching
    overlap_tolerance: u32, // a narrow tolerance to allow closely adjacent spans to be overlapping
    pub chroms:  Chroms,
    pub targets: TargetRegions,
    simple_repeats: SimpleRepeats,
    pub is_composite_genome: bool,
    truthset_is_composite_genome: bool,
    pub primary_genome_exclusions: Exclusions,
    pub re: ReSite,
    jxn_calls: Vec<JunctionCall>,
}

// function called by hf3_tools main()
pub fn main() -> Result<(), Box<dyn Error>> {

    // get config from environment variables
    let mut cfg = Config::new();
    cfg.set_usize_env( &[MIN_N_OBSERVED, MIN_SV_MAPQ, MIN_SV_LEN, BREAKPOINT_TOLERANCE, OVERLAP_TOLERANCE]);
    cfg.set_u32_env(   &[MIN_SIMPLE_REPEAT_LEN, SIMPLE_REPEAT_PADDING]);
    cfg.set_string_env(&[
        GENOME_REPEAT_MASKER_BED, GENOME_SIMPLE_REPEAT_BED,
        HF3_SAMPLE_DIR, ENZYME_NAME, 
        TRUTHSET_DIR, 
        PRIMARY_GENOME_EXCLUSIONS,
        BENCHMARK_ADMIXED_CALLS, BENCHMARK_AGGREGATED_CALLS
    ]);
    cfg.set_bool_env( &[IS_COMPOSITE_GENOME, TRUTHSET_IS_COMPOSITE_GENOME]);

    // initialize counters
    let ctrs = Counters::new(TOOL, &[
        (N_INPUT_JXNS_HF3,  "number of input lines in HiFiRe3 final junctions"),
        (N_INPUT_JXNS_CSV,  "number of input lines in CuteSV truth-set VCF"),
        (N_INPUT_JXNS_SNF,  "number of input lines in Sniffles truth-set VCF"),
        (N_OUTPUT_JXNS_HF3, "number of HF3 output junctions"),
        (N_OUTPUT_JXNS_CSV, "number of CSV output junctions"),
        (N_OUTPUT_JXNS_SNF, "number of SNF output junctions"),
    ]);

    // initialize the tool
    let mut w = Workflow::new(TOOL, cfg, ctrs);
    w.log.initializing();

    // collect the working chromosomes and targets
    let chroms = Chroms::new(&mut w.cfg);
    let targets = TargetRegions::from_env(&mut w, false);
    let simple_repeats = SimpleRepeats::new(
         true,
         w.cfg.get_string(GENOME_REPEAT_MASKER_BED),
          w.cfg.get_string(GENOME_SIMPLE_REPEAT_BED),
          *w.cfg.get_u32( MIN_SIMPLE_REPEAT_LEN),
          *w.cfg.get_u32(SIMPLE_REPEAT_PADDING),
    );

    // create the digestion tool
    let mut tool = ComparisonTool {
        min_n_observed: *w.cfg.get_usize(MIN_N_OBSERVED) as u16,
        min_sv_mapq:    *w.cfg.get_usize(MIN_SV_MAPQ) as u8,
        min_sv_len:     *w.cfg.get_usize(MIN_SV_LEN) as u32,
        breakpoint_tolerance: *w.cfg.get_usize(BREAKPOINT_TOLERANCE) as u32,
        overlap_tolerance: *w.cfg.get_usize(OVERLAP_TOLERANCE) as u32,
        chroms,
        targets,
        simple_repeats,
        is_composite_genome: *w.cfg.get_bool(IS_COMPOSITE_GENOME),
        truthset_is_composite_genome: *w.cfg.get_bool(TRUTHSET_IS_COMPOSITE_GENOME),
        primary_genome_exclusions: Exclusions::new(w.cfg.get_string(PRIMARY_GENOME_EXCLUSIONS), false),
        re: ReSite::from_re_name(w.cfg.get_string(ENZYME_NAME), None),
        jxn_calls: Vec::new(),
    };

    // load junctions into a single table identified by source
    load_hf3_jxns(&mut w, &mut tool)?;
    load_vcf_jxns(&mut w, &mut tool, "sniffles", N_INPUT_JXNS_SNF, N_OUTPUT_JXNS_SNF)?;
    load_vcf_jxns(&mut w, &mut tool, "cutesv",   N_INPUT_JXNS_CSV, N_OUTPUT_JXNS_CSV)?;
    fuzzy_match_junctions(&mut w, &mut tool);
    write_admixed_calls(&mut w, &mut tool);
    write_aggregated_calls(&mut w, &mut tool);

    // print counts
    w.ctrs.print_grouped(&[
        &[N_INPUT_JXNS_HF3,  N_INPUT_JXNS_SNF,  N_INPUT_JXNS_CSV],
        &[N_OUTPUT_JXNS_HF3, N_OUTPUT_JXNS_SNF, N_OUTPUT_JXNS_CSV],
    ]);
    Ok(())
}

// -----------------------------------------------------------------------------
// load junctions from all data sets
// -----------------------------------------------------------------------------
fn get_file(w: &Workflow, dir_key: &str, suffix: &str) -> Result<Option<PathBuf>, Box<dyn Error>> {
    let dir = w.cfg.get_string(dir_key);
    let mut filepath = None::<PathBuf>;
    for entry in fs::read_dir(dir)? {
        let path = entry?.path();
        if path.is_file() && path
            .file_name()
            .and_then(|name| name.to_str())
            .is_some_and(|name| name.ends_with(suffix)) {
            filepath = Some(path);
            break;
        }
    }
    Ok(filepath)
}
/// Load HiFiRe3 Final Junctions.
fn load_hf3_jxns(
    w: &mut Workflow, 
    tool: &mut ComparisonTool
) -> Result<(), Box<dyn Error>>{
    w.log.print("loading HiFiRe3 junctions");

    // find and open the HiFiRe3 final junctions file
    let suffix = "final_junctions_1.txt.bgz";
    let filepath = get_file(w, HF3_SAMPLE_DIR, suffix)?
        .expect("Missing HiFiRe3 final junctions file.");
    let filepath = filepath.to_str()
        .expect("Non-UTF8 characters in final junctions file path.");
    let mut csv = InputCsv::open(filepath);

    // process junction lines
    for result in csv.deserialize::<FinalJunction>() {
        let jxn = result?;
        w.ctrs.increment(N_INPUT_JXNS_HF3);

        // only continue with primary species canonical chromosomes
        let Some(mut chrom_1) = hf3_chrom_index_to_name(
            jxn.chrom_index1_1, tool
        ) else { continue };
        let Some(mut chrom_2) = hf3_chrom_index_to_name(
            jxn.chrom_index1_2, tool
        ) else { continue };

        // adjust output to be consistent with Sniffles VCF encoding
        // includes strict lexical chromosome ordering
        let mut pos1_1 = jxn.ref_pos1_1;
        let mut pos1_2 = jxn.ref_pos1_2; 
        let mut strands = jxn.get_strand_encoding();
        let (match_offset, ref_offset, sv_size) = adjust_hf3_jxn(
            &jxn,
            &mut chrom_1,
            &mut pos1_1,
            &mut chrom_2,
            &mut pos1_2,
            &mut strands,
        );

        // filter to retain only on-target junctions
        // redundant with SV calling, but ensure consistency with load_vcf_jxns()
        if !sv_is_on_target(
            &chrom_1, pos1_1, &chrom_1, pos1_1, &tool
        ) { continue  }

        // reject SVs in excluded regions
        if sv_is_excluded(
            &chrom_1, pos1_1, &chrom_1, pos1_1, &tool
        ) { continue  }

        // collect additional values
        let sv_type = SvType::from_final_junction(&jxn);
        let (aln_ori, nodes) = 
            AligmmentOrientation::from_type_and_strands(
                &sv_type, &strands, pos1_1, pos1_2, match_offset
        );
        let is_simple_repeat = tool.simple_repeats.is_simple_repeat(
            &chrom_1, pos1_1, 
            &chrom_2, pos1_2, 
        );

        // commit the junction call
        tool.jxn_calls.push(JunctionCall { 
            jxn_id: 0,

            aln_ori,
            // currently unused, too difficult to match HF3 to SNF/CSV without SNF/CSV junction information
            _nodes: nodes, 

            sv_type, 
            strands,

            source: SvSource::HiFiRe3,

            chrom_1, 
            pos1_1, 
            chrom_2, 
            pos1_2, 

            frag_size:   jxn.get_median_insert_size(),
            stem_length: jxn.min_stem_length,

            is_simple_repeat,

            ref_offset, 
            jxn_offset:  jxn.offset as i32,
            sv_size,
            jxn_seq:     jxn.jxn_seq.clone(),
            
            n_observed: jxn.n_instances_dedup, //n_reads_dedup,
            mapq:       jxn.max_min_mapq,
            divergence: jxn.min_max_divergence,

            jxn_fail:     jxn.jxn_failure_flag,
            aln_fail:     jxn.aln_failure_flag,
            all_chimeric: (jxn.any_was_not_chimeric == 0) as u8,

            mosaic: false,
            vaf: 0.0,

            qnames: get_sorted_qnames_str(&jxn.qnames),
        });
        w.ctrs.increment(N_OUTPUT_JXNS_HF3);
    }
    Ok(())
}

/// Load truth-set VCF as generated by benchmark::align+digest.
fn load_vcf_jxns(
    w: &mut Workflow, 
    tool: &mut ComparisonTool, 
    sv_caller: &str,
    n_input_jxns: &str,
    n_output_jxns: &str,
) -> Result<(), Box<dyn Error>>{
    w.log.print(&format!("loading {} truthset junctions", sv_caller));
    let sv_source = match sv_caller {
        "sniffles" => SvSource::Sniffles,
        _ =>          SvSource::CuteSV,
    };

    // find and open the truth set VCF file
    let suffix = format!("{}.frag_sizes.vcf.gz", sv_caller);
    let filepath = get_file(w, TRUTHSET_DIR, &suffix)?
        .expect(&format!("Missing {} truth set VCF.", sv_caller));
    let mut vcf = bcf::Reader::from_path(filepath)?;

    // process junction lines, as returned by `digest_sv_alleles`
    for result in vcf.records() {
        let jxn = result?;
        w.ctrs.increment(n_input_jxns);

        // unpack the initial encoding
        let alt = get_vcf_alt(&jxn)?;
        let (chrom_1, mut pos1_1) = get_vcf_left_node(&jxn)?;
        let (sv_type, sv_type_vcf) = SvType::from_vcf(&jxn, &chrom_1, alt);
        let (chrom_2, mut pos1_2) = get_vcf_right_node(&jxn, &chrom_1, alt, &sv_type_vcf)?;

        // only continue with primary species canonical chromosomes
        let Some(mut chrom_1) = simplify_chrom_name(
            &chrom_1, tool.truthset_is_composite_genome
        ) else { continue };
        let Some(mut chrom_2) = simplify_chrom_name(
            &chrom_2, tool.truthset_is_composite_genome
        ) else { continue };

        // orient translocation junctions using lexical-sorted chroms
        let mut strands = get_vcf_strand_str(
            &jxn, 
            &sv_source,
            &sv_type_vcf,
            alt,
        )?;
        if chrom_1 > chrom_2 {
            (chrom_1, pos1_1, chrom_2, pos1_2) = 
            (chrom_2, pos1_2, chrom_1, pos1_1);
            strands = BndType::invert_jxn_strands(strands);
        }

        // filter to retain only on-target junctions
        if !sv_is_on_target(
            &chrom_1, pos1_1, &chrom_1, pos1_1, &tool
        ) { continue  }

        // reject SVs in excluded regions
        if sv_is_excluded(
            &chrom_1, pos1_1, &chrom_1, pos1_1, &tool
        ) { continue  }

        // collect additional values
        let sv_len = get_vcf_sv_len(&jxn)?;
        let ref_offset = match sv_type{
            SvType::Del | SvType::Dup => -sv_len,
            _ => sv_len
        };
        let mapq = match sv_caller {
            "sniffles" => jxn.qual() as u8,
            _ => tool.min_sv_mapq, // CuteSv does not report alignment-derived qual; was enforced during calling
        };
        let qnames = get_vcf_qnames(&jxn)?.expect("Missing INFO/RNAMES");
        let (aln_ori, nodes) = 
            AligmmentOrientation::from_type_and_strands(
                &sv_type, &strands, pos1_1, pos1_2, 0
            );
        let is_simple_repeat = tool.simple_repeats.is_simple_repeat(
            &chrom_1, pos1_1, 
            &chrom_2, pos1_2, 
        );

        // commit junction call
        tool.jxn_calls.push(JunctionCall { 
            jxn_id: 0,

            aln_ori,
            // currently unused, too difficult to match HF3 to SNF/CSV without SNF/CSV junction information
            _nodes: nodes,

            sv_type, 
            strands,

            source: sv_source.clone(),

            chrom_1, 
            pos1_1, 
            chrom_2, 
            pos1_2, 

            frag_size:   get_frag_size(&jxn, &tool)?,
            stem_length: get_stem_length(&jxn, &tool)?,

            is_simple_repeat,

            ref_offset,
            jxn_offset: -999,
            sv_size: sv_len,
            jxn_seq: "?".to_string(), // microhomology not available

            n_observed: get_vcf_n_observed(&jxn, &sv_source)?,
            mapq,
            divergence: 0.0,

            jxn_fail: 0,
            aln_fail: 0,
            all_chimeric: 0,

            mosaic: get_vcf_mosaic(&jxn, &sv_source)?,
            vaf:    get_vcf_vaf(&jxn, &sv_source)?,

            qnames: get_sorted_qnames_bytes(qnames),
        });
        w.ctrs.increment(n_output_jxns);
    }
    Ok(())
}

// -----------------------------------------------------------------------------
// write a table of admixed SV/junction calls
// -----------------------------------------------------------------------------
/// Group, i.e., fuzzy match, junctions across algorithms by setting their `jxn_id`.
/// 
/// This version uses a wide tolerance to ensure matching of variably-encoded junctions
/// followed by further grouping of mutually overlapping junctions to ensure that
/// two nearby but different SVs are not grouped together. 
fn fuzzy_match_junctions(
    w: &mut Workflow, 
    tool: &mut ComparisonTool
) {
    w.log.print("grouping junctions");
    let mut jxn_id = 0_u32;
    let mut jxns: Vec<_> = tool.jxn_calls.iter_mut()
        .map(|x| x).collect();

    // fuzzy group by aln_orientation, chrom_1, pos_1
    // this tracks DEL, DUP and INS in one process
    // use a wide tolerance to ensure matching of variably-encoded junctions
    jxns.sort_unstable_by_key(|jxn| (
        jxn.aln_ori.clone(), jxn.chrom_1.clone(), jxn.pos1_1
    ));
    for jxns in jxns.chunk_by_mut(|a, b|{
        a.aln_ori == b.aln_ori && a.chrom_1 == b.chrom_1 && 
        b.pos1_1 - a.pos1_1 <= tool.breakpoint_tolerance
    }){
        // fuzzy group by chrom_2, pos_2
        jxns.sort_unstable_by_key(|jxn| (
            jxn.chrom_2.clone(), jxn.pos1_2
        ));
        for jxns in jxns.chunk_by_mut(|a, b|{
            a.chrom_2 == b.chrom_2 && 
            b.pos1_2 - a.pos1_2 <= tool.breakpoint_tolerance
        }){
            // parse junctions into groups with mutually overlapping members
            let mut jxn_groups: Vec<Vec<usize>> = Vec::new();
            if jxns.len() == 1 || jxns[0].aln_ori.is_translocation() {
                jxn_groups.push((0..jxns.len()).collect());
            } else {
                jxns.sort_unstable_by_key(|j| (j.pos1_1, j.pos1_2));
                let mut current_group = vec![0];
                let mut current_max_end = jxns[0].pos1_2;
                for i0 in 1..jxns.len() {
                    if jxns[i0].pos1_1 <= current_max_end + tool.overlap_tolerance {
                        current_group.push(i0);
                        if jxns[i0].pos1_2 > current_max_end {
                            current_max_end = jxns[i0].pos1_2;
                        }
                    } else {
                        jxn_groups.push(current_group);
                        current_group = vec![i0];
                        current_max_end = jxns[i0].pos1_2;
                    }
                }
                jxn_groups.push(current_group);
            }

            // commit the overlap groups with quality assessments
            for jxn_group in jxn_groups {
                // set a shared id on all fuzzy-matched junctions in a group            
                jxn_id += 1;
                for i0 in jxn_group {
                    jxns[i0].jxn_id = jxn_id;
                }
            }
        }
    }  
}

// -----------------------------------------------------------------------------
// write a table of admixed SV/junction calls
// -----------------------------------------------------------------------------
fn write_admixed_calls(w: &mut Workflow, tool: &mut ComparisonTool){
    w.log.print("sorting and writing admixed calls");
    // as per write_aggregated_calls, an algorithm can have >1 call
    // report all in the admixed table, in order of decreasing evidence by algorithm
    tool.jxn_calls.sort_unstable_by_key(|jxn| 
        (jxn.jxn_id, jxn.source.clone(), -(jxn.n_observed as i16))
    );
    let csv = OutputCsv::open_env(&mut w.cfg, BENCHMARK_ADMIXED_CALLS, None);
    csv.serialize_all::<JunctionCall>(&tool.jxn_calls);
}

// -----------------------------------------------------------------------------
// write a table of SV/junction calls aggregated by junction group
// -----------------------------------------------------------------------------
fn write_aggregated_calls(w: &mut Workflow, tool: &mut ComparisonTool){
    w.log.print("sorting and writing aggregated calls");
    let mut jxn_calls: Vec<JunctionCallCollapsed> = Vec::new();
    for jxns in tool.jxn_calls.chunk_by(|a, b| {
        a.jxn_id == b.jxn_id
    }) {

        // determine which algorithms called the grouped junction
        // due to grouping differences between the initial callers and this script,
        // it is possible for an algorithm to have more than one call per output group
        let mut by_algo: FxHashMap<SvSource, Vec<&JunctionCall>> = FxHashMap::default();
        let mut qnames: FxHashSet::<String> = FxHashSet::default();
        for jxn in jxns.into_iter() {
            for qname in jxn.qnames.split(','){
                qnames.insert(qname.to_string());
            }
            by_algo
                .entry(jxn.source.clone())
                .or_insert_with(Vec::new)
                .push(jxn);
        }

        // for the single line table, keep the algorithm call with max n_observed
        for jxns in by_algo.values_mut() {
            if jxns.len() > 1 {
                if let Some((arg_max_i, _)) = jxns
                    .iter()
                    .enumerate()
                    .max_by_key(|(_, jxn)| jxn.n_observed)
                {
                    jxns.swap(0, arg_max_i);
                    jxns.truncate(1);
                }
            }
        }

        // assign a reference junction in priority HF3 > Sniffles > CuteSV
        let ref_jxn = if let Some(jxns) = by_algo.get(&SvSource::HiFiRe3) {
            jxns[0]
        } else if let Some(jxns) = by_algo.get(&SvSource::Sniffles) {
            jxns[0]
        } else if let Some(jxns) = by_algo.get(&SvSource::CuteSV) {
            jxns[0]
        } else { continue };

        // collect additional values in an algorithmic fashion
        let mut frag_size_hf3 = 0;
        let mut frag_size_vcf = 0;
        let mut is_simple_repeat = false;
        let mut min_mapq = u8::MAX;
        let mut mosaic = false;
        let mut vaf = 0.0;
        let mut algorithms = 0_u8;
        let hf3 = if let Some(jxns) = by_algo.get(&SvSource::HiFiRe3) {
            frag_size_hf3 = jxns[0].frag_size;
            is_simple_repeat |= jxns[0].is_simple_repeat;
            min_mapq = min_mapq.min(jxns[0].mapq);
            algorithms |= AlgorithmOutcomes::HiFiRe3 as u8;
            jxns.iter().map(|j| j.n_observed).sum()
        } else { 0 };
        let csv = if let Some(jxns) = by_algo.get(&SvSource::CuteSV) {
            frag_size_vcf = jxns[0].frag_size;
            is_simple_repeat |= jxns[0].is_simple_repeat;
            min_mapq = min_mapq.min(jxns[0].mapq);
            vaf = jxns[0].vaf; // unless overridden by Sniffles
            algorithms |= AlgorithmOutcomes::CuteSV as u8;
            jxns.iter().map(|j| j.n_observed).sum()
        } else { 0 };
        let snf = if let Some(jxns) = by_algo.get(&SvSource::Sniffles) {
            frag_size_vcf = jxns[0].frag_size; 
            is_simple_repeat |= jxns[0].is_simple_repeat;
            min_mapq = min_mapq.min(jxns[0].mapq);
            mosaic = jxns[0].mosaic;
            vaf = jxns[0].vaf;
            algorithms |= AlgorithmOutcomes::Sniffles as u8;
            jxns.iter().map(|j| j.n_observed).sum()
        } else { 0 };

        // filter the list of aggregated junctions (admixed junctions retain more)
        if hf3 < tool.min_n_observed && 
           snf < tool.min_n_observed && 
           csv < tool.min_n_observed { continue }
        if ref_jxn.sv_size.unsigned_abs() < tool.min_sv_len  { continue }
        if min_mapq < tool.min_sv_mapq { continue }

        jxn_calls.push(JunctionCallCollapsed { 
            jxn_id:         ref_jxn.jxn_id, 

            aln_ori:        ref_jxn.aln_ori.clone(), 
            // nodes:          ref_jxn.nodes.clone(), 

            sv_type:        ref_jxn.sv_type.clone(), 
            strands:        ref_jxn.strands.clone(), 

            n_algorithms:   by_algo.len() as u8, 
            algorithms,
            hf3, 
            snf, 
            csv, 

            chrom_1:        ref_jxn.chrom_1.clone(), 
            pos1_1:         ref_jxn.pos1_1, 
            chrom_2:        ref_jxn.chrom_2.clone(), 
            pos1_2:         ref_jxn.pos1_2, 
 
            frag_size_hf3, 
            frag_size_vcf, 

            is_simple_repeat,
            
            ref_offset: ref_jxn.ref_offset,
            jxn_offset: ref_jxn.jxn_offset,
            sv_size:    ref_jxn.sv_size,
            jxn_seq:    ref_jxn.jxn_seq.clone(), 

            min_mapq, 
            divergence: ref_jxn.divergence, 

            jxn_fail:     ref_jxn.jxn_fail, 
            aln_fail:     ref_jxn.aln_fail, 
            all_chimeric: ref_jxn.all_chimeric, 

            mosaic, 
            vaf, 

            qnames: qnames.into_iter().collect::<Vec<String>>().join(","),
        });
    }

    jxn_calls.sort_unstable_by_key(|jxn| jxn.jxn_id);
    let csv = OutputCsv::open_env(&mut w.cfg, BENCHMARK_AGGREGATED_CALLS, None);
    csv.serialize_all::<JunctionCallCollapsed>(&jxn_calls);
}

// /// Group, i.e., fuzzy match, junctions across algorithms by setting their `jxn_id`.
// /// 
// /// This version uses tighter matching of breakpoint nodes adjusted by different
// /// encodings of Colinear junctions by the three algorithms. Currently unused
// /// as it is too difficult to match HiFiRe3 junctions to Sniffles2/CuteSV junctions 
// /// without the latter's junction information.
// pub fn fuzzy_match_junctions(
//     w: &mut Workflow, 
//     tool: &mut ComparisonTool
// ) -> i32 {
//     w.log.print("grouping junctions");
//     let mut jxn_id = 0_i32;
//     let mut jxns: Vec<_> = tool.jxn_calls.iter_mut()
//         .map(|x| x).collect();

//     // fuzzy group by aln_orientation, chrom_1, pos_1
//     // this tracks DEL, DUP and INS in one process
//     jxns.sort_unstable_by_key(|jxn| (
//         jxn.aln_ori.clone(), jxn.chrom_1.clone(), jxn.nodes.min_aln5_end3
//     ));
//     for jxns in jxns.chunk_by_mut(|a, b|{
//         a.aln_ori == b.aln_ori && a.chrom_1 == b.chrom_1 && 
//         b.nodes.min_aln5_end3 - a.nodes.max_aln5_end3 <= tool.match_distance
//     }){
//         // fuzzy group by chrom_2, pos_2
//         jxns.sort_unstable_by_key(|jxn| (
//             jxn.chrom_2.clone(), jxn.nodes.min_aln3_end5
//         ));
//         for jxns in jxns.chunk_by_mut(|a, b|{
//             a.chrom_2 == b.chrom_2 && 
//             b.nodes.min_aln3_end5 - a.nodes.max_aln3_end5 <= tool.match_distance
//         }){

//             // keep a junction if any algorithm claims at least min_n_observed reads
//             let max_n_observed = jxns.iter()
//                 .map(|x| x.n_observed)
//                 .max()
//                 .unwrap();

//             // keep a junction if all algorithms said it was larger than min_sv_len
//             let min_sv_size = jxns.iter()
//                 .map(|x| x.sv_size.unsigned_abs())
//                 .min()
//                 .unwrap();

//             // keep a junction if any algorithm said it had high mapq
//             let max_mapq_not_csv = jxns.iter()
//                 .filter_map(|x| {
//                     if x.source == SvSource::CuteSV { None } else { Some(x.mapq) }
//                 })
//                 .max();
//             let max_mapq = if max_mapq_not_csv.is_some() { 
//                 max_mapq_not_csv.unwrap() 
//             } else  { 
//                 tool.min_sv_mapq // CuteSv-only SVs do not have an alignment-based MAPQ
//             };

//             // store junction id as negative if it failed quality
//             let qual_sign = if 
//                max_n_observed >= tool.min_n_observed && 
//                min_sv_size    >= tool.min_sv_len &&
//                max_mapq       >= tool.min_sv_mapq 
//             {  1 } else { -1 };

//             // set a shared id on all fuzzy-matched junctions in a group            
//             jxn_id += 1;
//             let jxn_id_wrk = jxn_id * qual_sign;
//             for jxn in jxns {
//                 jxn.jxn_id = jxn_id_wrk;
//             }
//         }
//     }
//     jxn_id
// }
