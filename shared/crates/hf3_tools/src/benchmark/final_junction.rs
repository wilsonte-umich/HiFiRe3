//! Final junction handling during benchmarking.

// imports
use genomex::sam::junction::JunctionType;
use crate::{junctions::FinalJunction, tools::compare_sv_calls::ComparisonTool};
use super::*;

/// Convert a HiFiRe3 chrom index into a non-composite canonical chrom name.
pub fn hf3_chrom_index_to_name(
    chrom_index1: u8, 
    tool: &ComparisonTool, 
) -> Option<String> {
    simplify_chrom_name(
        &tool.chroms.rev_index[&chrom_index1], 
        tool.is_composite_genome
    )
}

/// Adjust previously extracted HiFiRe3 junction metadata for best comparison to
/// Sniffles and CuteSv VCF encoding. Note that Sniffles and CuteSv encoding are 
/// NOT the same. 
pub fn adjust_hf3_jxn(
    jxn: &FinalJunction,
    chrom_1: &mut String,
    pos1_1:  &mut u32,
    chrom_2: &mut String,
    pos1_2:  &mut u32,
    strands: &mut String, // as +- (DEL), -+ (DUP), ++ (INVF), -- (INVR)
) -> (i32, i32, i32) {
    // HiFiRe3 and VCF both sort same-chrom junctions by position
    // but breakpoint assignments differ.       
    let ref_offset:       i32; // the span on reference jumped by the junction   
    let jxn_offset_wrk:   i32; // the span on the query read jumped by the junction
    let mut match_offset: i32 = 0;
    match jxn.jxn_type {
        // DEL (+-)
        x if x == JunctionType::Deletion as u8 => {
            // -----MMM-----
            // -----MMM~~~~~~~MMM-----
            // H      1       2
            // S      1      2        H=HiFiRe3, S=Sniffles, empirically derived
            // -----|-----
            // -----~~~~~~~-----
            // H   1       2
            // S   1      2
            ref_offset = *pos1_2 as i32 - *pos1_1 as i32 - 1; // a positive number
            jxn_offset_wrk = jxn.offset as i32;
            match_offset = if ref_offset.abs() < jxn_offset_wrk.abs() {
                -ref_offset // a large insertion in a small ref del
            } else {
                jxn_offset_wrk // a large ref dup with a small microhomology 
            };
        },
        // DUP (-+)
        x if x == JunctionType::Duplication as u8 => {
            // -----MMM~~~~~~MMM~~~~~~MMM-----
            // -----MMM~~~~~~MMM-----
            // H    1          2
            // S   1           2
            // -----~~~~~~~|~~~~~~~-----
            // -----~~~~~~~-----
            // H    1     2
            // S   1      2
            ref_offset = *pos1_1 as i32 - *pos1_2 as i32 - 1; // a negative number
            jxn_offset_wrk = jxn.offset as i32;
            match_offset = if ref_offset.abs() < jxn_offset_wrk.abs() {
                ref_offset // a large insertion in a small ref dup, e.g., a target-site duplication
            } else {
                jxn_offset_wrk // a large ref dup with a small microhomology 
            };
        },
        // INV-F (++)
        x if x == JunctionType::Inversion as u8 && jxn.strand_index0_1 == 0 => {
            // -----MMM7654321
            // -----MMM1234567mmm-----
            // H      1         2
            // S      1         2     
            // -----7654321
            // -----1234567-----
            // H   1      2
            // S   1      2
            ref_offset = *pos1_1 as i32 - *pos1_2 as i32; // a negative number
            jxn_offset_wrk = 0;
        },
        // INV-R (--)
        x if x == JunctionType::Inversion as u8 && jxn.strand_index0_1 == 1 => {
            //         7654321MMM-----
            // -----mmm1234567MMM-----
            // H    1         2
            // V   1         2
            //      7654321-----
            // -----1234567-----
            // H    1      2
            // V   1      2
            ref_offset = *pos1_1 as i32 - *pos1_2 as i32 - 1; // a negative number
            jxn_offset_wrk = 0;
        },
        // TRANS - orient junctions using lexical-sorted chroms
        _ => {
            // TODO: adjust positions for microhomologies?
            if chrom_1 > chrom_2 {
                (*chrom_1, *pos1_1, *chrom_2, *pos1_2) = 
                (chrom_2.clone(), pos1_2.clone(), chrom_1.clone(), pos1_1.clone());
                *strands = match strands.as_str() {
                    "-+" => "+-".to_string(),
                    "+-" => "-+".to_string(),
                    _ => strands.clone() // INV types do not invert, they are the same regardless of node order
                }
            }
            ref_offset = -999_999_999;
            jxn_offset_wrk = 0;
        },
    } 
    let sv_size = jxn_offset_wrk - ref_offset; // positive for all but net deletion
    (match_offset, ref_offset, sv_size)
}
