/// Support for masking SVs with one or two breakpoints in simple repeats, which 
/// are error prone regarding breakpoint placement and (micro)homology assessment 
/// and thus impair breakpoint matching.

// imports
use std::cmp::Ordering;
use rustc_hash::FxHashMap;
use serde::Deserialize;
use mdi::InputCsv;
use genomex::genome::Chroms;
use genomex::sam::SamRecord;

/// Structure for collecting simple repeat spans collapsed from RepeatMasker and
/// TandemRepeatFinder.
#[derive(PartialEq, Eq, PartialOrd, Ord, Clone, Copy)]
pub struct SimpleRepeat {
    pub start0: u32,  // 0-based, inclusive
    pub end1:   u32,  // 0-based, exclusive (open interval)
}

/// Structure for loading RepeatMasker simple repeats from BED.
#[derive(Deserialize)]
struct RmskRecord {
    pub chrom:  String,
    pub start0: u32,  // 0-based, inclusive
    pub end1:   u32,  // 0-based, exclusive (open interval)
    pub _unit:  String,
}

/// Structure for loading TandemRepeatFinder simple repeats from BED.
#[derive(Deserialize)]
struct TrfRecord {
    pub chrom:  String,
    pub start0: u32,  // 0-based, inclusive
    pub end1:   u32,  // 0-based, exclusive (open interval)
    pub _period:      String,
    pub _copy_number: String,
}

/// Junction SimpleRepeats is a searchable collection of simple repeat spans 
/// collapsed from two methods - RepeatMasker simple_repeat annotation, and 
/// TandemRepeatFinder - subject to mininum length and repeat padding options.
pub struct SimpleRepeats {
    suppress_simple_repeats: bool,
    simple_repeat_padding:   u32,
    repeats: FxHashMap<String, Vec<SimpleRepeat>>,
}
impl SimpleRepeats {

    /// Fill the RepeatMasker and TandemRepeatFinder simple repeat spans over
    /// an entire genome (since SVs might span more than one chromosome).
    pub fn new(
        suppress_simple_repeats: bool,
        rmsk_simple_repeats_bed: &str,
        trf_simple_repeats_bed:  &str,
        min_simple_repeat_len:   u32,
        simple_repeat_padding:   u32,
    ) -> Self {
        let mut repeats_in:  FxHashMap<String, Vec<SimpleRepeat>> = FxHashMap::default();
        let mut repeats_out: FxHashMap<String, Vec<SimpleRepeat>> = FxHashMap::default();
        if !suppress_simple_repeats {
            return SimpleRepeats{
                suppress_simple_repeats, 
                simple_repeat_padding, 
                repeats: repeats_out,
            }
        }

        // further load simple repeats called by RepeatMasker ...  
        let mut bed= InputCsv::open_file(rmsk_simple_repeats_bed, b'\t', false);
        for result in bed.deserialize::<RmskRecord>() {
            let record = result.expect("Could not extract record from RMSK row.");
            if record.end1 - record.start0 < min_simple_repeat_len { continue }
            repeats_in.entry(record.chrom)
                .or_insert_with(|| Vec::with_capacity(1_000_000))
                .push(
                    SimpleRepeat { start0: record.start0, end1: record.end1 }
                );
        }

        // ... and also by Tandem Repeat finder 
        // !! TODO: at present, this input file must be created manually from UCSC !!
        let path = std::path::Path::new(trf_simple_repeats_bed);
        if path.exists(){
            let mut bed= InputCsv::open_file(trf_simple_repeats_bed, b'\t', false);
            for result in bed.deserialize::<TrfRecord>() {
                let record = result.expect("Could not extract record from TRF row.");
                if record.end1 - record.start0 < min_simple_repeat_len { continue }
                repeats_in.entry(record.chrom)
                    .or_insert_with(|| Vec::with_capacity(1_000_000))
                    .push(
                        SimpleRepeat { start0: record.start0, end1: record.end1 }
                    );
            }
        }

        // sort and collapse the two types of entries together for binary search
        for (chrom, repeats_in) in &mut repeats_in {
            repeats_out.insert(chrom.clone(), Vec::with_capacity(repeats_in.len()));
            let repeats_out = repeats_out.get_mut(chrom).unwrap();
            repeats_in.sort_unstable();
            for repeat_in in repeats_in {
                match repeats_out.last_mut() {
                    Some(last_out) if repeat_in.start0 <= last_out.end1 => {
                        last_out.end1 = last_out.end1.max(repeat_in.end1);
                    }
                    _ => repeats_out.push(*repeat_in),
                }
            }
        }
        SimpleRepeats{
            suppress_simple_repeats, 
            simple_repeat_padding, 
            repeats: repeats_out,
        }
    }

    /// Use a binary search to determine if an SV junction's breakpoint 
    /// position overlaps a padded simple repeat.
    fn binary_search(&self, chrom: &str, pos1: u32) -> bool {
        let Some(repeats) = self.repeats.get(chrom) else { 
            return false;
        };
        let end1 = pos1 + self.simple_repeat_padding;
        let start0 = pos1.saturating_sub(self.simple_repeat_padding);
        let result = repeats.binary_search_by(|repeat| {
            if repeat.end1 <= start0 {
                Ordering::Less
            } else if repeat.start0 >= end1 {
                Ordering::Greater
            } else {
                Ordering::Equal
            }
        });
        result.is_ok()
    }

    /// Use a binary search to determine if either of an SV junction's breakpoint
    /// positions overlap a padded simple repeat, starting from chrom and pos.
    pub fn is_simple_repeat(
        &self, 
        chrom_1: &str, pos1_1: u32,
        chrom_2: &str, pos1_2: u32,
    ) -> bool {
        if !self.suppress_simple_repeats { return false };
        self.binary_search(chrom_1, pos1_1) || 
        self.binary_search(chrom_2, pos1_2)
    }

    /// Use a binary search to determine if either of an SV junction's breakpoint
    /// positions overlap a padded simple repeat, starting from isize nodes.
    pub fn is_simple_repeat_nodes(
        &self, 
        node_1: isize,
        node_2: isize,
        chroms:  &Chroms,
    ) -> bool {
        if !self.suppress_simple_repeats { return false };
        let (chrom_1, _, pos1_1, _) = SamRecord::unpack_signed_node(node_1, chroms);
        let (chrom_2, _, pos1_2, _) = SamRecord::unpack_signed_node(node_2, chroms);
        self.is_simple_repeat(&chrom_1, pos1_1, &chrom_2, pos1_2)
    }
}
