# action:
#     set environment variables for benchmarking truthset comparison

# Hf3 identifiers
export HF3_SAMPLE_NAME=`basename $HF3_SAMPLE_DIR`
export HF3_SAMPLE_IDENTIFIER=${HF3_SAMPLE_NAME}.analysis
export HF3_SAMPLE_PREFIX=${HF3_SAMPLE_DIR}/${HF3_SAMPLE_IDENTIFIER}

# truthset identifiers
export TRUTHSET_NAME=`basename $TRUTHSET_DIR`
export TRUTHSET_IDENTIFIER=${TRUTHSET_NAME}.benchmark
export TRUTHSET_PREFIX=${TRUTHSET_DIR}/${TRUTHSET_IDENTIFIER}

# SV benchmark inputs
export SV_SAMPLES_FILE=${HF3_SAMPLE_PREFIX}.sv_samples.txt
export ANALYSIS_CHROMS_FILE=${HF3_SAMPLE_PREFIX}.chroms.txt
export SV_FINAL_JUNCTIONS_FILE_1=${HF3_SAMPLE_PREFIX}.final_junctions_1.txt.bgz
export TRUTHSET_SNIFFLES_VCF=${TRUTHSET_PREFIX}.sniffles.frag_sizes.vcf.gz
export TRUTHSET_CUTESV_VCF=${TRUTHSET_PREFIX}.cutesv.frag_sizes.vcf.gz

# SV benchmark outputs
export BENCHMARK_ADMIXED_CALLS=${BENCHMARK_PREFIX}.admixed_calls.txt
export BENCHMARK_AGGREGATED_CALLS=${BENCHMARK_PREFIX}.aggregated_calls.txt
