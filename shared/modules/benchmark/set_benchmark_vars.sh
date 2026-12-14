# action:
#     set environment variables for performing benchmarking

# benchmark identifiers
export BENCHMARK_IDENTIFIER=${DATA_NAME}.benchmark
export BENCHMARK_PREFIX=${TASK_DIR}/${BENCHMARK_IDENTIFIER}

# SV benchmark output
export BENCHMARK_BAM=${BENCHMARK_PREFIX}.coordinate.bam
export SNIFFLES_VCF=${BENCHMARK_PREFIX}.sniffles.vcf.gz
export SNIFFLES_FRAGSIZES_VCF=${BENCHMARK_PREFIX}.sniffles.frag_sizes.vcf.gz
export CUTESV_VCF_TMP=${BENCHMARK_PREFIX}.cutesv.vcf
export CUTESV_VCF=${BENCHMARK_PREFIX}.cutesv.vcf.gz
export CUTESV_FRAGSIZES_VCF=${BENCHMARK_PREFIX}.cutesv.frag_sizes.vcf.gz
