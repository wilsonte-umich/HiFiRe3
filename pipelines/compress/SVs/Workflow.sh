#!/bin/bash

# check the genome installation and prepare it if necessary
runWorkflowStep 1 check_genome $MODULES_DIR/genome/check_genome.sh

# set derivative environment variables and file paths
source $MODULES_DIR/rust/set_rust_vars.sh
source $MODULES_DIR/genome/set_genome_vars.sh
source $MODULES_DIR/align/set_alignment_vars.sh
source $MODULES_DIR/REs/set_re_vars.sh
source $MODULES_DIR/library/set_library_vars.sh
source $MODULES_DIR/analyze/set_analysis_vars.sh

# run SV compression
runWorkflowStep 2 compress compress_svs.sh

# clean up
rm -fr $TMP_DIR_WRK_SMALL
rm -fr $TMP_DIR_WRK_SHM
