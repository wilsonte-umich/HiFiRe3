# working variables
TABIX="tabix --threads $N_CPU"

echo "aggressively merging SVs to suppress false singletons"
${HF3_TOOLS_BIN} compress_svs
checkPipe

echo "indexing compressed junctions by breakpoint 1"
$TABIX --sequence 1 --begin 2 --end 2 $SV_COMPRESSED_JUNCTIONS_FILE_1
checkPipe
echo "indexing compressed junctions by breakpoint 2"
$TABIX --sequence 4 --begin 5 --end 5 $SV_COMPRESSED_JUNCTIONS_FILE_2
checkPipe

echo "done"
