#!/bin/bash
# GATE 1 of 2 -- PRE-SUBMIT. usage: ebv_validate.sh <script.sh> && sbatch <script.sh>
F="$1"; [ -f "$F" ] || { echo "no such script: $F"; exit 2; }
fail=0
req(){ grep -q -- "$1" "$F" || { echo "  VIOLATION: missing $1  ($2)"; fail=1; }; }
ban(){ grep -q -- "$1" "$F" && { echo "  VIOLATION: found $1  ($2)"; fail=1; }; }
echo "PRE-SUBMIT: $F"
grep -qE "star_hg38_ebv_FIXED|star_RESCUE" "$F" \
  || { echo "  VIOLATION: index must be star_hg38_ebv_FIXED or star_RESCUE (original GTF shifts gene names ~114kb rightward)"; fail=1; }
req "soloStrand Reverse"         "Unstranded credits BART reads to lytic ORFs"
req "sjdbFileChrStartEnd"        "without curated junctions latency needs an 8bp de novo anchor"
req "soloMultiMappers Unique EM" "W-repeat reads are multi-gene and get dropped"
req "1MM_Directional_UMItools"   "1MM_CR under-collapses at 99.4% saturation"
ban "alignSJoverhangMin 2[0-9]"  "raising the anchor without annotated junctions LOSES sensitivity"
ban "outFilterScoreMinOverLread 0.[5-9]" "length cuts discard genuine short EBV-unique fragments"
req "ebv_lowcomplexity"          "4.79% of V01555.2 and 20.8% of EBV_DEL are unassignable"
req "6629"                       "EBER 6,629-7,128 is an ambient magnet, never evidence"
# CB/UB vs sort type are mutually exclusive in STAR (STAR exits with a fatal PARAMETERS error)
if grep -qE "outSAMattributes.*CB|outSAMattributes.*UB" "$F"; then
  grep -q "BAM SortedByCoordinate" "$F" \
    || { echo "  VIOLATION: CB/UB in outSAMattributes REQUIRES SortedByCoordinate (STAR fatal)"; fail=1; }
else
  grep -q "BAM Unsorted" "$F" || echo "  WARN: no CB/UB requested -- Unsorted is cheaper on multi-TB runs"
fi
# STARsolo mate order: cDNA first, barcode second (verified against a real STAR Log.out)
if grep -q "readFilesIn" "$F"; then
  grep -qE 'readFilesIn +\$CDNA +\$BC|readFilesIn +\$R2 +\$R1' "$F" \
    || echo "  WARN: confirm mate order is cDNA FIRST, barcode SECOND"
fi
grep -qE "ge2rd|>=2|reads_per|singleton" "$F" || echo "  WARN: no read-support filter -- singletons are UMI error"
[ "$fail" -eq 0 ] && echo "  PASS" || echo "  FAILED -- do not submit"
exit $fail
