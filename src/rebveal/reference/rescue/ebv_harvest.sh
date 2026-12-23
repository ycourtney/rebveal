#!/bin/bash
# GATE 2 of 2 -- POST-RUN. Refuses to report numbers from a run that did not produce output.
# usage: ebv_harvest.sh <outdir> [<logfile>]
D="$1"; L="$2"
echo "POST-RUN: $D"
if [ -n "$L" ] && [ -f "$L" ]; then
  grep -qE "FATAL|EXITING because" "$L" && { echo "  ABORT: STAR exited fatally. Any RESULT line in this log is a LIE."
    grep -A2 "EXITING because" "$L" | head -4; exit 1; }
fi
ok=0
for f in "$D"/Aligned.out.bam "$D"/Aligned.sortedByCoord.out.bam "$D"/ebv_only.bam "$D"/ebv.bam; do
  # `wc -c` rather than GNU-only `stat -c%s`, so this also runs on macOS/BSD.
  [ -s "$f" ] && n=$(wc -c < "$f" | tr -d ' ') && [ "$n" -gt 1000 ] && { echo "  BAM OK: $f ($n bytes)"; ok=1; }
done
[ "$ok" -eq 0 ] && { echo "  ABORT: no BAM >1000 bytes. A zero here is a PIPELINE zero, not a biological zero."; exit 1; }
S=$(ls -d "$D"/Solo.out/GeneFull/raw 2>/dev/null | head -1)
[ -n "$S" ] && [ -s "$S/matrix.mtx" ] && echo "  Solo OK: $(sed -n 3p "$S/matrix.mtx")" || echo "  WARN: no GeneFull/raw matrix"
echo "  SAFE TO REPORT"
