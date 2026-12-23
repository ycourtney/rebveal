#!/bin/bash
#SBATCH --job-name=percell
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --output=percell_%A_%a.log
#
# Per-barcode x per-UMI EBV molecule table from each sample's ebv_only.bam.
# NOT an alignment job: no STAR, reads existing BAMs only. Run it after
# ebv_run_star_rescue.sh, with the same manifest and REBVEAL_OUT:
#
#   REBVEAL_MANIFEST=/data/ebv/manifest.tsv REBVEAL_OUT=/data/ebv/results \
#     sbatch --array=1-12 --account=myacct --partition=general ebv_percell.sh
#
# ---------------------------------------------------------------------------
# SITE CONFIGURATION -- environment variables, no edits needed.
#
#   REBVEAL_MANIFEST  (required) tab-separated, one sample per line, sample
#                     name in column 1. Lines starting with # are skipped.
#                     Array task N reads the Nth sample (1-based).
#   REBVEAL_OUT       (required) results root. Writes
#                     $REBVEAL_OUT/molecules/<sample>_molecules.tsv
#   REBVEAL_BAM_ROOT  (optional) directory holding <sample>/ebv_only.bam.
#                     Default: $REBVEAL_OUT/aligned (where
#                     ebv_run_star_rescue.sh writes).
#   REBVEAL_MASK_BED  (optional) low-complexity mask BED. Default: the
#                     ebv_lowcomplexity_all.bed packaged with rebveal.
#   REBVEAL_MODULES   (optional) environment modules to load, e.g. "samtools/1.19".
#                     Leave unset if samtools is already on PATH.
#   TASK_ID           (optional) manifest row when not running under
#                     `sbatch --array` (plain bash or another scheduler).
#
# Account and partition are scheduler options, not script variables: pass
# --account/--partition to sbatch, or export SBATCH_ACCOUNT/SBATCH_PARTITION.
# (#SBATCH lines cannot expand shell variables.)
# ---------------------------------------------------------------------------
#
# Masks applied identically to the alignment script's RESULT lines: EBER 6629-7128 on
# V01555.2 excluded, ebv_lowcomplexity_all.bed excluded. Emits read support per molecule so
# the >=2-read floor can be applied downstream (singletons are UMI error at this saturation).
#
# The `strand` column is the ALIGNMENT strand (SAM FLAG 0x10), not the transcript strand.
# The alignment runs --soloStrand Reverse, so the mRNA came from the OPPOSITE strand; the flip
# is applied in rescue_to_rebveal.transcript_strand(). Do not match this column against a GTF
# strand directly.
set -uo pipefail

die(){ echo "FATAL: $*" >&2; exit 1; }

: "${REBVEAL_MANIFEST:?REBVEAL_MANIFEST is not set. Point it at your sample manifest (sample name in column 1).}"
: "${REBVEAL_OUT:?REBVEAL_OUT is not set. Point it at the results directory.}"
T="${SLURM_ARRAY_TASK_ID:-${TASK_ID:-}}"
[ -n "$T" ] || die "no task index. Submit with 'sbatch --array=1-N', or set TASK_ID=<manifest row>."
[ -f "$REBVEAL_MANIFEST" ] || die "manifest not found: $REBVEAL_MANIFEST"

if [ -n "${REBVEAL_MODULES:-}" ]; then
  # shellcheck disable=SC2086
  module load $REBVEAL_MODULES || die "module load failed: $REBVEAL_MODULES"
fi
command -v samtools >/dev/null 2>&1 \
  || die "samtools is not on PATH. Activate the rebveal conda env or set REBVEAL_MODULES."

s=$(awk -F'\t' -v N="$T" '$0 !~ /^#/ && NF {i++; if (i==N) {print $1; exit}}' "$REBVEAL_MANIFEST")
[ -n "$s" ] || die "manifest $REBVEAL_MANIFEST has no sample at row $T. Check --array against the manifest."

BAM_ROOT="${REBVEAL_BAM_ROOT:-$REBVEAL_OUT/aligned}"
B="$BAM_ROOT/$s/ebv_only.bam"
OUT="$REBVEAL_OUT/molecules"
mkdir -p "$OUT" || die "cannot create $OUT"

BED="${REBVEAL_MASK_BED:-}"
if [ -z "$BED" ]; then
  BED=$(python3 -c "from importlib.resources import files; print(files('rebveal') / 'reference' / 'rescue' / 'ebv_lowcomplexity_all.bed')" 2>/dev/null) \
    || die "REBVEAL_MASK_BED is not set and rebveal is not importable to supply the packaged mask."
fi
[ -s "$BED" ] || die "low-complexity mask BED not found or empty: $BED"

# GATE 2 discipline: a zero is only biological if the BAM exists and is >1000 bytes.
if [ ! -s "$B" ] || [ "$(wc -c < "$B")" -lt 1000 ]; then
  echo "$s: NO BAM >1000 bytes at $B -- PIPELINE ZERO, NOT A BIOLOGICAL ZERO" >&2; exit 1
fi

samtools view "$B" | awk -v BED="$BED" -v S="$s" '
BEGIN{
  FS="\t"; OFS="\t"
  nb=0
  while((getline l < BED)>0){ split(l,f,"\t"); mc[nb]=f[1]; lo[nb]=f[2]+1; hi[nb]=f[3]; nb++ }
}
function inmask(c,p,  i){ for(i=0;i<nb;i++) if(mc[i]==c && p>=lo[i] && p<=hi[i]) return 1; return 0 }
{
  ct=$3; pos=$4
  if(ct=="V01555.2" && pos>=6629 && pos<=7128) next        # EBER1: ambient magnet, never evidence
  if(inmask(ct,pos)) next                                   # low-complexity mask
  cb=""; ub=""; nh=1
  for(i=12;i<=NF;i++){
    if($i ~ /^CB:Z:/) cb=substr($i,6)
    else if($i ~ /^UB:Z:/) ub=substr($i,6)
    else if($i ~ /^NH:i:/) nh=substr($i,6)+0
  }
  if(cb==""||cb=="-"||ub==""||ub=="-") next
  k=cb SUBSEP ub SUBSEP ct
  nread[k]++
  if(nh==1) nuniq[k]++
  # $2 is the SAM FLAG. 0x10 set => the read aligned to the minus strand. This used to read
  # and(flg,16) with `flg` never assigned, so every molecule came out "+" and the downstream
  # BART-vs-BALF split (exact antisense overlaps at 153-161 kb) silently collapsed.
  # Bit 0x10 is tested arithmetically: and() is a gawk extension that mawk and BSD awk lack.
  if(!(k in ctg)){ ctg[k]=ct; firstpos[k]=pos; strand[k]=((int($2/16)%2)?"-":"+") }
  pk=k SUBSEP ct SUBSEP pos
  if(!(pk in seenpos)){ seenpos[pk]=1; npos[k]++ }
}
END{
  print "sample","barcode","umi","contig","pos","strand","n_reads","n_uniq_reads","n_distinct_pos"
  for(k in nread){
    split(k,a,SUBSEP)
    print S, a[1], a[2], a[3], firstpos[k], strand[k], nread[k], nuniq[k]+0, npos[k]
  }
}' > "$OUT/${s}_molecules.tsv" || die "$s: samtools/awk failed -- PIPELINE failure, not a biological zero"

n=$(( $(wc -l < "$OUT/${s}_molecules.tsv") - 1 ))
echo "OK $s molecules=$n file=$OUT/${s}_molecules.tsv"
