#!/bin/bash
#SBATCH --job-name=ebvrun
#SBATCH --time=36:00:00
#SBATCH --mem=180G
#SBATCH --cpus-per-task=10
#SBATCH --output=ebvrun_%A_%a.log
#
# STARsolo alignment of a cohort against a combined host+EBV index (the
# "star_RESCUE" recipe), one sample per array task. Keeps only the small
# EBV artifacts: ebv_only.bam, the EBV rows of the Solo matrix, EBV splice
# junctions and Log.final.out.
#
#   REBVEAL_MANIFEST=/data/ebv/manifest.tsv \
#   REBVEAL_STAR_INDEX=/data/refs/star_host_plus_ebv \
#   REBVEAL_WHITELIST=/data/refs/3M-5pgex-jan-2023.txt \
#   REBVEAL_OUT=/data/ebv/results \
#     sbatch --array=1-12 --account=myacct --partition=general ebv_run_star_rescue.sh
#
# ---------------------------------------------------------------------------
# SITE CONFIGURATION -- environment variables, no edits needed.
#
# Required:
#   REBVEAL_MANIFEST    tab-separated, one sample per line, no header:
#                         <sample> <TAB> <cDNA (R2) FASTQs> <TAB> <barcode (R1) FASTQs>
#                       Several lanes go in one cell, comma-separated, in the
#                       SAME order in both columns. These are the RAW sequencer
#                       FASTQs. Lines starting with # are skipped. Array task N
#                       runs the Nth sample (1-based).
#   REBVEAL_STAR_INDEX  STAR index of host + EBV (never EBV-only).
#   REBVEAL_WHITELIST   10x barcode whitelist matching the chemistry
#                       (5' v3: 3M-5pgex-jan-2023.txt).
#   REBVEAL_OUT         results root. Writes $REBVEAL_OUT/aligned/<sample>/.
#
# Optional:
#   REBVEAL_JUNCTIONS   curated EBV junctions for --sjdbFileChrStartEnd.
#                       Default: the ebv_junctions.tab packaged with rebveal
#                       (V01555.2 coordinates). Set to "none" for an index
#                       whose EBV contig is not V01555.2 (e.g. a multi-strain
#                       reference).
#   REBVEAL_MASK_BED    low-complexity mask BED for the RESULT lines.
#                       Default: the packaged ebv_lowcomplexity_all.bed.
#   REBVEAL_EBV_CONTIG_REGEX  awk regex naming the viral contigs.
#                       Default: EBV|V01555|NC_007605
#   REBVEAL_UMI_LEN     12 (5' v3, default) or 10 (v2). MUST match the chemistry.
#   REBVEAL_SORT_RAM    bytes for --limitBAMsortRAM. Default 40000000000.
#   REBVEAL_STRAIN_REPORT=1  print unique non-EBER reads per viral contig
#                       (STRAIN lines), for multi-strain references.
#   REBVEAL_MODULES     environment modules to load, e.g. "STAR/2.7.11b samtools/1.19".
#                       Leave unset if STAR and samtools are already on PATH.
#   REBVEAL_PYTHON      python with rebveal >= 1.7.0 installed. Default python3.
#   TASK_ID             manifest row when not running under `sbatch --array`.
#
# Account and partition are scheduler options, not script variables: pass
# --account/--partition to sbatch, or export SBATCH_ACCOUNT/SBATCH_PARTITION.
# (#SBATCH lines cannot expand shell variables.)
# ---------------------------------------------------------------------------
#
# CRITICAL LAYOUT: STAR writes to node-local scratch ($TMPDIR). A single sorted BAM is
# hundreds of GB and would blow a home-directory quota. Only small artifacts are copied
# back to $REBVEAL_OUT.
set -uo pipefail

die(){ echo "FATAL: $*" >&2; exit 1; }

: "${REBVEAL_MANIFEST:?REBVEAL_MANIFEST is not set. See the SITE CONFIGURATION block at the top of this script.}"
: "${REBVEAL_STAR_INDEX:?REBVEAL_STAR_INDEX is not set. Point it at a combined host+EBV STAR index.}"
: "${REBVEAL_WHITELIST:?REBVEAL_WHITELIST is not set. Point it at the 10x barcode whitelist for your chemistry.}"
: "${REBVEAL_OUT:?REBVEAL_OUT is not set. Point it at the results directory.}"
T="${SLURM_ARRAY_TASK_ID:-${TASK_ID:-}}"
[ -n "$T" ] || die "no task index. Submit with 'sbatch --array=1-N', or set TASK_ID=<manifest row>."
[ -f "$REBVEAL_MANIFEST" ] || die "manifest not found: $REBVEAL_MANIFEST"
[ -f "$REBVEAL_STAR_INDEX/SA" ] || die "not a STAR index (no SA file): $REBVEAL_STAR_INDEX"
[ -s "$REBVEAL_WHITELIST" ] || die "whitelist not found or empty: $REBVEAL_WHITELIST"

if [ -n "${REBVEAL_MODULES:-}" ]; then
  # shellcheck disable=SC2086
  module load $REBVEAL_MODULES || die "module load failed: $REBVEAL_MODULES"
fi
for tool in STAR samtools gzip; do
  command -v "$tool" >/dev/null 2>&1 \
    || die "$tool is not on PATH. Activate the rebveal conda env or set REBVEAL_MODULES."
done
PY="${REBVEAL_PYTHON:-python3}"
THREADS="${SLURM_CPUS_PER_TASK:-10}"
UMI_LEN="${REBVEAL_UMI_LEN:-12}"   # MUST equal --soloUMIlen and match the whitelist's chemistry.
SORT_RAM="${REBVEAL_SORT_RAM:-40000000000}"
CONTIG_RE="${REBVEAL_EBV_CONTIG_REGEX:-EBV|V01555|NC_007605}"

row=$(awk -v N="$T" '$0 !~ /^#/ && NF {i++; if (i==N) {print; exit}}' "$REBVEAL_MANIFEST")
[ -n "$row" ] || die "manifest $REBVEAL_MANIFEST has no sample at row $T. Check --array against the manifest."
s=$(printf '%s\n' "$row" | cut -f1)
CDNA=$(printf '%s\n' "$row" | cut -f2)
BC=$(printf '%s\n' "$row" | cut -f3)
[ -n "${CDNA:-}" ] && [ -n "${BC:-}" ] \
  || { echo "$s: NO INPUT in manifest row $T (need 3 tab-separated columns) -- pipeline gap, NOT a biological zero" >&2; exit 1; }
case "$CDNA" in *ebv_clean_unmapped*) echo "$s: input is UNMAPPED-DERIVED, refusing" >&2; exit 1 ;; esac

# Assert the VERSION, not the path. rebveal 1.6.0 imports perfectly well but its
# `extract` reads a CELLRANGER BAM, which never stores R1's cDNA (only CR/UR tags
# plus R2) -- so 1.6.0 physically cannot do the recovery STAGE 1 exists to do,
# and its CLI takes different arguments. An importability-only check passes on it.
"$PY" -c "import rebveal.cli" 2>/dev/null \
  || die "rebveal is not importable by '$PY'. Activate the environment it is installed in, or set REBVEAL_PYTHON."
REBVEAL_VER=$("$PY" -c "import rebveal; print(rebveal.__version__)" 2>/dev/null)
"$PY" - "$REBVEAL_VER" <<'PYV' || die "rebveal $REBVEAL_VER < 1.7.0 -- its extract cannot recover R1 cDNA."
import sys
def t(v): return tuple(int(x) for x in v.split(".")[:3])
sys.exit(0 if t(sys.argv[1]) >= (1, 7, 0) else 1)
PYV

packaged(){ "$PY" -c "from importlib.resources import files; print(files('rebveal') / 'reference' / 'rescue' / '$1')"; }
BED="${REBVEAL_MASK_BED:-$(packaged ebv_lowcomplexity_all.bed)}"
[ -s "$BED" ] || die "low-complexity mask BED not found or empty: $BED"
JUNCTIONS="${REBVEAL_JUNCTIONS:-$(packaged ebv_junctions.tab)}"
EXTRA=()
if [ "$JUNCTIONS" != "none" ]; then
  [ -s "$JUNCTIONS" ] || die "junction file not found or empty: $JUNCTIONS (set REBVEAL_JUNCTIONS=none to align without one)"
  EXTRA=(--sjdbFileChrStartEnd "$JUNCTIONS")
fi

# Schedulers usually provision node-local scratch at $TMPDIR. Creating our own
# directory elsewhere on local disk fails on many clusters.
SC="${TMPDIR:-/tmp}/ebvrun_${T}_$$"; mkdir -p "$SC" || die "no node-local scratch at ${TMPDIR:-/tmp}"
echo "scratch=$SC  ($(df -h "$SC" | tail -1 | awk '{print $4}') avail)"
O="$SC/out/"; mkdir -p "$O"
FIN="$REBVEAL_OUT/aligned/$s"; mkdir -p "$FIN" || die "cannot create $FIN"
trap 'rm -rf "$SC"' EXIT
if [ -s "$FIN/ebv_only.bam" ] && [ "$(wc -c < "$FIN/ebv_only.bam")" -gt 1000 ] \
   && samtools quickcheck "$FIN/ebv_only.bam" 2>/dev/null; then
  echo "SKIP $s -- valid BAM already present"; exit 0
fi

# ---- STAGE 1: recover R1's cDNA. DO NOT "SIMPLIFY" THIS AWAY. ----
# 10x 5' R1 is [16 CB][UMI][13bp TSO][cDNA]. On a 150bp R1 that is ~110bp of cDNA per
# read pair. STARsolo reads R1 for CB+UMI ONLY and discards the rest, so pointing
# --readFilesIn at the raw FASTQs aligns R2 alone -- 150 of 261 bases, ~57% of the
# available cDNA. For a target as rare as EBV (single-digit reads/sample) the discarded
# ~43% is plausibly the difference between a signal and a zero, and a zero gets written
# up as biology.
# `rebveal extract` emits a barcode FASTQ + a cDNA FASTQ that stay strictly 1:1 BY RECORD
# POSITION (STARsolo pairs them positionally, NOT by read name), so a pair yielding two
# cDNA records emits its CB+UMI twice. STAR then gets cDNA FIRST, barcode SECOND.
# extract takes ONE r1/r2 pair, so loop per lane and rebuild the comma-separated lists
# STAR natively accepts -- in IDENTICAL order for both files.
IFS=, read -r -a CDNA_IN <<< "$CDNA"
IFS=, read -r -a BC_IN   <<< "$BC"
[ "${#CDNA_IN[@]}" -eq "${#BC_IN[@]}" ] \
  || { echo "$s: ${#CDNA_IN[@]} R2 file(s) vs ${#BC_IN[@]} R1 file(s) -- mates unpaired" >&2; exit 1; }
EX="$SC/extract"; mkdir -p "$EX"
CDNA_X=""; BC_X=""
for i in "${!CDNA_IN[@]}"; do
  LANE="${s}_L${i}"
  for f in "${BC_IN[$i]}" "${CDNA_IN[$i]}"; do
    [ -s "$f" ] || { echo "$s: input FASTQ missing or empty: $f -- pipeline gap, NOT a biological zero" >&2; exit 1; }
  done
  echo "  extracting lane $i (recovering R1 cDNA past the TSO)..."
  "$PY" -m rebveal.cli extract "$LANE" \
    --r1 "${BC_IN[$i]}" --r2 "${CDNA_IN[$i]}" --out-dir "$EX" \
    --umi-len "$UMI_LEN" --threads "$THREADS" \
    || { echo "$s: extract FAILED on lane $i -- pipeline gap, NOT a biological zero" >&2; exit 1; }
  for f in "$EX/${LANE}_R1.fq.gz" "$EX/${LANE}_cdna.fq.gz"; do
    [ -s "$f" ] || { echo "$s: extract wrote no $f -- pipeline gap, NOT a biological zero" >&2; exit 1; }
  done
  CDNA_X="${CDNA_X:+$CDNA_X,}$EX/${LANE}_cdna.fq.gz"
  BC_X="${BC_X:+$BC_X,}$EX/${LANE}_R1.fq.gz"
done

# ---- STAGE 2: align the EXTRACTED reads, cDNA first, barcode second ----
# `gzip -dc`, not `zcat`: BSD/macOS zcat only reads .Z files.
STAR --runThreadN "$THREADS" --genomeDir "$REBVEAL_STAR_INDEX" \
  --readFilesIn "$CDNA_X" "$BC_X" --readFilesCommand gzip -dc \
  --soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen "$UMI_LEN" \
  --soloBarcodeReadLength 0 --soloCBwhitelist "$REBVEAL_WHITELIST" \
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloCellFilter None \
  --soloStrand Reverse --soloFeatures Gene GeneFull SJ \
  --soloMultiMappers Unique EM --soloUMIdedup 1MM_Directional_UMItools \
  --outFilterMultimapNmax 200 --outFilterMismatchNoverLmax 0.10 \
  --outFilterScoreMinOverLread 0.3 --outFilterMatchNminOverLread 0.3 \
  --alignIntronMax 120000 --alignSJoverhangMin 8 --sjdbOverhang 149 ${EXTRA[@]+"${EXTRA[@]}"} \
  --chimSegmentMin 12 --chimJunctionOverhangMin 12 --chimOutType WithinBAM SoftClip \
  --outSAMattributes NH HI AS nM NM CB UB CR UR \
  --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM "$SORT_RAM" --outFileNamePrefix "$O"
STAR_RC=$?
B="${O}Aligned.sortedByCoord.out.bam"

# GATE 2 -- refuse to emit numbers from a run that produced no BAM. Confirm by
# FILE, never by log text alone: a zero is only biological if a real BAM exists.
if grep -qE "FATAL|EXITING because" "${O}Log.out" 2>/dev/null; then
  echo "$s: HARVEST BLOCKED -- STAR exited fatally:" >&2
  grep -A2 "EXITING because" "${O}Log.out" | head -4 >&2
  exit 1
fi
[ "$STAR_RC" -eq 0 ] || { echo "$s: HARVEST BLOCKED -- STAR exit code $STAR_RC" >&2; exit 1; }
if [ ! -s "$B" ] || [ "$(wc -c < "$B")" -le 1000 ] || ! samtools quickcheck "$B"; then
  echo "$s: HARVEST BLOCKED -- no usable BAM. A zero here is a PIPELINE zero, not a biological zero." >&2
  exit 1
fi

samtools index "$B" || die "$s: samtools index failed"
CONTIGS=$(samtools idxstats "$B" | awk -v RE="$CONTIG_RE" '$1 ~ RE && $1 !~ /^\*/{print $1}')
[ -n "$CONTIGS" ] || die "$s: no contig in the index matches /$CONTIG_RE/. Set REBVEAL_EBV_CONTIG_REGEX to your EBV contig name."
# shellcheck disable=SC2086
samtools view -b "$B" $CONTIGS > "$FIN/ebv_only.bam" || die "$s: could not write $FIN/ebv_only.bam"
samtools index "$FIN/ebv_only.bam" || die "$s: could not index $FIN/ebv_only.bam"
cp "${O}Log.final.out" "$FIN/" 2>/dev/null

if [ "${REBVEAL_STRAIN_REPORT:-0}" = "1" ]; then
  # STRAIN TEST for multi-strain references. EBER window excluded on EVERY strain: the
  # precise mask is coordinate-specific to V01555.2, and other assemblies are 7-11kb
  # shorter, so their EBER1 sits elsewhere and leaks past a B95-8 mask.
  samtools view "$FIN/ebv_only.bam" | awk -v S="$s" '
    {nh=1; for(i=12;i<=NF;i++) if($i~/^NH:i:/) nh=substr($i,6)+0
     if(nh!=1) next
     if($4>=6000 && $4<=8000){eb[$3]++; next}
     u[$3]++}
    END{for(c in u) printf "STRAIN\t%s\t%s\tuniq_nonEBER=%d\tEBERwindow=%d\n", S, c, u[c], eb[c]+0
        for(c in eb) if(!(c in u)) printf "STRAIN\t%s\t%s\tuniq_nonEBER=0\tEBERwindow=%d\n", S, c, eb[c]}' | sort
fi

# EBV rows only out of the Solo matrices (full barcodes.tsv is 62 MB/sample -- never copy it)
"$PY" - "$O" "$FIN" <<'PY'
import sys, pathlib
o, fin = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
d = o/"Solo.out"/"GeneFull"/"raw"
if (d/"features.tsv").exists():
    names=[l.split("\t")[0] for l in (d/"features.tsv").read_text().splitlines()]
    ebv={i+1:n for i,n in enumerate(names) if ("EBV" in n or n in
        ("EBV_DEL_region","LMP2A_TRfusion")) or not n.startswith("ENSG")}
    # keep the contiguous viral block at the end
    keep={i:n for i,n in ebv.items() if i > len(names)-400}
    bcs=(d/"barcodes.tsv").read_text().splitlines()
    m=d/"UniqueAndMult-EM.mtx"
    if not m.exists(): m=d/"matrix.mtx"
    with open(m) as fh, open(fin/"ebv_solo.tsv","w") as out:
        fh.readline(); fh.readline(); fh.readline()
        out.write("barcode\tgene\tumi\n")
        for line in fh:
            g,b,v=line.split(); gi=int(g)
            if gi in keep and float(v)>0:
                out.write(f"{bcs[int(b)-1].split('-')[0]}\t{keep[gi]}\t{float(v):g}\n")
sj=o/"SJ.out.tab"
if sj.exists():
    with open(sj) as fh, open(fin/"ebv_sj.tab","w") as out:
        for line in fh:
            c=line.split("\t",1)[0]
            if "EBV" in c or "V01555" in c or "NC_007605" in c: out.write(line)
PY

# ---- masked RESULT lines (EBER 6,629-7,128 excluded; ebv_lowcomplexity_all.bed masked;
#      molecules counted as CBxUMI with read support so singletons can be dropped) ----
for C in $CONTIGS; do
samtools view "$FIN/ebv_only.bam" "$C" 2>/dev/null | awk -v BED="$BED" -v S="$s" -v CT="$C" '
  BEGIN{nb=0; while((getline l < BED)>0){split(l,f,"\t"); if(CT ~ f[1]){lo[nb]=f[2]+1; hi[nb]=f[3]; nb++}}}
  function inmask(p,  i){for(i=0;i<nb;i++) if(p>=lo[i]&&p<=hi[i]) return 1; return 0}
  { tot++
    if(CT ~ /V01555\.2|B95-8/ && $4>=6629 && $4<=7128){eber++; next}
    if(inmask($4)){masked++; next}
    cb="";ub="";nh=1
    for(i=12;i<=NF;i++){
      if($i ~ /^CB:Z:/)cb=substr($i,6)
      if($i ~ /^UB:Z:/)ub=substr($i,6)
      if($i ~ /^NH:i:/)nh=substr($i,6)+0 }
    kept++; POS[$4]=1; if(nh==1) uniq++
    if(cb!=""&&cb!="-"&&ub!=""&&ub!="-"){R[cb"|"ub]++; BCS[cb]=1} }
  END{ np=0;for(p in POS)np++
       m=0;m2=0;for(k in R){m++; if(R[k]>=2)m2++}
       c=0;for(k in BCS)c++
       printf "RESULT\t%s\t%s\treads=%d\tuniq=%d\tEBER=%d\tmasked=%d\tkept=%d\tpos=%d\tmol=%d\tmol_ge2rd=%d\tbc=%d\n",
              S, CT, tot+0, uniq+0, eber+0, masked+0, kept+0, np, m, m2, c }'
done

echo "DONE $s -> $FIN"
ls -la "$FIN" | head
