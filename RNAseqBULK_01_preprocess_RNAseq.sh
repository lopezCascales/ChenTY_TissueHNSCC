#!/usr/bin/env bash
##########################################################################
# Bulk RNA-seq preprocessing — Patient PBMC (T31, T34, T96)
# Paired-end, 2 lanes per sample (L8 + L3, distinct flowcells)
#
# Genome : Homo_sapiens.GRCh38.dna.primary_assembly.fa (Ensembl)
# GTF    : Homo_sapiens.GRCh38.109.gtf
#
# Steps
#   0. MD5 integrity check (Novogene MD5.txt)
#   1. FastQC on raw reads (+ optional fastp trimming)
#   2. STAR genome index (built once)
#   3. STAR alignment: both lanes of a sample in ONE run (comma-separated),
#      one read group per lane -> sorted BAM + ReadsPerGene (GeneCounts)
#   4. Gene annotation table from the GTF (gene_id / gene_name / biotype)
#   5. Library strandedness check from ReadsPerGene
#   6. Bigwigs (CPM, MAPQ>=10), per sample and merged A+B replicates,
#      strand-specific only if the library is stranded
#   7. MultiQC report
#   8. DESeq2 (calls 02_deseq2_analysis.R)
#
# Tools (once, no conda / no root needed):
#   bash 00_install_tools.sh        -> installs into ~/rnaseq_tools
#   The pipeline loads ~/rnaseq_tools/env.sh automatically (RNASEQ_TOOLS=... to change).
#
# Run:
#   bash 01_preprocess_RNAseq.sh
#   THREADS=16 TRIM=1 bash 01_preprocess_RNAseq.sh      # options via env vars
#
# Re-running is safe: finished steps are skipped (marker/output files).
##########################################################################
set -euo pipefail

#### ---- Settings --------------------------------------------------------
BASE=${RNASEQ_BASE:-/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing}
FA=$BASE/Homo_sapiens.GRCh38.dna.primary_assembly.fa
GTF=$BASE/Homo_sapiens.GRCh38.109.gtf
IDX=$BASE/STAR_index_GRCh38_109
OUT=$BASE/analysis
RSCRIPT_DE=${RNASEQ_RSCRIPT:-$(dirname "$(readlink -f "$0")")/02_deseq2_analysis.R}

TOOLS=${RNASEQ_TOOLS:-$HOME/rnaseq_tools}
[[ -f $TOOLS/env.sh ]] && source "$TOOLS/env.sh"

THREADS=${THREADS:-20}
TRIM=${TRIM:-0}          # 1 = adapter/quality trimming with fastp before STAR (STAR soft-clips, so 0 is usually fine)
SPARSE=${SPARSE:-1}      # STAR --genomeSAsparseD: 1 = full index (~32 GB RAM); 2 = sparse (~18 GB RAM, slightly slower)
BIGWIG=${BIGWIG:-1}      # 1 = make bigwigs
RUN_DESEQ=${RUN_DESEQ:-1}
BAMSORT_RAM=${BAMSORT_RAM:-30000000000}   # bytes for STAR BAM sorting

mkdir -p "$OUT"/{00_md5,01_qc/fastqc,01_qc/fastp,01_trimmed,02_star,03_bigwig/samples,03_bigwig/merged_AB,03_bigwig/merged_bams}
exec > >(tee -a "$OUT/pipeline.log") 2>&1
echo "=== Pipeline start: $(date) | data=$BASE | threads=$THREADS trim=$TRIM sparse=$SPARSE ==="

# Required tools
for tool in STAR samtools; do
    command -v $tool >/dev/null || { echo "ERROR: $tool not found (run 00_install_tools.sh)"; exit 1; }
done
[[ $RUN_DESEQ == 1 ]] && { command -v Rscript >/dev/null || { echo "ERROR: Rscript not found"; exit 1; }; }
[[ $TRIM == 1 ]]      && { command -v fastp   >/dev/null || { echo "ERROR: fastp not found (TRIM=1)"; exit 1; }; }
# Optional tools: the step is skipped with a warning if missing
HAS_FASTQC=1;  command -v fastqc  >/dev/null || { HAS_FASTQC=0;  echo "WARNING: fastqc not found -> FastQC step skipped"; }
HAS_MULTIQC=1; command -v multiqc >/dev/null || { HAS_MULTIQC=0; echo "WARNING: multiqc not found -> MultiQC step skipped"; }
if [[ $BIGWIG == 1 ]] && ! command -v bamCoverage >/dev/null; then
    BIGWIG=0; echo "WARNING: deeptools (bamCoverage) not found -> bigwig step skipped"
fi
ulimit -n 4096 2>/dev/null || true   # STAR opens many temp files when sorting

# Sample folders: T<number>... containing *_1.fq.gz (glob follows symlinks, works on any filesystem)
SAMPLE_DIRS=()
for d in "$BASE"/T[0-9]*/; do
    d=${d%/}
    compgen -G "$d/*_1.fq.gz" >/dev/null && SAMPLE_DIRS+=("$d")
done
echo "Samples found (${#SAMPLE_DIRS[@]}):"
[[ ${#SAMPLE_DIRS[@]} -gt 0 ]] || { echo "ERROR: no sample folders with *_1.fq.gz found in $BASE"; ls -la "$BASE"; exit 1; }
printf '  %s\n' "${SAMPLE_DIRS[@]##*/}"
[[ ${#SAMPLE_DIRS[@]} -eq 18 ]] || echo "WARNING: expected 18 samples"

# Check R packages now, not after hours of alignment
if [[ $RUN_DESEQ == 1 ]]; then
    Rscript -e 'for (p in c("DESeq2","ashr","ggplot2","pheatmap")) if (!requireNamespace(p, quietly=TRUE)) { message("ERROR: R package ", p, " cannot be loaded (run 00_install_tools.sh)"); quit(status=1) }' \
        || exit 1
fi

#### ---- 0. MD5 check -----------------------------------------------------
for d in "${SAMPLE_DIRS[@]}"; do
    S=$(basename "$d")
    mark=$OUT/00_md5/$S.ok
    [[ -f $mark ]] && continue
    echo "[MD5] $S"
    if (cd "$d" && sed 's/\r$//' MD5.txt | md5sum -c --quiet -); then
        touch "$mark"
    else
        echo "ERROR: MD5 mismatch in $S — re-download before continuing"; exit 1
    fi
done

#### ---- 1. FastQC (raw) --------------------------------------------------
[[ $HAS_FASTQC == 1 ]] && for d in "${SAMPLE_DIRS[@]}"; do
    for fq in "$d"/*.fq.gz; do
        b=$(basename "$fq" .fq.gz)
        [[ -f $OUT/01_qc/fastqc/${b}_fastqc.zip ]] && continue
        echo "[FastQC] $b"
        fastqc -q -t "$THREADS" -o "$OUT/01_qc/fastqc" "$fq"
    done
done

#### ---- 2. STAR index ----------------------------------------------------
# sjdbOverhang = read length - 1 (detected from the data)
FIRST_R1=$(ls "${SAMPLE_DIRS[0]}"/*_1.fq.gz | head -1)
READLEN=$(zcat "$FIRST_R1" | head -40000 | awk 'NR%4==2{ if (length($0)>m) m=length($0) } END{print m}')
OVERHANG=$((READLEN - 1))
echo "Read length detected: $READLEN -> sjdbOverhang $OVERHANG"

# genomeSAindexNbases = min(14, log2(genome length)/2 - 1)  -> 14 for human
[[ -f $FA.fai ]] || samtools faidx "$FA"
GLEN=$(awk '{s+=$2} END{print s}' "$FA.fai")
SAIDX=$(awk -v g="$GLEN" 'BEGIN{n=int(log(g)/log(2)/2-1); print (n>14?14:n)}')

if [[ ! -f $IDX/SAindex ]]; then
    echo "[STAR index] building in $IDX (takes ~1 h, needs RAM; set SPARSE=2 if it runs out of memory)"
    mkdir -p "$IDX"
    STAR --runMode genomeGenerate \
         --runThreadN "$THREADS" \
         --genomeDir "$IDX" \
         --genomeFastaFiles "$FA" \
         --sjdbGTFfile "$GTF" \
         --sjdbOverhang "$OVERHANG" \
         --genomeSAsparseD "$SPARSE" \
         --genomeSAindexNbases "$SAIDX" \
         --outFileNamePrefix "$IDX/"
fi

#### ---- 3. Alignment (lanes merged per sample) ----------------------------
for d in "${SAMPLE_DIRS[@]}"; do
    S=$(basename "$d")
    SD=$OUT/02_star/$S
    if [[ -f $SD/${S}_ReadsPerGene.out.tab && -f $SD/$S.bam.bai ]]; then
        echo "[STAR] $S already done"; continue
    fi
    mkdir -p "$SD"

    mapfile -t R1S < <(ls "$d"/*_1.fq.gz | sort)
    R1_IN=(); R2_IN=(); RG=()
    for i in "${!R1S[@]}"; do
        r1=${R1S[$i]}
        r2=${r1%_1.fq.gz}_2.fq.gz
        [[ -f $r2 ]] || { echo "ERROR: mate missing for $r1"; exit 1; }
        lane=$(basename "$r1" | sed -E 's/.*_([^_]+_L[0-9]+)_1\.fq\.gz$/\1/')   # e.g. 23NVTWLT4_L8

        if [[ $TRIM == 1 ]]; then
            t1=$OUT/01_trimmed/${S}_${lane}_1.fq.gz
            t2=$OUT/01_trimmed/${S}_${lane}_2.fq.gz
            if [[ ! -f $t2 ]]; then
                echo "[fastp] $S $lane"
                fastp -i "$r1" -I "$r2" -o "$t1" -O "$t2" \
                      --detect_adapter_for_pe --length_required 25 -w 8 \
                      -j "$OUT/01_qc/fastp/${S}_${lane}.json" \
                      -h "$OUT/01_qc/fastp/${S}_${lane}.html"
            fi
            r1=$t1; r2=$t2
        fi
        R1_IN+=("$r1"); R2_IN+=("$r2")
        [[ $i -gt 0 ]] && RG+=(",")
        RG+=("ID:${S}_${lane}" "SM:${S}" "LB:${S}" "PL:ILLUMINA" "PU:${lane}")
    done
    R1_LIST=$(IFS=,; echo "${R1_IN[*]}")
    R2_LIST=$(IFS=,; echo "${R2_IN[*]}")

    echo "[STAR] $S  (${#R1_IN[@]} lanes)"
    STAR --runThreadN "$THREADS" \
         --genomeDir "$IDX" \
         --readFilesIn "$R1_LIST" "$R2_LIST" \
         --readFilesCommand zcat \
         --outSAMattrRGline "${RG[@]}" \
         --outSAMtype BAM SortedByCoordinate \
         --outSAMunmapped Within \
         --outSAMattributes NH HI AS nM \
         --quantMode GeneCounts \
         --limitBAMsortRAM "$BAMSORT_RAM" \
         --outFileNamePrefix "$SD/${S}_"

    mv "$SD/${S}_Aligned.sortedByCoord.out.bam" "$SD/$S.bam"
    samtools index -@ 4 "$SD/$S.bam"
    samtools flagstat -@ 4 "$SD/$S.bam" > "$SD/${S}.flagstat.txt"
    rm -rf "$SD/${S}__STARtmp"
done

# Mapping summary table
{
    printf "sample\tinput_pairs\tuniq_mapped_pct\tmulti_mapped_pct\tunmapped_short_pct\n"
    for d in "${SAMPLE_DIRS[@]}"; do
        S=$(basename "$d"); L=$OUT/02_star/$S/${S}_Log.final.out
        printf "%s\t%s\t%s\t%s\t%s\n" "$S" \
            "$(grep 'Number of input reads'           "$L" | cut -f2)" \
            "$(grep 'Uniquely mapped reads %'         "$L" | cut -f2)" \
            "$(grep '% of reads mapped to multiple loci' "$L" | cut -f2)" \
            "$(grep '% of reads unmapped: too short'  "$L" | cut -f2)"
    done
} > "$OUT/02_star/mapping_summary.tsv"
{ column -t "$OUT/02_star/mapping_summary.tsv" 2>/dev/null || cat "$OUT/02_star/mapping_summary.tsv"; }

#### ---- 4. Gene annotation from GTF --------------------------------------
ANN=$OUT/gene_annotation.tsv
if [[ ! -f $ANN ]]; then
    awk -F'\t' '$3=="gene"{
        id="NA"; nm="NA"; bt="NA";
        if (match($9,/gene_id "[^"]+"/))      id=substr($9,RSTART+9, RLENGTH-10);
        if (match($9,/gene_name "[^"]+"/))    nm=substr($9,RSTART+11,RLENGTH-12);
        if (match($9,/gene_biotype "[^"]+"/)) bt=substr($9,RSTART+14,RLENGTH-15);
        print id"\t"nm"\t"bt }' "$GTF" > "$ANN"
    echo "Annotation: $(wc -l < "$ANN") genes"
fi

#### ---- 5. Strandedness ---------------------------------------------------
# ReadsPerGene columns: 2 = unstranded, 3 = read1 sense (forward), 4 = read1 antisense (reverse, dUTP/TruSeq)
{
    printf "sample\tcol3_forward\tcol4_reverse\tratio_rev_fwd\n"
    for d in "${SAMPLE_DIRS[@]}"; do
        S=$(basename "$d")
        awk -v s="$S" 'NR>4{a+=$3;b+=$4} END{printf "%s\t%d\t%d\t%.2f\n", s, a, b, b/a}' \
            "$OUT/02_star/$S/${S}_ReadsPerGene.out.tab"
    done
} > "$OUT/02_star/strandedness.tsv"
{ column -t "$OUT/02_star/strandedness.tsv" 2>/dev/null || cat "$OUT/02_star/strandedness.tsv"; }
RATIO=$(awk 'NR>1{a+=$2;b+=$3} END{printf "%.3f", b/a}' "$OUT/02_star/strandedness.tsv")
STRAND=$(awk -v r="$RATIO" 'BEGIN{ if (r>3) print "reverse"; else if (r<0.333) print "forward"; else print "unstranded" }')
echo "Library type: $STRAND (rev/fwd ratio $RATIO)"

#### ---- 6. Bigwigs --------------------------------------------------------
# CPM normalization (RPKM per 10-bp bin only differs by a constant; CPM is the deeptools-recommended choice)
make_bw () {   # $1 bam, $2 output prefix
    local bam=$1 pre=$2
    local common=(--binSize 10 --normalizeUsing CPM --minMappingQuality 10 --samFlagExclude 260 -p "$THREADS")
    [[ -f ${pre}.bw ]] || bamCoverage -b "$bam" -o "${pre}.bw" -of bigwig "${common[@]}"
    if [[ $STRAND != unstranded ]]; then
        # deeptools --filterRNAstrand assumes dUTP (reverse) libraries; swap labels for forward libraries
        local f=fwd r=rev
        [[ $STRAND == forward ]] && { f=rev; r=fwd; }
        [[ -f ${pre}_${f}.bw ]] || bamCoverage -b "$bam" -o "${pre}_${f}.bw" -of bigwig --filterRNAstrand forward "${common[@]}"
        [[ -f ${pre}_${r}.bw ]] || bamCoverage -b "$bam" -o "${pre}_${r}.bw" -of bigwig --filterRNAstrand reverse "${common[@]}"
    fi
}

if [[ $BIGWIG == 1 ]]; then
    for d in "${SAMPLE_DIRS[@]}"; do
        S=$(basename "$d"); echo "[bigwig] $S"
        make_bw "$OUT/02_star/$S/$S.bam" "$OUT/03_bigwig/samples/$S"
    done
    # Merge replicates A + B per patient x condition
    for d in "${SAMPLE_DIRS[@]}"; do
        S=$(basename "$d")
        [[ $S == *A ]] || continue
        G=${S%A}; G=${G%_}; G=${G%_1}                         # T31_Acti_CSM_1A -> T31_Acti_CSM ; T31_ActiCtrl_A -> T31_ActiCtrl
        B=$OUT/02_star/${S%A}B/${S%A}B.bam
        M=$OUT/03_bigwig/merged_bams/${G}_AB.bam
        if [[ ! -f $M.bai ]]; then
            echo "[merge] $G"
            samtools merge -f -@ "$THREADS" "$M" "$OUT/02_star/$S/$S.bam" "$B"
            samtools index "$M"
        fi
        make_bw "$M" "$OUT/03_bigwig/merged_AB/${G}_AB"
    done
fi

#### ---- 7. MultiQC --------------------------------------------------------
[[ $HAS_MULTIQC == 1 ]] && multiqc -f -q -o "$OUT/01_qc/multiqc" "$OUT/01_qc" "$OUT/02_star"

#### ---- 8. DESeq2 ---------------------------------------------------------
if [[ $RUN_DESEQ == 1 ]]; then
    echo "[DESeq2] $RSCRIPT_DE"
    Rscript "$RSCRIPT_DE" "$OUT"
fi

echo "=== Pipeline done: $(date) ==="
