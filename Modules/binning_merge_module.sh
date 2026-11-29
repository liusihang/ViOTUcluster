#!/usr/bin/env bash

# Enable error handling: exit the script if any command fails
set -Ee -o pipefail
trap 'echo "[❌] An error occurred. Exiting..."; exit 1;' ERR

: "${SAMBAMBA_SAVE_INTERMEDIATE:=false}"
VIOTUCLUSTER_PYTHON=${VIOTUCLUSTER_PYTHON:-python}
ALIGN_THREADS=${ALIGN_THREADS:-${THREADS}}
VIEW_THREADS=${VIEW_THREADS:-${THREADS}}
SORT_THREADS=${SORT_THREADS:-${THREADS}}
shopt -s nullglob

run_vrhyme() {
  local nested_prefix
  local sidecar_prefix
  local managed_prefix

  if command -v vRhyme >/dev/null 2>&1; then
    vRhyme "$@"
    return $?
  fi

  nested_prefix="${CONDA_PREFIX:-}/envs/vRhyme"
  sidecar_prefix="${CONDA_PREFIX%/*}/vRhyme"
  if [ -n "${CONDA_PREFIX:-}" ]; then
    for managed_prefix in "$nested_prefix" "$sidecar_prefix"; do
      if [ -x "$managed_prefix/bin/vRhyme" ]; then
        PATH="$managed_prefix/bin:$PATH" "$managed_prefix/bin/vRhyme" "$@"
        return $?
      fi
    done
  fi

  echo "[❌] Error: vRhyme was not found on PATH or in a managed ViOTUcluster environment." >&2
  return 1
}

# The downstream runner supplies one exact path, including possible spaces.
if [ -n "${VIOTUCLUSTER_SINGLE_FILE:-}" ]; then
  INPUT_FILES=("$VIOTUCLUSTER_SINGLE_FILE")
else
  read -r -a INPUT_FILES <<< "$FILES"
fi
for FILE in "${INPUT_FILES[@]}"; do
  echo "[🔄] Processing $FILE"

  BASENAME=$(basename "$FILE" .fa)
  BASENAME=${BASENAME%.fasta}
  OUT_DIR="$OUTPUT_DIR/SeprateFile/${BASENAME}"

  # Match files with BASENAME_R1* pattern
  Read1=$(find "${RAW_SEQ_DIR}" -maxdepth 1 -type f -name "${BASENAME}_R1*" | head -n 1)
  Read2=$(find "${RAW_SEQ_DIR}" -maxdepth 1 -type f -name "${BASENAME}_R2*" | head -n 1)

  if [ -z "$Read1" ] || [ -z "$Read2" ]; then
    echo "[❌] Error: Paired-end files for $BASENAME not found in the expected formats."
    exit 1
  fi

  #echo "Using Read1: $Read1"
  #echo "Using Read2: $Read2"

  # Create Binning directory
  echo "[📂] Creating Binning directory..."
  mkdir -p "$OUT_DIR/Binning"

  # Check and generate BAM file
  if [ ! -f "$OUT_DIR/Binning/alignment.sorted.bam" ]; then
    echo "[🔄] Indexing reference for ${BASENAME}..."
    bwa index -p "$OUT_DIR/Binning/assembly_index" "$OUT_DIR/${BASENAME}_filtered.fasta" >> "${OUTPUT_DIR}/Log/Binning_merge.log" 2>&1

    echo "[🔄] Running alignment and sorting for ${BASENAME}..."
    if [ "${VIOTUCLUSTER_SERIAL_ALIGNMENT:-false}" = true ]; then
      bwa mem -t "$ALIGN_THREADS" "$OUT_DIR/Binning/assembly_index" "$Read1" "$Read2" > "$OUT_DIR/Binning/alignment.sam"
      sambamba view -S -f bam -t "$VIEW_THREADS" -o "$OUT_DIR/Binning/alignment.unsorted.bam" "$OUT_DIR/Binning/alignment.sam"
      sambamba sort -t "$SORT_THREADS" -o "$OUT_DIR/Binning/alignment.sorted.bam" "$OUT_DIR/Binning/alignment.unsorted.bam"
      rm -f "$OUT_DIR/Binning/alignment.sam" "$OUT_DIR/Binning/alignment.unsorted.bam"
    elif [ "$SAMBAMBA_SAVE_INTERMEDIATE" = true ]; then
      INTERMEDIATE_BAM="$OUT_DIR/Binning/alignment.unsorted.bam"
      echo "[💾] Storing intermediate BAM for ${BASENAME} to avoid sambamba piping limits..." >> "${OUTPUT_DIR}/Log/Binning_merge.log"
      rm -f "$INTERMEDIATE_BAM"
      bwa mem -t "$ALIGN_THREADS" "$OUT_DIR/Binning/assembly_index" "$Read1" "$Read2" 2>> "${OUTPUT_DIR}/Log/Binning_merge.log" | \
        sambamba view -S -f bam -t "$VIEW_THREADS" -o "$INTERMEDIATE_BAM" /dev/stdin 2>> "${OUTPUT_DIR}/Log/Binning_merge.log"
      sambamba sort -t "$SORT_THREADS" -o "$OUT_DIR/Binning/alignment.sorted.bam" "$INTERMEDIATE_BAM" 2>> "${OUTPUT_DIR}/Log/Binning_merge.log"
    else
      bwa mem -t "$ALIGN_THREADS" "$OUT_DIR/Binning/assembly_index" "$Read1" "$Read2" 2>> "${OUTPUT_DIR}/Log/Binning_merge.log" | \
        sambamba view -S -f bam -t "$VIEW_THREADS" /dev/stdin 2>> "${OUTPUT_DIR}/Log/Binning_merge.log" | \
        sambamba sort -t "$SORT_THREADS" -o "$OUT_DIR/Binning/alignment.sorted.bam" /dev/stdin 2>> "${OUTPUT_DIR}/Log/Binning_merge.log"
    fi

    sambamba index -t "${THREADS}" "$OUT_DIR/Binning/alignment.sorted.bam" 2>> "${OUTPUT_DIR}/Log/Binning_merge.log"
  else
    echo "[⏭️] Alignment already completed for ${BASENAME}. Skipping..." >> "${OUTPUT_DIR}/Log/Binning_merge.log"
  fi

  VRHYME_DIR="$OUT_DIR/Binning/vRhyme_results_${BASENAME}_filtered"
  LOG_FILE="$VRHYME_DIR/log_vRhyme_${BASENAME}_filtered.log"

  # Check if vRhyme results already exist and are complete
  if [ -f "$LOG_FILE" ] && grep -q "Writing finalized bin sequences to individual fasta files" "$LOG_FILE"; then
    echo "[⏭️] vRhyme results for $BASENAME already exist. Skipping vRhyme run."
  else
    echo "[🔄] Running vRhyme for $BASENAME..."
    #source "$(conda info --base)/etc/profile.d/conda.sh"
    #conda activate vRhyme

    # Remove existing vRhyme results directory
    if [ -d "$VRHYME_DIR" ]; then
      echo "[📂] Deleting existing vRhyme results directory: $VRHYME_DIR"
      rm -rf "$VRHYME_DIR"
    fi

    VRHYME_CALL_LOG="$OUT_DIR/Binning/vrhyme-call.log"
    if run_vrhyme -i "$OUT_DIR/${BASENAME}_filtered.fasta" \
               -b "$OUT_DIR/Binning/alignment.sorted.bam" \
               -t "${THREADS_PER_FILE}" \
               -o "$VRHYME_DIR" > "$VRHYME_CALL_LOG" 2>&1; then
      cat "$VRHYME_CALL_LOG"
    else
      VRHYME_STATUS=$?
      cat "$VRHYME_CALL_LOG"
      if [ "$VRHYME_STATUS" -eq 1 ] && grep -Eq 'Error: [01] scaffolds at least [0-9]+ bp were found\. Requires at least 2\.' "$VRHYME_CALL_LOG"; then
        echo "[ℹ️] Too few eligible scaffolds for vRhyme; retaining all input contigs as unbinned."
        cp "$VRHYME_CALL_LOG" "$OUT_DIR/Binning/insufficient_eligible_contigs.txt"
      else
        exit "$VRHYME_STATUS"
      fi
    fi

    #conda deactivate
  fi

  # Determine if reassembly is needed
  mkdir -p "$VRHYME_DIR/vRhyme_best_bins_fasta"
  BIN_FILES=("$VRHYME_DIR/vRhyme_best_bins_fasta/"*.fasta)
  if [ "$REASSEMBLE" = true ] && [ "${#BIN_FILES[@]}" -gt 0 ]; then
    echo "[🔄] Starting reassembly for $BASENAME..."
    ALL_BINS_FA="$OUT_DIR/Binning/summary_bins_contigs.fa"
    cat "$VRHYME_DIR/vRhyme_best_bins_fasta/"*.fasta > "$ALL_BINS_FA"

    mkdir -p "$OUT_DIR/Binning/reads_for_reassembly"

    bwa index -p "$OUT_DIR/Binning/all_bins_index" "$ALL_BINS_FA"
    bwa mem -t "${THREADS}" "$OUT_DIR/Binning/all_bins_index" "$Read1" "$Read2" | "$VIOTUCLUSTER_PYTHON" -m ViOTUcluster.filter_reads_for_bin_reassembly "$VRHYME_DIR/vRhyme_best_bins_fasta" "$OUT_DIR/Binning/reads_for_reassembly" "$STRICT_MAX" "$PERMISSIVE_MAX"

    for FASTQ_FILE in "$OUT_DIR/Binning/reads_for_reassembly/"*_1.fastq; do
      BIN_BASENAME=$(basename "$FASTQ_FILE" _1.fastq)
      OriginalBin=${BIN_BASENAME%%.*}
      EXTRACTED_DIR="$OUT_DIR/Binning/reassembled_bins"

      mkdir -p "$EXTRACTED_DIR/${BIN_BASENAME}_tmp"

      spades.py -t "${THREADS}" --tmp "$EXTRACTED_DIR/${BIN_BASENAME}_tmp" --careful --untrusted-contigs "$VRHYME_DIR/vRhyme_best_bins_fasta/${OriginalBin}.fasta" \
                -1 "$OUT_DIR/Binning/reads_for_reassembly/${BIN_BASENAME}_1.fastq" \
                -2 "$OUT_DIR/Binning/reads_for_reassembly/${BIN_BASENAME}_2.fastq" \
                -o "$OUT_DIR/Binning/reassembile/${BIN_BASENAME}"

      mkdir -p "$EXTRACTED_DIR"
      cp "$OUT_DIR/Binning/reassembile/${BIN_BASENAME}/contigs.fasta" "$EXTRACTED_DIR/${BIN_BASENAME}.fasta"
    done

    mkdir -p "$OUT_DIR/Binning/Summary"
    "$VIOTUCLUSTER_PYTHON" -m ViOTUcluster.concat_fasta_sequences "$EXTRACTED_DIR" "$OUT_DIR/Binning/Summary/tempsummary.fasta"
  fi

  # Create bins directory
  echo "[📂] Creating final bins directory..."
  mkdir -p "${OUTPUT_DIR}/Summary/SeperateRes/bins"

  # Define unbined output file path
  UNBINNED_FASTA="$OUTPUT_DIR/Summary/SeperateRes/unbined/${BASENAME}_unbined.fasta"

  # Skip steps if unbined fasta already exists
  if [ -f "$UNBINNED_FASTA" ]; then
    echo "[⏭️] All processing steps already completed for $FILE, skipping..."
  else
    # Rename and copy vRhyme results
    echo "[🔄] Organizing vRhyme output for $BASENAME..."
    for vRhymeFILE in "$VRHYME_DIR/vRhyme_best_bins_fasta/"*.fasta; do
      NEW_NAME=$(basename "$vRhymeFILE" | sed "s/^vRhyme_/${BASENAME}_/")
      NEW_PATH="$OUT_DIR/Binning/Summary/FinalFasta/Bestbins/$NEW_NAME"
      
      mkdir -p "${OUT_DIR}/Binning/Summary/FinalFasta/Bestbins"
      
      cp "$vRhymeFILE" "$NEW_PATH"
      cp "$NEW_PATH" "${OUTPUT_DIR}/Summary/SeperateRes/bins"
    done

    # Merge bins and unbined sequences
    echo "[🔄] Merging bins and generating unbined sequences..."
    "$VIOTUCLUSTER_PYTHON" -m ViOTUcluster.Mergebins -i "$VRHYME_DIR/vRhyme_best_bins_fasta" -o "${OUTPUT_DIR}/Summary/SeperateRes/bins/${BASENAME}_bins.fasta"

    # Generate unbined sequences
    mkdir -p "$OUTPUT_DIR/Summary/SeperateRes/unbined"
    "$VIOTUCLUSTER_PYTHON" -m ViOTUcluster.unbined -i "$VRHYME_DIR/vRhyme_best_bins_fasta" -r "$OUT_DIR/${BASENAME}_filtered.fasta" -o "$UNBINNED_FASTA"

    # Combine bins and unbined sequences
    cat "${OUTPUT_DIR}/Summary/SeperateRes/bins/${BASENAME}_bins.fasta" "${OUTPUT_DIR}/Summary/SeperateRes/unbined/${BASENAME}_unbined.fasta" > "${OUTPUT_DIR}/Summary/SeperateRes/${BASENAME}_viralseqs.fasta"
    rm -f "${OUTPUT_DIR}/Summary/SeperateRes/bins/${BASENAME}_bins.fasta"
    echo "[✅] Rebinning and reassembly complete for $FILE"
  fi
done
