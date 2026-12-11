#!/usr/bin/env bash
# check_run_files.sh  <run_directory>
#
# Uses the 'filename' column of sequencing_summary_*.txt (which records which
# pod5 batch file each read came from) to verify that the corresponding pod5,
# BAM, and FASTQ files all exist on disk.
#
# Also cross-checks directory file counts for a quick sanity check without
# scanning the full summary.
#
# Usage:
#   bash check_run_files.sh /path/to/flowcell_dir

set -uo pipefail

# ---------------------------------------------------------------------------
# Argument
# ---------------------------------------------------------------------------
RUN_DIR="${1:?Usage: $0 <run_directory>}"

if [ ! -d "$RUN_DIR" ]; then
    echo "ERROR: not a directory: $RUN_DIR"
    exit 1
fi

echo "========================================================"
echo "Run directory: $RUN_DIR"
echo "========================================================"

# ---------------------------------------------------------------------------
# Find sequencing summary
# ---------------------------------------------------------------------------
SUMMARY=$(ls "${RUN_DIR}"/sequencing_summary_*.txt 2>/dev/null | head -1)
if [ -z "$SUMMARY" ]; then
    echo "ERROR: no sequencing_summary_*.txt found in $RUN_DIR"
    exit 1
fi
echo "Summary file : $(basename "$SUMMARY")"

# ---------------------------------------------------------------------------
# Read count from summary (fast: wc -l minus header)
# ---------------------------------------------------------------------------
TOTAL_READS=$(awk 'END{print NR-1}' "$SUMMARY")
printf "Total reads  : %s\n\n" "$(printf '%d' "$TOTAL_READS" | sed ':a;s/\B[0-9]\{3\}\>/,&/;ta')"

# ---------------------------------------------------------------------------
# Find column indices from header
# ---------------------------------------------------------------------------
HEADER=$(head -1 "$SUMMARY")

col_index() {
    echo "$HEADER" | tr '\t' '\n' | grep -n "^${1}$" | cut -d: -f1 | head -1
}

FNAME_COL=$(col_index "filename")
if [ -z "$FNAME_COL" ]; then
    echo "ERROR: no 'filename' column in summary header."
    echo "Columns found: $HEADER"
    exit 1
fi

# Optional: newer summaries may have explicit bam/fastq filename columns
BAM_COL=$(col_index "filename_bam")
FQ_COL=$(col_index "filename_fastq")

echo "Column indices -- filename: $FNAME_COL${BAM_COL:+, filename_bam: $BAM_COL}${FQ_COL:+, filename_fastq: $FQ_COL}"

# ---------------------------------------------------------------------------
# Directory file counts (fast, no summary scan needed)
# ---------------------------------------------------------------------------
echo ""
echo "--- File counts per directory ---"
for subdir in pod5_pass pod5_fail bam_pass bam_fail fastq_pass fastq_fail fast5_pass fast5_fail; do
    D="${RUN_DIR}/${subdir}"
    if [ -d "$D" ]; then
        N=$(find "$D" -maxdepth 1 -type f | wc -l)
        printf "  %-16s : %d files\n" "$subdir" "$N"
    fi
done

# ---------------------------------------------------------------------------
# Extract unique source filenames from summary (pod5 column)
# This is the slow step on large summaries -- may take 1-2 min for 50M reads
# ---------------------------------------------------------------------------
echo ""
echo "--- Scanning summary for unique source files (may take a moment)... ---"

TMPFILE=$(mktemp)
awk -v col="$FNAME_COL" 'NR > 1 { print $col }' "$SUMMARY" | sort -u > "$TMPFILE"

N_UNIQUE=$(wc -l < "$TMPFILE")
printf "Unique pod5 files in summary: %d\n\n" "$N_UNIQUE"

# ---------------------------------------------------------------------------
# Check each referenced file exists
# ---------------------------------------------------------------------------
MISSING_POD5=0
MISSING_BAM=0
MISSING_FQ=0
CHECKED=0

while IFS= read -r fname; do
    [ -z "$fname" ] && continue
    CHECKED=$((CHECKED + 1))

    # --- pod5 / fast5 -------------------------------------------------------
    POD5_PATH="${RUN_DIR}/${fname}"
    if [ ! -f "$POD5_PATH" ]; then
        echo "  MISSING pod5 : $fname"
        MISSING_POD5=$((MISSING_POD5 + 1))
    fi

    # --- BAM: derive from pod5 path -----------------------------------------
    # pod5_pass/XXX.pod5  ->  bam_pass/XXX.bam
    if [ -n "$BAM_COL" ]; then
        : # will check separately below
    else
        BAM_REL=$(echo "$fname" | sed 's|pod5_\(pass\|fail\)|bam_\1|g; s|fast5_\(pass\|fail\)|bam_\1|g; s|\.\(pod5\|fast5\)$|.bam|')
        BAM_PATH="${RUN_DIR}/${BAM_REL}"
        if [ -d "$(dirname "$BAM_PATH")" ] && [ ! -f "$BAM_PATH" ]; then
            echo "  MISSING bam  : $BAM_REL"
            MISSING_BAM=$((MISSING_BAM + 1))
        fi
    fi

    # --- FASTQ: derive from pod5 path ---------------------------------------
    if [ -z "$FQ_COL" ]; then
        FQ_REL=$(echo "$fname" | sed 's|pod5_\(pass\|fail\)|fastq_\1|g; s|fast5_\(pass\|fail\)|fastq_\1|g; s|\.\(pod5\|fast5\)$|.fastq.gz|')
        FQ_PATH="${RUN_DIR}/${FQ_REL}"
        if [ -d "$(dirname "$FQ_PATH")" ] && [ ! -f "$FQ_PATH" ]; then
            echo "  MISSING fastq: $FQ_REL"
            MISSING_FQ=$((MISSING_FQ + 1))
        fi
    fi

done < "$TMPFILE"

# If explicit bam/fastq columns exist, check those directly
if [ -n "$BAM_COL" ]; then
    awk -v col="$BAM_COL" 'NR > 1 { print $col }' "$SUMMARY" | sort -u | while IFS= read -r bname; do
        [ -z "$bname" ] && continue
        P="${RUN_DIR}/${bname}"
        [ ! -f "$P" ] && echo "  MISSING bam  : $bname" && MISSING_BAM=$((MISSING_BAM + 1))
    done
fi
if [ -n "$FQ_COL" ]; then
    awk -v col="$FQ_COL" 'NR > 1 { print $col }' "$SUMMARY" | sort -u | while IFS= read -r qname; do
        [ -z "$qname" ] && continue
        P="${RUN_DIR}/${qname}"
        [ ! -f "$P" ] && echo "  MISSING fastq: $qname" && MISSING_FQ=$((MISSING_FQ + 1))
    done
fi

rm -f "$TMPFILE"

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo ""
echo "========================================================"
echo "Summary"
echo "========================================================"
printf "  Source files checked : %d\n" "$CHECKED"
printf "  Missing pod5         : %d\n" "$MISSING_POD5"
printf "  Missing BAM          : %d\n" "$MISSING_BAM"
printf "  Missing FASTQ        : %d\n" "$MISSING_FQ"
echo "--------------------------------------------------------"
TOTAL_MISSING=$((MISSING_POD5 + MISSING_BAM + MISSING_FQ))
if [ "$TOTAL_MISSING" -eq 0 ]; then
    echo "  All files present -- run looks complete."
else
    echo "  WARNING: $TOTAL_MISSING missing file(s) detected."
fi
echo "========================================================"
