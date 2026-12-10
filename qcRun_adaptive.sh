#!/bin/bash

# ---------------------------------------------------------------------------
# Submit one qcRun_adaptive.qsub job per adaptive sampling sample.
#
# Each entry has the format:
#   "SAMPLE_NAME|IN_DIR|PROM_RUN_DIR|OUT_DIR"
#
#   SAMPLE_NAME   -- label used for output file names and the HTML report
#   IN_DIR        -- directory containing sequencing_summary*.txt (NFS path)
#   PROM_RUN_DIR  -- top-level run directory on the PromethION (e.g. /data/...)
#                    on_target_coverage.py will search inside it for bam_pass/
#   OUT_DIR       -- where the QC report subdirectory is written
#
# Then run:  bash qcRun_adaptive.sh
# ---------------------------------------------------------------------------

QSUB_SCRIPT=/.mounts/labs/simpsonlab/users/pzuzarte/QCrun/qcRun_adaptive.qsub
DEFAULT_OUT=/.mounts/labs/simpsonlab/users/pzuzarte/QCreports
DEFAULT_BED=/.mounts/labs/simpsonlab/users/pzuzarte/adaptiveBED/v2.0.1-pre-merge-panel-20kb-pad.bed

SAMPLES=(
    # Format: "SAMPLE_NAME|IN_DIR|PROM_RUN_DIR|OUT_DIR"
    #
    # IN_DIR:       NFS path to the flowcell directory containing sequencing_summary*.txt
    #               Pattern: /.mounts/labs/ont/<promethion>/<run_name>/<run_name>/<flowcell_id>
    # PROM_RUN_DIR: top-level run directory on the PromethION (/data/<run_name>)
    #
    # To find the flowcell_id for a run: ls /data/<run_name>/<run_name>/
    # or check coverage output dir name after on_target_coverage.py completes.

    "261208_BTC0028_AdSampling|/.mounts/labs/ont/PC24B242/261208_BTC0028_LSK114_AdSampling_run1/261208_BTC0028_LSK114_AdSampling_run1/20261208_1425_3C_PBQ47497_ffb6c72d|/data/261208_BTC0028_LSK114_AdSampling_run1|${DEFAULT_OUT}"
    "261208_BTC0037_AdSampling|/.mounts/labs/ont/PC24B242/261208_BTC0037_LSK114_AdSampling_run1/261208_BTC0037_LSK114_AdSampling_run1/20261208_1426_3E_PBQ54182_d98b6d32|/data/261208_BTC0037_LSK114_AdSampling_run1|${DEFAULT_OUT}"
    # TODO: fill in flowcell_id for LFB run (check: ls /.mounts/labs/ont/PC24B242/261210_BTC0037_LSK114_LFBAdSampling_run1/261210_BTC0037_LSK114_LFBAdSampling_run1/)
    # "261210_BTC0037_LFBAdSampling|/.mounts/labs/ont/PC24B242/261210_BTC0037_LSK114_LFBAdSampling_run1/261210_BTC0037_LSK114_LFBAdSampling_run1/<FLOWCELL_ID>|/data/261210_BTC0037_LSK114_LFBAdSampling_run1|${DEFAULT_OUT}"

    # TODO: fill in flowcell_id for BTC0049
    # "261208_BTC0049_AdSampling|/.mounts/labs/ont/PC24B242/261208_BTC0049_LSK114_AdSampling_run1/261208_BTC0049_LSK114_AdSampling_run1/<FLOWCELL_ID>|/data/261208_BTC0049_LSK114_AdSampling_run1|${DEFAULT_OUT}"
    # TODO: fill in flowcell_id for BTC0130
    # "261208_BTC0130_AdSampling|/.mounts/labs/ont/PC24B242/261208_BTC0130_LSK114_AdSampling_run1/261208_BTC0130_LSK114_AdSampling_run1/<FLOWCELL_ID>|/data/261208_BTC0130_LSK114_AdSampling_run1|${DEFAULT_OUT}"
)

for entry in "${SAMPLES[@]}"; do
    SAMPLE_NAME=$(echo "$entry"   | cut -d'|' -f1)
    IN_DIR=$(echo "$entry"        | cut -d'|' -f2)
    PROM_RUN_DIR=$(echo "$entry"  | cut -d'|' -f3)
    OUT_DIR=$(echo "$entry"       | cut -d'|' -f4)

    echo "Submitting: ${SAMPLE_NAME}"
    qsub \
        -N "qc_${SAMPLE_NAME}" \
        -v SAMPLE_NAME="${SAMPLE_NAME}" \
        -v IN_DIR="${IN_DIR}" \
        -v PROM_RUN_DIR="${PROM_RUN_DIR}" \
        -v OUT_DIR="${OUT_DIR}" \
        -v BED_FILE="${DEFAULT_BED}" \
        "${QSUB_SCRIPT}"
done
