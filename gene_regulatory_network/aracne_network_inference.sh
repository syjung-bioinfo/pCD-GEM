#!/bin/bash
# ARACNe-AP for Control and CD: MI threshold, 100 bootstraps (seeds 1-100), consolidation.

# Point JAR at your own ARACNe-AP installation.
JAR=ARACNe-AP/aracne.jar
TF=gene_regulatory_network/data/regulators.txt
DATA_DIR=data/grn
OUTPUT_DIR=$DATA_DIR/aracne
PVALUE=1E-8
THREADS=2
BOOTSTRAPS=100

run_condition() {
    COND=$1
    INPUT=$DATA_DIR/tpm_matrix_${COND}.txt
    OUTDIR=$OUTPUT_DIR/$COND
    LOG=$OUTDIR/run.log

    mkdir -p "$OUTDIR"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${COND}] START" | tee -a "$LOG"

    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${COND}] Calculating threshold..." | tee -a "$LOG"
    nice -n 19 java -Xmx5G -jar "$JAR" \
        -e "$INPUT" \
        -o "$OUTDIR" \
        --tfs "$TF" \
        --pvalue "$PVALUE" \
        --seed 1 \
        --calculateThreshold \
        >> "$LOG" 2>&1
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${COND}] Threshold done" | tee -a "$LOG"

    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${COND}] Starting ${BOOTSTRAPS} bootstraps (threads=${THREADS})..." | tee -a "$LOG"
    for i in $(seq 1 $BOOTSTRAPS); do
        nice -n 19 java -Xmx5G -jar "$JAR" \
            -e "$INPUT" \
            -o "$OUTDIR" \
            --tfs "$TF" \
            --pvalue "$PVALUE" \
            --seed "$i" \
            --threads "$THREADS" \
            >> "$LOG" 2>&1
        if [ $((i % 10)) -eq 0 ]; then
            echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${COND}] Bootstrap ${i}/${BOOTSTRAPS} done" | tee -a "$LOG"
        fi
    done
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${COND}] All bootstraps done" | tee -a "$LOG"

    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${COND}] Consolidating..." | tee -a "$LOG"
    nice -n 19 java -Xmx5G -jar "$JAR" \
        -o "$OUTDIR" \
        --consolidate \
        >> "$LOG" 2>&1
    cp "$OUTDIR/network.txt" "$DATA_DIR/network_${COND}.txt"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [${COND}] DONE -> $DATA_DIR/network_${COND}.txt" | tee -a "$LOG"
}

run_condition CD &
PID_CD=$!
run_condition Control &
PID_CONTROL=$!

echo "Started: CD(pid=$PID_CD) Control(pid=$PID_CONTROL)"
echo "Logs: $OUTPUT_DIR/CD/run.log, $OUTPUT_DIR/Control/run.log"

wait $PID_CD $PID_CONTROL
echo "[$(date '+%Y-%m-%d %H:%M:%S')] ALL CONDITIONS COMPLETE"
