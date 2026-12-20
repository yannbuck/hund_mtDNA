#!/bin/bash

# compare every sample control-region consensus against every HPT reference in one multi-FASTA and report the best match
# command: bash hpt_assign.sh fasta_folder/ haplotype_crs.fa hpt_assign.tsv
# columns: SAMPLE  HPT_MATCH  NEW_CR_CH  NEW_CR_ER  NEW_CR_SB  NEW_CR_N  NEW_CR_GAP

FASTA_FOLD="$1"; HPT_FILE="$2"; OUTPUT="$3"

####### THRESHOLDS #######
MIN_CALLED_PCT=80   # at least this % of the aligned control region must be called (not N or gap), otherwise unresolved
MIN_IDENTITY=97     # below this % identity the best hpt is kept but flagged Low_identity

####### CHECKS #######
# all three arguments given, showing what was given if not
[ -z "$FASTA_FOLD" ] || [ -z "$HPT_FILE" ] || [ -z "$OUTPUT" ] && { echo "Missing argument(s) - given: fasta folder='$FASTA_FOLD' hpt file='$HPT_FILE' output='$OUTPUT' ❌"; exit 1; }
# input folder and reference file exist
[ -d "$FASTA_FOLD" ] || { echo "ERROR: Fasta folder not found: $FASTA_FOLD ❌"; exit 1; }
[ -f "$HPT_FILE" ]   || { echo "ERROR: HPT multi-FASTA not found: $HPT_FILE ❌"; exit 1; }

# stretcher (global pairwise alignment) comes from emboss; on the cluster is a module
module load emboss/6.6.0 2>/dev/null
command -v stretcher &>/dev/null || { echo "ERROR: stretcher not found. ❌"; exit 1; }

# count hpt references (one '>' header each)
HPT_COUNT=$(grep -c '^>' "$HPT_FILE")
(( HPT_COUNT > 0 )) || { echo "ERROR: No HPT references found in $HPT_FILE ❌"; exit 1; }

# list the sample fastas, plain or gzipped; nullglob = a pattern with no matches expands to nothing
shopt -s nullglob
fa_files=("$FASTA_FOLD"/*.fa "$FASTA_FOLD"/*.fa.gz)
(( ${#fa_files[@]} > 0 )) || { echo "ERROR: No .fa or .fa.gz files found in $FASTA_FOLD ❌"; exit 1; }

####### INIT #######
# header line of the output table
echo -e "SAMPLE\tHPT_MATCH\tNEW_CR_CH\tNEW_CR_ER\tNEW_CR_SB\tNEW_CR_N\tNEW_CR_GAP" > "$OUTPUT"
echo "Fasta folder: $FASTA_FOLD (${#fa_files[@]} samples)"
echo "HPT file:     $HPT_FILE ($HPT_COUNT references)"
echo "Output:       $OUTPUT"
# folder that keeps the stretcher output of each sample's winning hpt
STRETCHER_NEW_DIR="${FASTA_FOLD}/stretcher_round2"
mkdir -p "$STRETCHER_NEW_DIR"

# turn the multi-fasta into one "name<TAB>sequence" line per hpt (sequence lines joined, whitespace removed)
hpt_table() { awk '/^>/ { if (seq != "") print header "\t" seq; header = substr($0, 2); seq = ""; next } { gsub(/[[:space:]]/, ""); seq = seq $0 } END { if (seq != "") print header "\t" seq }' "$1"; }

####### MAIN SAMPLE LOOP #######
for CONS_CR in "${fa_files[@]}"; do

    # gzipped sample: unzip to a temporary file for stretcher
    TMPFILE=""
    if [[ "$CONS_CR" == *.gz ]]; then
        TMPFILE=$(mktemp /tmp/cr_check_XXXXXX.fa); gunzip -c "$CONS_CR" > "$TMPFILE"; FA="$TMPFILE"
    else
        FA="$CONS_CR"
    fi

    # sample name = file name without .gz, .fa and _consensus_cr
    SAMPLE_NAME=$(basename "$CONS_CR"); SAMPLE_NAME="${SAMPLE_NAME%.gz}"; SAMPLE_NAME="${SAMPLE_NAME%.fa}"; SAMPLE_NAME="${SAMPLE_NAME%_consensus_cr}"
    echo -e "\nProcessing: $SAMPLE_NAME"

    # sample sequence as one upper-case string, and its number of Ns
    CR_SEQ=$(grep -v '^>' "$FA" | tr -d '\n' | tr '[:lower:]' '[:upper:]')
    CR_N=$(echo -n "$CR_SEQ" | tr -cd 'N' | wc -c | tr -d ' ')

    # best match so far for this sample; -1 so the first usable hpt always wins
    BEST_PCT_NUM="-1"; BEST_ER="N/A"; BEST_SUBS="N/A"; BEST_N="$CR_N"; BEST_GAPS="N/A"
    BEST_HPT="unresolved"; BEST_SEQ=""; TIE_HPTS=""

    ####### EACH HPT #######
    while IFS=$'\t' read -r HPT_NAME HPT_SEQ; do

        # write this hpt to a temporary fasta and align the sample to it
        REF_TMPFILE=$(mktemp /tmp/hpt_check_XXXXXX.fa); STRETCHER_OUT=$(mktemp /tmp/stretcher_XXXXXX.out)
        printf ">%s\n%s\n" "$HPT_NAME" "$HPT_SEQ" > "$REF_TMPFILE"
        stretcher -asequence "$REF_TMPFILE" -bsequence "$FA" -aformat3 markx3 -outfile "$STRETCHER_OUT" 2>/dev/null

        # only if stretcher wrote an alignment
        if [ -s "$STRETCHER_OUT" ]; then
            # matches / alignment length from the first Identity line, gaps from the first Gaps line
            read -r MATCH ALEN GAPS < <(awk '
                /Identity/ && !i { if (match($0, /[0-9]+\/[0-9]+/)) { split(substr($0, RSTART, RLENGTH), a, "/"); m = a[1]; l = a[2] }; i = 1 }
                /Gaps/     && !g { if (match($0, /[0-9]+\/[0-9]+/)) { split(substr($0, RSTART, RLENGTH), b, "/"); gp = b[1] }; g = 1 }
                END { print m + 0, l + 0, gp + 0 }' "$STRETCHER_OUT")

            # substitutions = aligned positions that are not matches, Ns or gaps (never below 0)
            SUBS=$(( ALEN - MATCH - CR_N - GAPS )); (( SUBS < 0 )) && SUBS=0
            # comparable positions = alignment length minus the sample's Ns
            DEN=$(( ALEN - CR_N ))

            if (( ALEN > 0 && DEN > 0 )); then
                # error rate, identity, % called (not N or gap), and whether this hpt beats or ties the best so far
                read -r ER PCT_NUM IS_BETTER IS_TIE < <(awk -v s="$SUBS" -v m="$MATCH" -v d="$DEN" -v g="$GAPS" -v a="$ALEN" -v b="$BEST_PCT_NUM" -v mc="$MIN_CALLED_PCT" '
                    BEGIN { pct = sprintf("%.4f", m / d * 100); called = (d - g) / a * 100
                            printf "%.2f%% %s %d %d\n", s / d * 100, pct, (called >= mc && pct + 0 > b + 0), (called >= mc && pct + 0 == b + 0) }')

                # higher identity: new best match, tie list restarts with it
                if (( IS_BETTER )); then
                    BEST_PCT_NUM="$PCT_NUM"; BEST_ER="$ER"; BEST_SUBS="$SUBS"; BEST_N="$CR_N"; BEST_GAPS="$GAPS"
                    BEST_HPT="$HPT_NAME"; BEST_SEQ="$HPT_SEQ"; TIE_HPTS="$HPT_NAME"
                # same identity as the best: add to the tie list
                elif (( IS_TIE )) && [ "$BEST_HPT" != "unresolved" ]; then
                    TIE_HPTS="${TIE_HPTS},${HPT_NAME}"
                fi
            fi
        fi
        # remove this hpt's temporary files
        rm -f "$STRETCHER_OUT" "$REF_TMPFILE"

    done < <(hpt_table "$HPT_FILE")

    ####### DECIDE: PASSED/TIE/LOW/ FAILED #######
    if [ "$BEST_HPT" == "unresolved" ]; then
        BEST_CH="Failed"
        echo "Too few called bases in control region (< ${MIN_CALLED_PCT}% not N or gap), unresolved ❌"
    # two or more hpts share the best identity
    elif [[ "$TIE_HPTS" == *,* ]]; then
        echo "Tie between ${TIE_HPTS} (${BEST_PCT_NUM}% identical), HPT not assigned ⚠️"
        BEST_HPT="tie_${TIE_HPTS//,/_}"; BEST_CH="Tie"
    # best hpt below the identity threshold
    elif awk -v a="$BEST_PCT_NUM" -v m="$MIN_IDENTITY" 'BEGIN { exit !(a < m) }'; then
        BEST_CH="Low_identity"
        echo "Best match ${BEST_HPT} only ${BEST_PCT_NUM}% identical (< ${MIN_IDENTITY}%), flagged ⚠️"
    # one clear best hpt above the threshold
    else
        BEST_CH="Passed"
        echo "Best match ${BEST_HPT} (${BEST_PCT_NUM}% identical) ✅"
    fi

    ####### KEEP THE STRETCHER ALIGNMENT OF THE ASSIGNED HPT #######
    # rerun stretcher once for the winner and save its output in stretcher_round2/
    if [[ "$BEST_CH" == "Passed" || "$BEST_CH" == "Low_identity" ]]; then
        REF_TMPFILE=$(mktemp /tmp/hpt_best_XXXXXX.fa)
        printf ">%s\n%s\n" "$BEST_HPT" "$BEST_SEQ" > "$REF_TMPFILE"
        stretcher -asequence "$REF_TMPFILE" -bsequence "$FA" -aformat3 markx3 -outfile "${STRETCHER_NEW_DIR}/${SAMPLE_NAME}_${BEST_HPT}_cr_out.stretcher" 2>/dev/null
        rm -f "$REF_TMPFILE"
    fi

    # one output row per sample
    echo -e "${SAMPLE_NAME}\t${BEST_HPT}\t${BEST_CH}\t${BEST_ER}\t${BEST_SUBS}\t${BEST_N}\t${BEST_GAPS}" >> "$OUTPUT"
    # remove the temporary unzipped sample (if any)
    [ -n "$TMPFILE" ] && rm -f "$TMPFILE"
done

echo -e "\n$(date): HPT-processing done, results in $OUTPUT ✅"
