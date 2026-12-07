#!/bin/bash

USER_NAME="$USER"

printf "\n# ---------- Current Available Node details -------------------------------------------------------\n"
pbsnodes -aSj | grep free
qstat -u $USER_NAME

echo ""
echo "-------------ongoing last calc.------------------------------------------------------------------------"
{
    printf "JOB_ID\tNAME\tUSER\tQUEUE(node:ncpus)\tREQ_TIME\tELAP_TIME\tREMAINING\n"

    # Get last 10 running jobs (strictly checking status column $5 == "R")
    LAST_RUNNING=$(qstat | awk '$5 == "R" {print $1}' | tail -10)

    for JID in $LAST_RUNNING; do
        INFO=$(qstat -f "$JID" | sed ':a;N;$!ba;s/\n\t//g')

        NAME=$(echo "$INFO"  | awk -F' = ' '/Job_Name =/ {print $2; exit}')
        OWNER=$(echo "$INFO" | awk -F' = ' '/Job_Owner =/ {split($2, a, "@"); print a[1]; exit}')
        QUEUE=$(echo "$INFO" | awk -F' = ' '/queue =/ {print $2; exit}')
        REQ=$(echo "$INFO"   | awk -F' = ' '/Resource_List.walltime =/ {print $2; exit}')
        ELAP=$(echo "$INFO"  | awk -F' = ' '/resources_used.walltime =/ {print $2; exit}')

        # Bracketed text of the comment, e.g. (node10:ncpus=12)
        COMMENT=$(echo "$INFO" | grep "comment" | sed 's/.*comment = //')
        NODEINFO=$(echo "$COMMENT" | grep -o "([^)]*)" | tr '\n' ' ')

        REQ=${REQ:-N/A}
        ELAP=${ELAP:-00:00:00}

        REM=$(awk -v req="$REQ" -v elap="$ELAP" '
        function to_sec(t, a) {
            split(t, a, ":")
            return a[1]*3600 + a[2]*60 + a[3]
        }
        BEGIN {
            if (req == "N/A") { print "N/A"; exit }
            rem = to_sec(req) - to_sec(elap)
            if (rem < 0) rem = 0
            printf "%02d:%02d:%02d", int(rem/3600), int((rem%3600)/60), rem%60
        }')

        printf "\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$JID" "$NAME" "$OWNER" "$QUEUE $NODEINFO" "$REQ" "$ELAP" "$REM"
    done
} | column -t -s $'\t'

printf "\n-------------my calculation----------------------------------------------------------------------------\n"
qstat -x | grep "$USER_NAME" | tail -5

echo ""
echo "-------------running jobs table------------------------------------------------------------------------"

# Numeric job ids only (text before the first dot) for running jobs of the user
JOB_IDS=$(qstat -u $USER_NAME | awk '$10 == "R" {split($1, a, "."); print a[1]}')

{
    printf "JOB_ID\tCOMMENT\tPWD\n"

    for ID in $JOB_IDS; do
        # Join wrapped lines (continuation lines start with a TAB)
        INFO=$(qstat -fx "$ID" | sed ':a;N;$!ba;s/\n\t//g')

        COMMENT=$(echo "$INFO" | grep "comment" | sed 's/.*comment = //')
        WORKDIR=$(echo "$INFO" | grep -o "PBS_O_WORKDIR=[^,]*" | sed 's/PBS_O_WORKDIR=//')

        printf "%s\t%s\t%s\n" "$ID" "$COMMENT" "$WORKDIR"
    done
} | column -t -s $'\t'

echo ""
echo ""
