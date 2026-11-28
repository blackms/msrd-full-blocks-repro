#!/bin/sh
# Run one command of the package and keep its output.
#   usage: run.sh [-a] LOG command [args...]
# stdout goes to LOG, stderr to LOG.err, the wall-clock time (seconds) and the command line to LOG.time.
# With -a everything is appended (several cells written to the same log).  The exit status is the command's.
append=0
if [ "$1" = "-a" ]; then append=1; shift; fi
log=$1; shift
mkdir -p "$(dirname "$log")"
if [ $append -eq 0 ]; then : > "$log"; : > "$log.err"; : > "$log.time"; fi
t0=$(date +%s.%N)
"$@" >> "$log" 2>> "$log.err"
rc=$?
t1=$(date +%s.%N)
printf '%s s\trc=%s\t%s\n' "$(echo "$t1 $t0" | awk '{printf "%.2f", $1 - $2}')" "$rc" "$*" >> "$log.time"
if [ $rc -ne 0 ]; then echo "FAILED (rc=$rc): $*  -- see $log.err" >&2; fi
exit $rc
