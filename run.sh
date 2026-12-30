#!/usr/bin/env bash
# run.sh -- runs the parts (one folder for each computer-assisted lemma, section or suite) and reports on a run.
#
#   ./run.sh list                                   the parts and their steps
#   ./run.sh start [options] [PART ...]             start a run in the background (all parts, or those named)
#        --workers N    worker processes of each search and dimer group (default 4)
#        --jobs J       steps run at the same time (default 2); the run uses about N x J processes
#        --python FILE  the Python to use (default python3); it needs python-flint, sympy and numpy
#        --nice N       niceness of the run (default 10)
#   ./run.sh status [RUN]                           what has finished, what is running
#   ./run.sh verify [RUN]                           the verdict; exit status 0 only if every step has passed
#
# The folder checks/ holds checks of the manuscript's text.  They are not parts, and run.sh does not run them.
#
# A run writes runs/RUN/PART/STEP.txt for every step; RUN is the UTC time of its start.  A step has passed when
# the last line of its file begins with "RESULT: PASS".  Searches write a checkpoint after every round; starting
# again with RUN=<run> ./run.sh start ... resumes that run and skips the steps that have passed.
set -u
ROOT=$(cd "$(dirname "$0")" && pwd)
die() { echo "run.sh: $*" >&2; exit 1; }
parts() { (cd "$ROOT" && ls -d lemma-* theorem-* two-pentagons-in-contact mathematica-suite 2> /dev/null | sort -V); }
newest() { ls -1 "$ROOT/runs" 2> /dev/null | sort | tail -n 1; }
rundir() { local id=${1:-$(newest)}; [ -n "$id" ] && [ -d "$ROOT/runs/$id" ] || die "no such run: ${id:-(none)}"; echo "$ROOT/runs/$id"; }
passed() { [ -f "$1" ] && tail -n 1 "$1" | grep -q '^RESULT: PASS'; }

cmd=${1:-}; [ $# -gt 0 ] && shift
case "$cmd" in
list)
  PY=${PY:-python3}
  for p in $(parts); do echo "$p"; "$PY" "$ROOT/$p/run.py" --list | sed 's/^/    /'; done ;;
start)
  WORKERS=4; JOBS=2; PY=python3; NICE=10; SEL=()
  while [ $# -gt 0 ]; do
    case "$1" in
      --workers) WORKERS=$2; shift 2 ;; --jobs) JOBS=$2; shift 2 ;; --python) PY=$2; shift 2 ;; --nice) NICE=$2; shift 2 ;;
      -*) die "unknown option $1" ;;
      *) [ -f "$ROOT/$1/run.py" ] || die "no part $1"; SEL+=("${1%/}"); shift ;;
    esac
  done
  "$PY" -c 'import flint, sympy, numpy' 2> /dev/null || die "$PY lacks python-flint, sympy or numpy"
  [ ${#SEL[@]} -gt 0 ] || while read -r p; do SEL+=("$p"); done < <(parts)
  ID=${RUN:-$(date -u +%Y%m%dT%H%M%SZ)}; D="$ROOT/runs/$ID"; mkdir -p "$D"
  : > "$D/plan.txt"
  for p in "${SEL[@]}"; do "$PY" "$ROOT/$p/run.py" --list | while read -r s; do printf '%s\t%s\n' "$p" "$s" >> "$D/plan.txt"; done; done
  { echo "run $ID"; echo "commit $(cd "$ROOT" && git rev-parse HEAD 2> /dev/null || echo unknown)$(cd "$ROOT" && [ -n "$(git status --porcelain 2> /dev/null | grep -v '^?? runs/')" ] && echo ' (with local changes)')"
    echo "workers $WORKERS, jobs $JOBS, niceness $NICE"; uname -srm
    "$PY" -c 'import sys, flint, sympy, numpy; print("python %s, python-flint %s, sympy %s, numpy %s" % (sys.version.split()[0], flint.__version__, sympy.__version__, numpy.__version__))'; } > "$D/run.txt"
  # the worker script carries its settings itself: a tmux server that is already running does not pass on the caller's environment
  { printf 'ROOT=%q; D=%q; PY=%q; WORKERS=%q; JOBS=%q; NICE=%q\n' "$ROOT" "$D" "$PY" "$WORKERS" "$JOBS" "$NICE"
    cat << 'WORK'
export ROOT D PY WORKERS
one='p=$1; s=$2; f="$D/$p/$s.txt"; mkdir -p "$D/$p" "$D/ckpt"; if [ -f "$f" ] && tail -n 1 "$f" | grep -q "^RESULT: PASS"; then exit 0; fi; "$PY" "$ROOT/$p/run.py" "$s" "$WORKERS" "ckpt=$D/ckpt" resume > "$f" 2>&1; exit 0'
tr '\t' '\n' < "$D/plan.txt" | nice -n "$NICE" xargs -d '\n' -n 2 -P "$JOBS" bash -c "$one" _
date -u +%Y-%m-%dT%H:%M:%SZ > "$D/finished.txt"
WORK
  } > "$D/work.sh"
  if command -v tmux > /dev/null; then tmux new-session -d -s "iceray-$ID" "bash '$D/work.sh'" && echo "started run $ID in tmux session iceray-$ID"
  else nohup bash "$D/work.sh" > /dev/null 2>&1 & echo "started run $ID in the background (no tmux here)"; fi
  echo "$(wc -l < "$D/plan.txt" | tr -d ' ') steps; follow with ./run.sh status" ;;
status|verify)
  D=$(rundir "${1:-}"); cat "$D/run.txt"; n=0; ok=0; bad=0; cur=""
  while IFS=$'\t' read -r p s; do
    n=$((n + 1)); f="$D/$p/$s.txt"
    if passed "$f"; then st=PASS; ok=$((ok + 1))
    elif [ -f "$f" ] && tail -n 1 "$f" | grep -q '^RESULT:'; then st=FAIL; bad=$((bad + 1))
    elif [ -f "$f" ]; then if [ -f "$D/finished.txt" ]; then st="NO RESULT"; bad=$((bad + 1)); else st=running; fi
    else st="not started"; fi
    [ "$p" = "$cur" ] || { echo "$p"; cur=$p; }
    printf '    %-10s %s\n' "$st" "$s"
  done < "$D/plan.txt"
  if [ -f "$D/finished.txt" ]; then echo "finished $(cat "$D/finished.txt")"; else echo "not finished"; fi
  if [ "$ok" -eq "$n" ] && [ "$n" -gt 0 ]; then echo "VERDICT: COMPLETE AND PASSING ($ok of $n steps)"; exit 0; fi
  echo "VERDICT: NOT COMPLETE ($ok of $n steps passed, $bad failed or without a result)"; [ "$cmd" = status ] && exit 0; exit 1 ;;
*) sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//' ;;
esac
