#!/usr/bin/env bash
# Acceptance test for the oxo-flow-auto-sra-rnaseq-pipeline port.
# Usage: bash test/run.sh            (uses ./main.oxoflow and ./main_encode.oxoflow)
# Local: OXO=/Users/wsx/Documents/GitHub/oxo-community/bin/oxo-flow bash test/run.sh
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}

check_wf() {
    local wf=$1
    echo "==> validate $wf"
    "$OXO" validate "$wf"

    echo "==> lint $wf (warnings are acceptable, errors are not)"
    "$OXO" lint "$wf"

    echo "==> dry-run $wf with default config"
    # Engine headline wording changed in oxo-flow 0.20.1 (Traitome/oxo-flow#432):
    # "would execute" became "Plan: would run: N | skip: M | ...". Accept either.
    "$OXO" dry-run "$wf" > /tmp/oxo-dryrun-$$.txt 2>&1
    grep -qE "would (execute|run)" /tmp/oxo-dryrun-$$.txt

    echo "==> debug $wf: expanded commands contain no literal {wildcards}"
    "$OXO" debug "$wf" | grep -q '{sample}' && { echo "unexpanded wildcards in debug output"; exit 1; } || true
    "$OXO" debug "$wf" | grep -q '{config\.' && { echo "unexpanded config placeholders in debug output"; exit 1; } || true
}

echo "==> no localrule = true (the slurm cluster path rejects local rules)"
if grep -nE '^[[:space:]]*localrule[[:space:]]*=[[:space:]]*true' main.oxoflow main_encode.oxoflow; then
    echo "localrule = true found; remove it so --profile slurm can run" >&2
    exit 1
fi

echo "==> no lifecycle/exec hooks (engine 0.36 rejects them on the cluster path, #1599)"
if grep -nE '^[[:space:]]*(on_error|on_success|pre_exec)[[:space:]]*=' main.oxoflow main_encode.oxoflow; then
    echo "lifecycle/exec hook found; inline it or wait for cluster hook support (Traitome/oxo-flow#1599)" >&2
    exit 1
fi

check_wf main.oxoflow
check_wf main_encode.oxoflow

echo "==> slurm profile resolves"
"$OXO" dry-run main.oxoflow --profile slurm > /tmp/oxo-dryrun-$$.txt 2>&1
grep -q "Applied config values from profile 'slurm'" /tmp/oxo-dryrun-$$.txt

echo "==> executed runtime suite (scripts, shells, failure injection, rerun, engine integration)"
PYTHON=${PYTHON:-python3}
OXO="$OXO" "$PYTHON" -m unittest discover -s test -p 'test_*.py' -v

echo "PASS"
