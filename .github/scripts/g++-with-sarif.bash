#!/usr/bin/env bash
# Run g++ and additionally write the diagnostics of each compiled file to ${SARIF_DIR}.
# 'make distcheck' refuses stray files in its build tree, and deletes that tree on success.

if [[ " $* " != *" -c "* || "$*" == *conftest* ]] ; then
    exec g++ "$@"
fi

exec g++ "-fdiagnostics-add-output=sarif:file=$(mktemp -u "${SARIF_DIR:?}/XXXXXXXXXXXX.sarif")" "$@"
