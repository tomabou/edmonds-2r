#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
lake build
modules=()
for source in *.lean; do
    modules+=("${source%.lean}")
done
lake env leanchecker --verbose "${modules[@]}"
