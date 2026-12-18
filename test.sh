#!/bin/sh
set -eu
cd "$(dirname "$0")"
for tool in tools/*; do
    [ -d "$tool" ] || continue
    "$tool/test.sh"
done
