#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p dist
cp -R site/. dist/
for tool in tools/*; do
    [ -d "$tool" ] || continue
    "$tool/build.sh"
    destination="dist/${tool##*/}"
    mkdir -p "$destination"
    cp -R "$tool/web/." "$destination/"
done
