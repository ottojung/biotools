#!/bin/sh
set -eu
cd "$(dirname "$0")"
wasm-pack build --target web --out-dir web/pkg --out-name biotools --release --no-opt --no-pack . -- --locked
