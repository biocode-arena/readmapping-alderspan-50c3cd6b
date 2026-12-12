#!/bin/sh
set -eu
if [ "$#" -ne 4 ]; then
    echo "usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>" >&2
    exit 2
fi
mapper_dir=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
exec "$mapper_dir/alder-map" "$@"
