#!/bin/sh
set -eu
cd "$(dirname "$0")"
for x in bounds track controls paired direct
do
    python3 -B "$x.py"
done
