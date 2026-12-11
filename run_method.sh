#!/bin/sh
set -eu
cd "$(dirname "$0")"
exec python -B reproduce.py "$@"
