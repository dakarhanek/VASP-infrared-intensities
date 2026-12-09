#!/bin/bash
# Compatibility launcher for the original intensities.sh entry point.
exec python3 "$(dirname -- "${BASH_SOURCE[0]}")/intensities.py" "$@"
