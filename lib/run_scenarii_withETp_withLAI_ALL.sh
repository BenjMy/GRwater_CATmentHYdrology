#!/usr/bin/env bash
# Deprecated: the batch runner is now run_batch.py (same flags, same run order, same
# skip-if-done check). This wrapper only keeps old command lines working.
exec python3 "$(dirname "${BASH_SOURCE[0]}")/run_batch.py" "$@"
