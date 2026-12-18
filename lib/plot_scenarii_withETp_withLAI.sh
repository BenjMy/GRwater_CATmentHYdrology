#!/usr/bin/env bash
# Kept for backward compatibility: the post-processor is now run_post_process.py (same options).
exec python "$(dirname "$0")/run_post_process.py" "$@"
