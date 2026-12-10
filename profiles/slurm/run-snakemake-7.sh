#!/usr/bin/env bash
set -euo pipefail

profile_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)

if ! snakemake_path=$(type -P snakemake); then
    echo "Activate the Snakemake 7.32.4 environment before running this launcher." >&2
    exit 1
fi

if ! sacct_path=$(type -P sacct) || [[ "$sacct_path" == "$profile_dir/bin/sacct" ]]; then
    echo "The launcher needs the original SLURM sacct executable on PATH." >&2
    exit 1
fi

# Use the same local time convention as sacct. Keep the start fixed across
# every poll in this invocation, even after the calendar date changes.
MAVISP_SLURM_ACCOUNTING_START=$(date '+%Y-%m-%dT%H:%M:%S')
export MAVISP_SLURM_ACCOUNTING_START
export MAVISP_REAL_SACCT="$sacct_path"
export PATH="$profile_dir/bin:$PATH"

exec "$snakemake_path" "$@"
