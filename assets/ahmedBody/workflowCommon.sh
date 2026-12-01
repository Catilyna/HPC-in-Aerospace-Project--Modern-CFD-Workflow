# Shared POSIX shell helpers for the Ahmed-body workflow.
wf_info() { printf '[CFD][INFO] %s\n' "$*"; }
wf_stage() { printf '\n[CFD][STEP] %s\n' "$*"; }
wf_warn() { printf '[CFD][WARN] %s\n' "$*" >&2; }
wf_error() { printf '[CFD][ERROR] %s\n' "$*" >&2; }
wf_done() { printf '[CFD][OK] %s\n' "$*"; }
wf_die() { wf_error "$*"; exit 1; }

# Keep detailed tool output in logs, and propagate the real exit status.
# Usage: wf_run log-file command [arguments ...]
wf_run() (
    log=$1; shift
    wf_stage "$* (log: $log)"
    if "$@" </dev/null >"$log" 2>&1; then
        wf_done "$log"
    else
        status=$?
        wf_error "Command failed ($status); see $log"
        tail -n 25 "$log" >&2
        exit "$status"
    fi
)
# Keep the cluster default; allow an explicit override for virtualized hosts.
wf_mpi() (
    log=$1; shift
    binding=${CFD_MPI_BIND_TO:-core}
    case "$binding" in core|none) ;; *) wf_die 'CFD_MPI_BIND_TO must be core or none';; esac
    wf_run "$log" mpirun --map-by core --bind-to "$binding" --nooversubscribe "$@"
)
wf_parallel() (
    log=$1; shift
    app=$1; shift
    wf_mpi "$log" -np "$nCores" "$app" -parallel "$@"
)
wf_check_cores() (
    case "$1" in ''|*[!0-9]*) wf_die 'MPI rank count must be an integer';; esac
    [ "$1" -ge 2 ] || wf_die 'This parallel workflow requires at least 2 MPI ranks'
    command -v python3 >/dev/null || wf_die 'python3 is required for CPU topology detection'
    # On a multi-node allocation local CPU topology is not the global capacity.
    python3 pythonScripts/checkCores.py "$1" || exit 1
    wf_mpi log.mpiPreflight -np "$1" true
)
wf_check_filesystem() (
    probe=$(mktemp -d .cfd-casecheck.XXXXXX) || exit 1
    trap 'rm -rf "$probe"' 0
    touch "$probe/lower"
    [ ! -e "$probe/LOWER" ] || wf_die 'Case directory is case-insensitive (phi/Phi). Copy the case to a Linux Docker filesystem.'
)
wf_prepare_initial() (
    [ ! -e 0 ] || wf_die '0 already exists; use a fresh case copy (or Allclean after backup).'
    mkdir 0
    # Do NOT copy the tracked phi template: its face count belongs to another mesh.
    for field in p k omega nut; do cp "0.orig/$field" "0/$field" || exit 1; done
    cp 0.orig/U.orig 0/U
)
