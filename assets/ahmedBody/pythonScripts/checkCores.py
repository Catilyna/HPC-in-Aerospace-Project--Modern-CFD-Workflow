"""Conservative local physical-core limit; MPI validates the actual allocation."""
import os
import subprocess
import sys
from pathlib import Path


def physical_cores(sysroot=Path('/sys/devices/system/cpu'), affinity=None):
    if affinity is None and hasattr(os, 'sched_getaffinity'):
        affinity = os.sched_getaffinity(0)
    if affinity is not None:
        try:
            # Threads sharing a core report the same sibling list, even if only
            # one of those threads is in the current cpuset.
            siblings = {(sysroot / f'cpu{cpu}/topology/thread_siblings_list').read_text().strip()
                        for cpu in affinity}
            if siblings and '' not in siblings:
                return len(siblings)
        except OSError:
            pass
        return None  # logical count is not a physical-core count
    if sys.platform == 'darwin':
        try:
            return int(subprocess.check_output(['sysctl', '-n', 'hw.physicalcpu'], text=True))
        except (OSError, ValueError, subprocess.SubprocessError):
            pass
    return None


def main():
    requested = int(sys.argv[1])
    # MPI's allocation is authoritative for multi-node jobs. A local count
    # would incorrectly reject valid distributed runs.
    if int(os.environ.get('SLURM_JOB_NUM_NODES', os.environ.get('SLURM_NNODES', '1'))) > 1:
        print('[CFD][INFO] Multi-node Slurm allocation: checking rank capacity with MPI')
        return 0
    cores = physical_cores()
    if cores is None:
        print('[CFD][WARN] Physical topology unavailable; checking rank capacity with MPI')
        return 0
    print(f'[CFD][INFO] Requested {requested} MPI ranks, {cores} visible physical cores')
    if requested > cores:
        print('[CFD][ERROR] Requested ranks exceed the local physical-core count', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
