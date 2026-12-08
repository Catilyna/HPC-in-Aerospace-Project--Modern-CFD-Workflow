#!/bin/bash
# Run inside the pinned OpenFOAM image, in a disposable checkout.
source /opt/openfoam14/etc/bashrc || exit 1
set -eo pipefail
ulimit -c 0
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(realpath "$1")
mkdir -p "$out"
case "$BENCH_ITERATIONS" in 50|100|200) ;; *) exit 2 ;; esac
case "$BENCH_REPEATS" in 2|3) ;; *) exit 2 ;; esac
case "$BENCH_MAX_RANKS" in 2|4) ;; *) exit 2 ;; esac
test "$WM_PROJECT_VERSION" = 14
command -v ps
# nproc must not inherit OpenMP thread limits intended for the solver.
logical=$(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc)
# Count distinct socket/core pairs among CPUs in this process's affinity.
allowed=$(awk '/^Cpus_allowed_list:/ {print $2}' /proc/self/status)
cores=$(lscpu -p=CPU,CORE,SOCKET | awk -F, -v allowed="$allowed" '
    BEGIN {
        n=split(allowed, ranges, ",")
        for (i=1; i<=n; i++) {
            m=split(ranges[i], b, "-")
            end=(m==2 ? b[2] : b[1])
            for (j=b[1]; j<=end; j++) visible[j]=1
        }
    }
    !/^#/ && ($1 in visible) && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ {
        seen[$3 "," $2]=1
    }
    END {for (k in seen) count++; print count+0}
')
available=$logical
if (( cores < available )); then available=$cores; fi
# Respect finite cgroup v2 CPU quota as well as affinity-visible cores.
if [[ -r /sys/fs/cgroup/cpu.max ]]; then
    read -r quota period < /sys/fs/cgroup/cpu.max
    if [[ "$quota" != max ]]; then
        slots=$(( quota / period ))
        if (( slots < available )); then available=$slots; fi
    fi
fi
# Record the topology even if the CPU allocation is insufficient.
{
    printf 'Allowed CPU list=%s\nLogical CPU capacity=%s\nVisible physical cores=%s\nUsable rank capacity=%s\n' \
        "$allowed" "$logical" "$cores" "$available"
    uname -a; lscpu; mpirun --version
    printf 'OpenFOAM=%s\n' "$WM_PROJECT_VERSION"
    for f in /sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max /proc/meminfo; do
        if [[ -r "$f" ]]; then echo "=== $f ==="; cat "$f"; fi
    done
} > "$out/environment.log" 2>&1
printf 'Logical CPU capacity=%s; visible cores=%s; usable ranks=%s\n' "$logical" "$cores" "$available"
(( available >= 2 )) || { echo 'At least two usable core-based MPI slots required; inspect environment.log' >&2; exit 1; }
ranks=(1 2)
if (( available >= 4 && BENCH_MAX_RANKS >= 4 )); then ranks+=(4); fi
for utility in getStlDim calculateWallLayers; do
    (cd "utilities/$utility" && wmake) 2>&1 | tee "$out/build-$utility.log"
    command -v "$utility"
done
root=$PWD
base="$root/assets/ahmedBody"
cd "$base"
foamDictionary -entry nCores -set 2 system/workflowParams
./Allrun.pre -c 2 -m S 2>&1 | tee "$out/mesh-workflow.log"
cp log.* "$out/"
mpirun -np 2 checkMesh -parallel > "$out/checkMesh-parallel.log" 2>&1
grep -F 'Mesh OK' "$out/checkMesh-parallel.log"
# Reconstruct the one reference mesh. Never regenerate it for each rank count.
reconstructPar -constant > "$out/reconstruct-mesh.log" 2>&1
grep -Eq '^End[[:space:]]*$' "$out/reconstruct-mesh.log"
rm -rf processor[0-9]* 0 postProcessing
cp -a 0.orig 0
# The tracked velocity template is named U.orig, not U.
mv 0/U.orig 0/U
# The main branch includes a stored nonuniform phi from another mesh.
# Generate a fresh common flux with potentialFoam; this is benchmark-only.
rm -f 0/phi 0/Phi
checkMesh > "$out/checkMesh-serial.log" 2>&1
grep -F 'Mesh OK' "$out/checkMesh-serial.log"
for log in "$out/checkMesh-parallel.log" "$out/checkMesh-serial.log"; do
    if grep -Eq 'Failed [1-9][0-9]* mesh checks' "$log"; then exit 1; fi
done
cells=$(awk '$1 == "cells:" { print $2; exit }' "$out/checkMesh-serial.log")
parallel_cells=$(awk '$1 == "cells:" { print $2; exit }' "$out/checkMesh-parallel.log")
[[ "$cells" =~ ^[0-9]+$ && "$cells" = "$parallel_cells" ]]
(( cells > 0 && cells <= $(foamDictionary -entry maxCells -value system/workflowParams) ))
foamDictionary -entry startFrom -set startTime system/controlDict
foamDictionary -entry startTime -set 0 system/controlDict
foamDictionary -entry endTime -set "$BENCH_ITERATIONS" system/controlDict
foamDictionary -entry writeInterval -set "$BENCH_ITERATIONS" system/controlDict
# Force identical outer iteration count; retain all other numerical settings
# and original function objects. This is not a convergence test.
foamDictionary -entry SIMPLE/residualControl -remove system/fvSolution
potentialFoam > "$out/potentialFoam.log" 2>&1
grep -Eq '^End[[:space:]]*$' "$out/potentialFoam.log"
for field in U p k omega nut phi; do test -s "0/$field"; done
rm -rf postProcessing
# Save the common mesh, fields and solver settings as a checksum manifest.
manifest() {
    find constant 0 system -type f ! -path system/decomposeParDict -print0 | sort -z | xargs -0 sha256sum
}
manifest > "$out/baseline.sha256"
cp system/controlDict "$out/controlDict.benchmark"
cp system/fvSolution "$out/fvSolution.benchmark"
printf 'iterations\t%s\nrepeats\t%s\nrequested_max_ranks\t%s\navailable_cpus\t%s\ncells\t%s\nranks\t%s\n' \
    "$BENCH_ITERATIONS" "$BENCH_REPEATS" "$BENCH_MAX_RANKS" "$available" "$cells" "${ranks[*]}" > "$out/plan.tsv"
printf 'repeat\tranks\twall_seconds\tpeak_sampled_rss_kib\trss_samples\n' > "$out/trials.tsv"
trial="$root/benchmark-trial"
# Sample summed RSS of foamRun processes only (shared pages may be counted twice).
# The time measure is elapsed monotonic time via Linux /proc/uptime.
clock_now() { awk '{print $1}' /proc/uptime; }
for ((rep=1; rep<=BENCH_REPEATS; rep++)); do
    # Reverse the order on alternate repetitions to reduce systematic order bias.
    order=("${ranks[@]}")
    if (( rep % 2 == 0 )); then
        order=(); for ((i=${#ranks[@]}-1;i>=0;i--)); do order+=("${ranks[i]}"); done
    fi
    for p in "${order[@]}"; do
        id="r${rep}-p${p}"
        cd "$root"
        rm -rf "$trial"
        mkdir -p "$trial"
        cp -a "$base/constant" "$base/system" "$base/0" "$trial/"
        cd "$trial"
        manifest > "$out/$id.sha256"
        cmp "$out/baseline.sha256" "$out/$id.sha256"
        foamDictionary -entry numberOfSubdomains -set "$p" system/decomposeParDict
        if (( p > 1 )); then
            decomposePar -force > "$out/$id-decompose.log" 2>&1
            grep -Eq '^End[[:space:]]*$' "$out/$id-decompose.log"
            cmd=(mpirun --map-by core --bind-to none --nooversubscribe -np "$p" foamRun -parallel)
        else
            cmd=(foamRun)
        fi
        echo "Trial $id: ${cmd[*]}"
        start=$(clock_now)
        "${cmd[@]}" > "$out/$id-solver.log" 2>&1 &
        solver_pid=$!
        peak=0; samples=0
        while kill -0 "$solver_pid" 2>/dev/null; do
            rss=$( { ps -C foamRun -o rss= || true; } | awk '{sum+=$1} END{print sum+0}')
            if (( rss > 0 )); then
                samples=$((samples+1))
                if (( rss > peak )); then peak=$rss; fi
            fi
            sleep 0.5
        done
        status=0; wait "$solver_pid" || status=$?
        finish=$(clock_now)
        (( status == 0 )) || { tail -n 40 "$out/$id-solver.log"; exit "$status"; }
        grep -Eq '^End[[:space:]]*$' "$out/$id-solver.log"
        (( peak > 0 && samples > 0 ))
        elapsed=$(awk -v a="$start" -v b="$finish" 'BEGIN {printf "%.2f", b-a}')
        printf '%s\t%s\t%s\t%s\t%s\n' "$rep" "$p" "$elapsed" "$peak" "$samples" >> "$out/trials.tsv"
        # Preserve evidence but not the large decomposed fields.
        test -s postProcessing/forceCoeffs/0/forceCoeffs.dat
        cp postProcessing/forceCoeffs/0/forceCoeffs.dat "$out/$id-forceCoeffs.dat"
        if (( p == 1 )); then final="$BENCH_ITERATIONS"; else final="processor0/$BENCH_ITERATIONS"; fi
        for field in U p k omega; do test -s "$final/$field"; done
        echo "Completed $id in ${elapsed}s; sampled peak summed RSS ${peak} KiB"
    done
done
cd "$root"
rm -rf "$trial"
