#!/bin/sh
cd "${0%/*}" || exit 1
set -e
. ./workflowCommon.sh
mode=auto
plotsOnly=false
imagesOnly=false
while [ "$#" -gt 0 ]; do
    case "$1" in
        --no-pdf) mode=none;;
        --pdf) mode=required;;
        --plots-only) plotsOnly=true; mode=none;;
        --images-only) imagesOnly=true; mode=none;;
        -h|--help) printf '%s\n' 'Usage: ./makePdf.sh [--no-pdf | --pdf | --plots-only | --images-only]'; exit 0;;
        *) wf_die "Unknown option: $1";;
    esac
    shift
done
if $plotsOnly && $imagesOnly; then wf_die "Choose only one of --plots-only and --images-only"; fi
if $plotsOnly || $imagesOnly; then mode=none; fi
if [ "$mode" = required ]; then
    command -v pdflatex >/dev/null || wf_die 'pdflatex not found; use --no-pdf'
fi
mkdir -p report/images
touch case.foam
export MPLBACKEND=Agg
# VTK's headless EGL/OSMesa backend can be selected by the user via
# VTK_DEFAULT_OPENGL_WINDOW; do not assume a GPU/display is available.
failed=0
if ! $plotsOnly; then
    wf_run log.generateImages python3 pythonScripts/generateImages.py || failed=1
fi
if ! $imagesOnly; then
    wf_run log.generatePlots python3 pythonScripts/generatePlots.py || failed=1
fi
[ "$failed" = 0 ] || wf_die 'One or more image/plot tasks failed. Partial output retained; see logs.'
if [ "$mode" = none ]; then
    wf_done 'Requested image/plot tasks completed; PDF skipped by request'
    exit 0
fi
if ! command -v pdflatex >/dev/null; then
    wf_warn 'pdflatex not found; keeping images/plots without PDF'
    exit 0
fi
wf_stage 'Compile PDF report'
cd report
wf_run ../log.pdflatex.1 pdflatex -interaction=nonstopmode -halt-on-error report.tex
wf_run ../log.pdflatex.2 pdflatex -interaction=nonstopmode -halt-on-error report.tex
[ -s report.pdf ] || wf_die 'No PDF was produced'
wf_done "Report saved to $(pwd)/report.pdf"
