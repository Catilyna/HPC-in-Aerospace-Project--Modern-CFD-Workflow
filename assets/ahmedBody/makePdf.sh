#!/bin/sh
cd "${0%/*}" || exit 1
set -e
echo "------------------------------------"
printf '%s\n' "Creating image folder"
echo "------------------------------------"
mkdir -p report/images
printf '\n'

echo "------------------------------------"
printf '%s\n' "Extracting mesh and run settings"
echo "------------------------------------"
python3 pythonScripts/generateReportSettings.py
python3 pythonScripts/generateReportMesh.py
printf '\n'

echo "------------------------------------"
printf '%s\n' "Creating VTK field" "visualisations"
echo "------------------------------------"
touch case.foam
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"
printf '%s\n' "Calculating y+ on the final solution"
runApplication -overwrite -suffix report-yPlus foamPostProcess \
    -solver incompressibleFluid -latestTime -func yPlus >/dev/null
runApplication -overwrite -suffix report-yPlus foamToVTK \
    -latestTime -fields '(yPlus)' -noInternal -noLinks >/dev/null
python3 pythonScripts/generateReportYPlus.py
if [ -f processor0/0/nSurfaceLayers ]; then
    printf '%s\n' "Exporting snappyHexMesh layer fields"
    runApplication -overwrite -suffix report-layerFields reconstructPar \
        -withZero -fields '(nSurfaceLayers thickness thicknessFraction)' -time 0 >/dev/null
    runApplication -overwrite -suffix report-layerFields foamToVTK \
        -time 0 -fields '(nSurfaceLayers thickness thicknessFraction)' \
        -noInternal -noLinks >/dev/null
fi
python3 pythonScripts/generateImages.py
printf '\n'

echo "------------------------------------"
printf '%s\n' "Generating plots from simulation" "data"
echo "------------------------------------"
python3 pythonScripts/generatePlots.py
printf '\n'

echo "------------------------------------"
printf '%s\n' "Compiling report"
echo "------------------------------------"
cd report
pdflatex -interaction=batchmode -halt-on-error report.tex > /dev/null
pdflatex -interaction=batchmode -halt-on-error report.tex > /dev/null
cd ..
printf '\n'

echo "================================================================="
echo " Complete! Report saved to: $(pwd)/report/report.pdf"
echo "================================================================="