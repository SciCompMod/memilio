#!/bin/bash
# Execute the five architecture notebooks one after another
cd /localdata1/gare_ti/memilio
source /localdata1/gare_ti/.venv/bin/activate

for nb in architectures_Baseline.ipynb architectures_ARMA.ipynb architectures_WaveNet.ipynb \
          architectures_STAEformer.ipynb architectures_modified_STAEformer.ipynb
do
    echo "=== $(date '+%F %T') start $nb"
    if jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=-1 "$nb"
    then
        echo "=== $(date '+%F %T') done $nb"
    else
        echo "=== $(date '+%F %T') FAILED $nb"
    fi
done