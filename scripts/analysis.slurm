#!/bin/bash
#SBATCH --job-name=FoF_Analysis
#SBATCH --partition=compute
#SBATCH --array=0-7
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=logs/analysis_%A_%a.out
#SBATCH --error=logs/analysis_%A_%a.err

set -euo pipefail

BASE="${SPH_DATA_ROOT:-$(realpath ..)}"
WORK="${SLURM_SUBMIT_DIR:-$PWD}"

cd "$WORK"

RUNS=(
"light_Collision/impact_40_200k/result"
"light_Collision/impact_46_200K/result"
"light_Collision/impact_52_200k/result"
"light_Collision/impact_56_200k/result"
"light_Collision/impact_60_200K/result"
"light_Collision/impact_65_200k/result"
"light_Collision/impact_70_200k/result"
"huge_collision/impact_65_huge/result"
)

NAMES=(LR40 LR46 LR52 LR56 LR60 LR65 LR70 HR65)

ID=$SLURM_ARRAY_TASK_ID
INPUT="$BASE/${RUNS[$ID]}"
NAME="${NAMES[$ID]}"

for FACTOR in 0.8 1.0 1.2; do

    OUT="$WORK/results/$NAME/fof_$FACTOR"
    mkdir -p "$OUT"

    echo "Processing $NAME with factor $FACTOR"

    "$WORK/tools/fof_$FACTOR" -H -m 2 \
        -i "$INPUT/impact.1500.h5" \
        -o "$OUT/fragments.out" \
        -l "$OUT/membership.txt"
python3 "$WORK/scripts/unified_analysis.py" \
    "$INPUT/impact.1500.h5" "$OUT"
done

echo "Completed $NAME"
