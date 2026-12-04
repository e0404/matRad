#!/usr/bin/env bash
set -euo pipefail

if [[ -z "${EGS_HOME:-}" || -z "${HEN_HOUSE:-}" ]]; then
    echo "EGSnrc environment not set (EGS_HOME, HEN_HOUSE)." >&2
    exit 1
fi

# usage: runEdknrc.sh <outputDir> [pegsFile] [input.egsinp ...]
# Runs all inputs in egsinp/ in parallel, or only the given input files.
inpDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/egsinp"
outDir="${1:?usage: runEdknrc.sh <outputDir> [pegsFile] [input.egsinp ...]}"
pegs="${2:-521icru}"
shift $(($# < 2 ? $# : 2))
appDir="${EGS_HOME%/}/edknrc"
if [[ $# -gt 0 ]]; then
    inputs=("$@")
else
    inputs=("$inpDir"/*.egsinp)
fi

mkdir -p "$outDir"
outDir="$(cd "$outDir" && pwd)"

runOne() {
    local file="$1"
    local name start end
    name="$(basename "$file" .egsinp)"
    cp "$file" "$appDir/"
    start=$(date +%s)
    (cd "$appDir" && nice -n 19 edknrc -i "$name" -p "$pegs" > "$outDir/$name.log" 2>&1)
    end=$(date +%s)
    for ext in egslst egsdat errors angplot radplot; do
        [[ -f "$appDir/$name.$ext" ]] && mv "$appDir/$name.$ext" "$outDir/"
    done
    rm -f "$appDir/$name.egsinp" "$appDir/$name.keV"
    echo "$name $((end - start))" >> "$outDir/walltime.txt"
}

for f in "${inputs[@]}"; do
    runOne "$f" &
done
wait
