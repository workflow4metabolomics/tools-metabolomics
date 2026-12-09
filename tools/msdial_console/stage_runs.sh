#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

mkdir input
# MS-DIAL appends a timestamp and, for multi-energy data, a collision-energy
# identifier to intermediate filenames. Leave room for those suffixes.
sidecar_suffix='_YYYYMMDDHHMM_2147483647.dcl'
name_max=$(getconf NAME_MAX input)
stem_limit=$((name_max - ${#sidecar_suffix}))

declare -a stems=() paths=()
declare -A reserved=() next_suffix=()
while IFS=$'\t' read -r stem path || [[ -n $stem ]]; do
    if (( ${#stem} > stem_limit )); then
        checksum=$(printf '%s' "$stem" | sha256sum)
        short="${stem:0:stem_limit-13}_${checksum:0:12}"
        printf 'Shortened MS-DIAL sample name %s to %s\n' "$stem" "$short" >&2
        stem=$short
    fi
    stems+=("$stem")
    paths+=("$path")
    reserved[${stem,,}]=1
    # MS-DIAL writes AlignResult-<timestamp>.mdmsp in the same directory.
    if [[ ${stem,,} =~ ^alignresult-[0-9]+$ ]]; then
        next_suffix[${stem,,}]=2
    fi
done < "$1"

# Reserve every input name first so a duplicate of 'peak' cannot take the
# name of a later input that is already called 'peak_2'.
for i in "${!stems[@]}"; do
    stem=${stems[i]}
    key=${stem,,}
    sample=$stem
    if [[ -v next_suffix[$key] ]]; then
        number=${next_suffix[$key]}
        while true; do
            suffix="_$number"
            sample="${stem:0:stem_limit-${#suffix}}$suffix"
            ((number += 1))
            [[ -v reserved[${sample,,}] ]] || break
        done
        next_suffix[$key]=$number
        reserved[${sample,,}]=1
    else
        next_suffix[$key]=2
    fi
    ln -s -- "${paths[i]}" "input/$sample.mzML"
done
