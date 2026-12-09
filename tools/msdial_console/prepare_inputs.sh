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

# Only a method from history needs checking; Galaxy generates the built-in one.
if (( $# < 2 )); then
    exit 0
fi

/opt/msdial/MSDIALCUI template lcms > defaults.txt
declare -A template_keys=()
while IFS=: read -r key _; do
    if [[ -n $key && $key != \#* ]]; then
        template_keys[${key,,}]=$key
    fi
done < defaults.txt

shopt -s extglob
trim() {
    local text=${1##+([[:space:]])}
    printf '%s' "${text%%+([[:space:]])}"
}

method_error() {
    printf 'MS-DIAL method, line %d: %s\n' "$line_number" "$1" >&2
    exit 1
}

line_number=0
while IFS= read -r line || [[ -n $line ]]; do
    ((line_number += 1))
    line=${line%$'\r'}
    [[ $line =~ ^[[:space:]]*(\#|$) ]] && continue
    [[ $line != *$'\r'* ]] || method_error 'unexpected carriage return'
    [[ $line == *:* ]] || method_error 'expected a setting followed by a colon'
    key=$(trim "${line%%:*}")
    key=${key,,}
    [[ $key == 'together with alignment' || $key == 'number of threads' ]] && continue
    [[ -n $key && -n ${template_keys[$key]-} ]] || method_error "unknown LC-MS setting: $key"
    value=$(trim "${line#*:}")
    if [[ $key == *'file path'* ]]; then
        if [[ -n $value && ! ( $key == 'msp file path' && -f library.msp ) ]]; then
            method_error "unexpected path in ${template_keys[$key]}. Select reference files from Galaxy history."
        fi
    else
        printf '%s: %s\n' "${template_keys[$key]}" "$value"
    fi
done < "$2"
