# Validate uploaded settings against the console template. Galaxy supplies
# alignment, threads and staged library paths in the method file.
function trim(text) {
    sub(/^[[:space:]]+/, "", text)
    sub(/[[:space:]]+$/, "", text)
    return text
}

function reject(message) {
    print "MS-DIAL method, line " FNR ": " message > "/dev/stderr"
    exit 1
}

{
    sub(/\r$/, "")
    if ($0 ~ /^[[:space:]]*(#|$)/) next
    if ($0 ~ /\r/) reject("unexpected carriage return")
    separator = index($0, ":")
    if (!separator) reject("expected a setting followed by a colon")
    key = tolower(trim(substr($0, 1, separator - 1)))
    value = trim(substr($0, separator + 1))
}

NR == FNR {
    keys[key] = trim(substr($0, 1, separator - 1))
    next
}

key == "together with alignment" || key == "number of threads" { next }
!(key in keys) { reject("unknown LC-MS setting: " key) }
key ~ /file path/ {
    if (value != "" && !(key == "msp file path" && library))
        reject("unexpected path in " keys[key] ". Select reference files from Galaxy history.")
    next
}
{ print keys[key] ": " value }
