# The console template lists the LC-MS settings for this release. Only history
# datasets may supply external files, and Galaxy allocates the worker threads.
function trim(text) {
    sub(/^[[:space:]]+/, "", text)
    sub(/[[:space:]]+$/, "", text)
    return text
}

function reject(message) {
    print "MS-DIAL method, line " FNR ": " message > "/dev/stderr"
    failed = 1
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

END {
    if (failed) exit 1
    print "Together with alignment: True"
    print "Number of threads: " slots
    if (library) print "MSP file path: library.msp"
}
