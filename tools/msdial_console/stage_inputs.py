"""Stage the selected runs, and a sample table if there is one, for MS-DIAL.

Usage: stage_inputs.py CONFIG

Run it in the job's working directory, where input/ already exists. CONFIG is
the JSON file written by the tool wrapper:

    {"runs": [{"name": "peak.mzML", "id": 7, "path": "/galaxy/7.dat"}],
     "sample_table": "/galaxy/8.dat",
     "acquisition_type": "DDA"}

"sample_table" is null when no table is selected.

Each run is linked into input/ as <label>.mzML. MS-DIAL names its samples
after these files, so a label is the run's Galaxy name, made safe for a file
name and unique among the selected runs.

A sample table is MS-DIAL's input CSV. Each row names a run by file path, but
only the file name counts: the row describes the selected run of that name.
The table is written to samples.csv with three columns added in front, which
tell MS-DIAL where the run of each row is staged.
"""

import csv
import hashlib
import json
import os
import re
import sys

import pandas as pd

# A label becomes part of longer names, and those have limits of their own.
#
# MS-DIAL names its intermediate files after the label, followed by a
# timestamp and a collision energy. This ending leaves room for both.
MSDIAL_SUFFIX = "_YYYYMMDDHHMM_2147483647.dcl"

# Galaxy records each file it collects under a name like this one, with the
# label between "|" and "__", in a database column of 255 characters.
# "spectra" is the longer name of the tool's two collection outputs.
GALAXY_RECORD_NAME = "__new_primary_file_spectra|__"
GALAXY_RECORD_LIMIT = 255

# A label that is too long is cut and ends with this many digits of a hash.
HASH_WIDTH = 16

# MS-DIAL writes its alignment result as AlignResult-<number>, next to the
# files of the samples, so no sample may have such a name.
ALIGNMENT_NAME = re.compile(r"alignresult-[0-9]+", re.IGNORECASE)

# The acquisition types MS-DIAL accepts in a table, by name or by number.
# re.ASCII stops look-alike letters, such as a dotless i, from passing.
ACQUISITION_TYPE = re.compile(r"DDA|SWATH|AIF|[0-2]", re.ASCII | re.IGNORECASE)

# Some programs put this invisible character at the very start of a file.
BYTE_ORDER_MARK = "\ufeff"


def run_name(file_name):
    """Return the name of a run: its file name without .mzML, made safe.

    Letters, digits, ".", "_" and "-" are kept. Anything else becomes "_".
    A name does not start with a dot, and is "sample" if nothing is left.

    >>> run_name("QC pool 1.mzML")
    'QC_pool_1'
    """
    name = re.sub(r"\.mzml\Z", "", file_name, flags=re.IGNORECASE)
    name = re.sub(r"[^A-Za-z0-9._-]", "_", name).lstrip(".")
    return name or "sample"


def unique_labels(runs):
    """Return a label for each run, numbering the runs that share a name.

    Two runs named peak.mzML become peak and peak_2. The numbers follow the
    Galaxy name and dataset ID, not the order of selection, so selecting the
    same runs in another order gives the same labels.

    >>> runs = [{"name": "peak.mzML", "id": 2}, {"name": "peak.mzML", "id": 1}]
    >>> unique_labels(runs)
    ['peak_2', 'peak']
    """
    names = [run_name(run["name"]) for run in runs]
    plain_names = {name.lower() for name in names}
    taken = set()
    labels = [None] * len(runs)

    def name_and_id(i):
        return runs[i]["name"], runs[i]["id"]

    for i in sorted(range(len(runs)), key=name_and_id):
        label = names[i]
        number = 1
        # Take the next number while the label is in use, is the plain name
        # of a run, or looks like MS-DIAL's alignment result. Labels are
        # compared in lower case because some file systems ignore case.
        while (
            label.lower() in taken
            or (number > 1 and label.lower() in plain_names)
            or ALIGNMENT_NAME.fullmatch(label)
        ):
            number += 1
            label = f"{names[i]}_{number}"
        taken.add(label.lower())
        labels[i] = label
    return labels


def label_limit(directory):
    """Return how long a label may be for the names made from it to fit."""
    name_max = os.pathconf(directory, "PC_NAME_MAX")
    if name_max < 0:
        # The file system reports no limit: assume the usual one.
        name_max = 255
    limit = min(
        name_max - len(MSDIAL_SUFFIX),
        GALAXY_RECORD_LIMIT - len(GALAXY_RECORD_NAME),
    )
    # A shortened label is at least "~" and one digit of the hash.
    if limit < 2:
        sys.exit(
            f"Filename limit of {name_max} bytes is too small for MS-DIAL"
        )
    return limit


def shorten(label, limit):
    """Cut a label that is too long and end it with a hash of the whole.

    The hash keeps apart long labels that start alike. Only shortened labels
    contain "~", so they cannot clash with the others.
    """
    if len(label) <= limit:
        return label
    hash_width = min(HASH_WIDTH, limit - 1)
    kept = limit - hash_width - 1
    digest = hashlib.sha256(label.encode("ascii")).hexdigest()
    return f"{label[:kept]}~{digest[:hash_width]}"


def stage_runs(runs):
    """Link each run into input/ and return its name and its label."""
    limit = label_limit("input")
    labels = [shorten(label, limit) for label in unique_labels(runs)]
    for run, label in zip(runs, labels):
        os.symlink(run["path"], f"input/{label}.mzML")
    names = [run_name(run["name"]) for run in runs]
    return list(zip(names, labels))


def fail(message):
    """Stop with an error about the sample table."""
    sys.exit(f"Sample table: {message}")


def column_name(name):
    """Return a column name the way MS-DIAL compares it.

    >>> column_name(" File Path")
    'file_path'
    """
    return name.strip(" \t").lower().replace(" ", "_")


def read_table(path):
    """Read a sample table into a DataFrame of text cells.

    Also return the encoding to write the table back with. It is "utf-8-sig"
    for a file that starts with a byte order mark, which keeps the mark.

    The file is split the way MS-DIAL splits it. A row ends at a line break
    and a cell at a comma, quotes mean nothing, and a line that starts with
    "#" is a comment. Comments and blank lines are left out.

    pandas.read_csv is not used. Unless told otherwise, it reads NA as a
    missing value, 007 as the number 7 and quotes as quoting, and it always
    renames a column that has no name or a repeated one.

    Bytes that are not UTF-8 are kept as they are.
    """
    # Python's text mode ends a line where MS-DIAL does: at a carriage
    # return, a line feed, or both together. str.splitlines() splits at more
    # characters and must not be used here.
    with open(path, encoding="utf-8", errors="surrogateescape") as file:
        text = file.read()
    encoding = "utf-8-sig" if text.startswith(BYTE_ORDER_MARK) else "utf-8"
    lines = [
        line
        for line in text.removeprefix(BYTE_ORDER_MARK).split("\n")
        if line.strip(" \t") and not line.startswith("#")
    ]
    if not lines:
        fail("no header line.")

    cells = [line.split(",") for line in lines]
    header, rows = cells[0], cells[1:]
    if "file_path" not in [column_name(name) for name in header]:
        fail(
            "the header has no file_path column. Separate fields with commas."
        )
    # MS-DIAL tells a missing field from an empty one, and a DataFrame
    # cannot. So every row needs exactly as many fields as the header.
    for number, row in enumerate(rows, start=1):
        if len(row) != len(header):
            fail(
                f"row {number} has a different number of fields ({len(row)})"
                f" than the header ({len(header)})."
            )
    return pd.DataFrame(rows, columns=header), encoding


def first_column(table, name):
    """Return the first column of this name, or None if there is none.

    MS-DIAL reads the first column when a name occurs twice. The cells are
    returned without the spaces and tabs around them.

    >>> names = ["File Path", "file_path"]
    >>> table = pd.DataFrame([[" a ", "b"]], columns=names)
    >>> first_column(table, "file_path").tolist()
    ['a']
    """
    names = [column_name(column) for column in table.columns]
    if name not in names:
        return None
    return table.iloc[:, names.index(name)].str.strip(" \t")


def stage_sample_table(path, staged_runs, default_type):
    """Write samples.csv: the table with each row pointed at its staged run.

    Every selected run must be listed exactly once. With a table, MS-DIAL
    takes the acquisition type of a run from its row and ignores the method,
    so a row without one gets default_type, the type chosen in the form.
    """
    # A row finds its run by name, so no two runs may share one.
    label_of = {}
    for name, label in staged_runs:
        if name in label_of:
            fail(f"two selected runs are named {name}. Rename one of them.")
        label_of[name] = label

    table, encoding = read_table(path)

    # Only the file name counts. A folder may end with "/" or "\".
    file_paths = first_column(table, "file_path")
    names = file_paths.str.split(r"[/\\]", regex=True).str[-1].map(run_name)

    types = first_column(table, "acquisition_type")
    if types is None:
        types = pd.Series("", index=table.index)
    types = types.replace("", default_type)

    # Check the rows in reading order, so the first problem is the one shown.
    listed = set()
    rows = enumerate(zip(file_paths, names, types), start=1)
    for number, (file_path, name, acquisition_type) in rows:
        if not file_path:
            fail(f"row {number} has no file_path.")
        if name not in label_of:
            fail(f"row {number}: {file_path} does not match a selected run.")
        if name in listed:
            fail(f"row {number}: {file_path} is listed more than once.")
        listed.add(name)
        if not ACQUISITION_TYPE.fullmatch(acquisition_type):
            fail(
                f"row {number}: acquisition_type must be DDA, SWATH or AIF,"
                f" not {acquisition_type}."
            )
    for name in label_of:
        if name not in listed:
            fail(f"selected run {name} is not listed.")

    # MS-DIAL reads the first column of each name, so the three columns put
    # in front win over columns of the same names in the table.
    labels = names.map(label_of)
    staged = pd.DataFrame(
        {
            "file_path": "input/" + labels + ".mzML",
            "file_name": labels,
            "acquisition_type": types,
        }
    )
    pd.concat([staged, table], axis=1).to_csv(
        "samples.csv",
        index=False,
        quoting=csv.QUOTE_NONE,  # write every cell exactly as it is
        encoding=encoding,
        errors="surrogateescape",
    )


def main():
    with open(sys.argv[1], encoding="utf-8") as config_file:
        config = json.load(config_file)
    staged_runs = stage_runs(config["runs"])
    if config["sample_table"]:
        stage_sample_table(
            config["sample_table"], staged_runs, config["acquisition_type"]
        )


if __name__ == "__main__":
    main()
