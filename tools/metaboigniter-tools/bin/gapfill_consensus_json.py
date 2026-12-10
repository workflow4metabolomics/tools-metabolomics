#!/usr/bin/env python
"""Run gapfill_consensus.py on the inputs JSON written by Galaxy.

The Galaxy tool writes its inputs with
<configfiles><inputs data_style="staging_path_and_source_path"/></configfiles>:
the consensus map is one object and the sample maps, candidate tables and fill
tables are lists of objects with "element_identifier" (the identifiers of all
nesting levels, a one-element list for a list collection) and "source_path".
The three collections are matched by element identifier; the sample identifier
passed to gapfill_consensus.py is the one stored in the sample map. Element
identifiers therefore never reach a command line.
"""

import argparse
import csv
import json
import os
import subprocess
import sys

COLLECTIONS = ("sample_maps", "candidates", "fills")


def fail(message):
    sys.exit(f"ERROR: {message}")


def by_identifier(inputs, name):
    """Return {element identifier: path} of a collection input."""
    elements = inputs.get(name)
    if not isinstance(elements, list):
        fail(f"the inputs JSON has no list '{name}'")
    paths = {}
    for element in elements:
        # Galaxy writes the identifiers of all nesting levels, one for a list
        identifier = element["element_identifier"]
        if isinstance(identifier, list):
            if len(identifier) != 1:
                fail(f"'{name}' must be a flat list collection.")
            identifier = identifier[0]
        if identifier in paths:
            fail(
                f"the element identifier {identifier!r} occurs more than "
                f"once in '{name}'."
            )
        paths[identifier] = element["source_path"]
    return paths


def read_sample(sample_map_path):
    """Return the sample identifier stored in a sample map."""
    with open(sample_map_path, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 1 or not rows[0].get("sample"):
        fail(
            f"{sample_map_path} is not a sample map "
            "(one row with a 'sample' column)."
        )
    return rows[0]["sample"]


def build_arguments(inputs):
    """Return the input arguments of gapfill_consensus.py."""
    paths = {name: by_identifier(inputs, name) for name in COLLECTIONS}
    identifiers = [sorted(paths[name]) for name in COLLECTIONS]
    if identifiers[1:] != identifiers[:1] * 2:
        fail(
            "the sample map, candidates and fills collections must have "
            "the same element identifiers.\n"
            + "\n".join(
                f"{name}: {', '.join(repr(i) for i in ids)}"
                for name, ids in zip(COLLECTIONS, identifiers)
            )
        )
    arguments = ["--consensus", inputs["consensus"]["source_path"]]
    # keep the order of the sample map collection
    for identifier in paths["sample_maps"]:
        sample_map = paths["sample_maps"][identifier]
        arguments += [
            "--sample-tables",
            read_sample(sample_map),
            sample_map,
            paths["candidates"][identifier],
            paths["fills"][identifier],
        ]
    return arguments


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json", required=True, help="inputs JSON written by Galaxy"
    )
    parser.add_argument("--output-consensus", required=True)
    parser.add_argument("--mask", required=True)
    parser.add_argument("--provenance", required=True)
    parser.add_argument("--summary", required=True)
    args = parser.parse_args()

    with open(args.json) as handle:
        inputs = json.load(handle)
    script = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "gapfill_consensus.py"
    )
    command = [sys.executable, script] + build_arguments(inputs) + [
        "--output-consensus", args.output_consensus,
        "--mask", args.mask,
        "--provenance", args.provenance,
        "--summary", args.summary,
    ]
    sys.exit(subprocess.run(command).returncode)


if __name__ == "__main__":
    main()
