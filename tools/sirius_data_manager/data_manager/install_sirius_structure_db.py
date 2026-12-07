#!/usr/bin/env python
"""Install a custom SIRIUS structure database for the ``sirius_databases`` data table.

SIRIUS structure/fingerprint prediction normally uses the CSI:FingerID web
service. Since SIRIUS 5.7 custom structure databases can be stored in any
directory and used with ``sirius structure --db <location>``; such a database is
created once with::

    sirius custom-db --input structures.tsv --name my_db --location my_db.siriusdb

This data manager unpacks a zip archive of that database (the database may be at
the root of the archive or inside a single top-level directory), validates it,
stores it below ``$GALAXY_DATA_MANAGER_DATA_PATH/sirius_databases/`` and writes a
Galaxy data manager JSON describing the new data table row.
"""

import argparse
import json
import os
import re
import shutil
import sys
import zipfile

# typical entries of a SIRIUS custom structure database
KNOWN_MARKERS = ("sirius.db", "structures.db", "metadata")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, help="zip archive of a SIRIUS structure database")
    parser.add_argument("--name", required=True, help="name shown in the tool form")
    parser.add_argument("--version", default="", help="database version or release date")
    parser.add_argument("--description", default="")
    parser.add_argument("--out", required=True, help="data manager JSON output file")
    return parser.parse_args(argv)


def sanitize(value):
    return re.sub(r"[\t\r\n]+", " ", str(value)).strip()


def slugify(value):
    return re.sub(r"[^a-z0-9]+", "_", str(value).lower()).strip("_") or "sirius_structure_db"


def extract_archive(archive, target):
    with zipfile.ZipFile(archive) as handle:
        for member in handle.infolist():
            name = member.filename
            if name.startswith("/") or ".." in name.split("/"):
                sys.exit("Refusing to extract unsafe path '%s' from %s" % (name, archive))
            mode = (member.external_attr >> 16) & 0o170000
            if mode == 0o120000:
                sys.exit("Refusing to extract symbolic link '%s' from %s" % (name, archive))
        handle.extractall(target)
    entries = os.listdir(target)
    if len(entries) == 1 and os.path.isdir(os.path.join(target, entries[0])):
        inner = os.path.join(target, entries[0])
        for name in sorted(os.listdir(inner)):
            shutil.move(os.path.join(inner, name), os.path.join(target, name))
        os.rmdir(inner)


def validate_database(directory):
    """A SIRIUS structure database is a directory with a non-empty payload."""
    files = []
    for root, _dirs, names in os.walk(directory):
        for name in names:
            files.append(os.path.relpath(os.path.join(root, name), directory))
    if not files:
        sys.exit("The archive does not contain any file, this is not a SIRIUS structure database")
    has_marker = any(
        part in KNOWN_MARKERS or part.endswith(".siriusdb") or part.endswith(".db")
        for path in files
        for part in path.split(os.sep)
    )
    if not has_marker:
        print(
            "Warning: no typical SIRIUS database file (e.g. sirius.db) was found in the archive; "
            "make sure it was created with 'sirius custom-db'.",
            file=sys.stderr,
        )
    return files


def main(argv=None):
    args = parse_args(argv)
    name = sanitize(args.name)
    if not name:
        sys.exit("A name is required")
    target = slugify(name)
    if os.path.exists(target):
        shutil.rmtree(target)
    os.makedirs(target)
    extract_archive(args.archive, target)
    files = validate_database(target)

    entry = {
        "value": target,
        "name": name,
        "path": target,
        "version": sanitize(args.version),
        "description": sanitize(args.description),
    }
    with open(args.out, "w") as handle:
        json.dump({"data_tables": {"sirius_databases": [entry]}}, handle, indent=2)
        handle.write("\n")
    print(
        "Registered SIRIUS structure database '%s' (%s) with %d file(s)"
        % (entry["name"], entry["value"], len(files))
    )


if __name__ == "__main__":
    main()
