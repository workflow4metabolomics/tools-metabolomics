#!/usr/bin/env python
"""Install an MS2Query library bundle for the Galaxy ``ms2query_libraries`` data table.

Two modes:

``download``
    Fetch a pre-trained GNPS library bundle from Zenodo (MS2Query 1.2.x model
    format: ``.hdf5`` MS2Deepscore model, pickled embeddings), verify the MD5
    checksums reported by the Zenodo API and store the files under their
    canonical names.

``archive``
    Unpack a library bundle previously built with the ``ms2query_build_library``
    tool, validate it, rename the files to their canonical names and register it.

Both modes write a Galaxy data manager JSON describing the new data table row.
"""

import argparse
import ast
import hashlib
import json
import os
import re
import shutil
import sqlite3
import sys
import time
import urllib.error
import urllib.request
import zipfile

ZENODO_API = "https://zenodo.org/api/records/%s"
ZENODO_FILE = "https://zenodo.org/records/%s/files/%s?download=1"

# Pre-trained bundles in the MS2Query 1.2.x model format.
# canonical_name -> file name in the Zenodo record
BUNDLES = {
    "positive": {
        "record": 7947603,
        "slug": "gnps_15_12_2021_positive",
        "name": "GNPS 15-12-2021 (positive mode)",
        "doi": "10.5281/zenodo.7947603",
        "description": "MS2Query pre-trained GNPS library 15-12-2021, positive ionization mode",
        "files": {
            "ms2query_library.sqlite": "ms2query_library.sqlite",
            "spec2vec_model.model": "spec2vec_model_GNPS_15_12_2021.model",
            "spec2vec_model.model.syn1neg.npy": "spec2vec_model_GNPS_15_12_2021.model.syn1neg.npy",
            "spec2vec_model.model.wv.vectors.npy": "spec2vec_model_GNPS_15_12_2021.model.wv.vectors.npy",
            "ms2deepscore_model.hdf5": "ms2ds_model_GNPS_15_12_2021.hdf5",
            "ms2query_model.onnx": "ms2query_random_forest_model.onnx",
            "s2v_embeddings.pickle": "library_GNPS_15_12_2021_s2v_embeddings.pickle",
            "ms2ds_embeddings.pickle": "library_GNPS_15_12_2021_ms2ds_embeddings.pickle",
        },
    },
    "negative": {
        "record": 7944658,
        "slug": "gnps_15_12_2021_negative",
        "name": "GNPS 15-12-2021 (negative mode)",
        "doi": "10.5281/zenodo.7944658",
        "description": "MS2Query pre-trained GNPS library 15-12-2021, negative ionization mode",
        "files": {
            "ms2query_library.sqlite": "negative_mode_15_12_2021.sqlite",
            "spec2vec_model.model": "neg_mode_spec2vec_model_GNPS_15_12_2021.model",
            "spec2vec_model.model.syn1neg.npy": "neg_mode_spec2vec_model_GNPS_15_12_2021.model.syn1neg.npy",
            "spec2vec_model.model.wv.vectors.npy": "neg_mode_spec2vec_model_GNPS_15_12_2021.model.wv.vectors.npy",
            "ms2deepscore_model.hdf5": "neg_GNPS_15_12_2021_ms2ds_model.hdf5",
            "ms2query_model.onnx": "neg_GNPS_15_12_2021_ms2query_random_forest_model.onnx",
            "s2v_embeddings.pickle": "neg_mode_GNPS_15_12_2021_s2v_embeddings.pickle",
            "ms2ds_embeddings.pickle": "neg_mode_GNPS_15_12_2021_ms2ds_embeddings.pickle",
        },
    },
}

# file roles MS2Query 1.2.x looks up by suffix (ms2query.ms2library.select_files_for_ms2query)
REQUIRED_SUFFIXES = {
    "sqlite": ".sqlite",
    "s2v_model": ".model",
    "ms2ds_model": ".hdf5",
    "ms2query_model": ".onnx",
    "s2v_embeddings": "s2v_embeddings.pickle",
    "ms2ds_embeddings": "ms2ds_embeddings.pickle",
}

SPEC2VEC_COMPANION_SUFFIXES = (".syn1neg.npy", ".wv.vectors.npy")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", required=True, choices=["download", "archive"])
    parser.add_argument("--bundle", default=None, choices=sorted(BUNDLES),
                        help="pre-trained bundle to download")
    parser.add_argument("--archive", default=None, help="zip archive of a library bundle")
    parser.add_argument("--name", default=None, help="name shown in the tool form")
    parser.add_argument("--polarity", default="auto", choices=["auto", "positive", "negative"])
    parser.add_argument("--description", default="")
    parser.add_argument("--ms2query-version", default="1.2.3",
                        help="MS2Query version the library files belong to")
    parser.add_argument("--out", required=True, help="data manager JSON output file")
    parser.add_argument("--run-test", action="store_true",
                        help="do not download (used by the tool test)")
    return parser.parse_args(argv)


def sanitize(value):
    return re.sub(r"[\t\r\n]+", " ", str(value)).strip()


def slugify(value):
    return re.sub(r"[^a-z0-9]+", "_", str(value).lower()).strip("_") or "ms2query_library"


def md5(path, blocksize=1024 * 1024):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(blocksize), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch_metadata(record):
    request = urllib.request.Request(ZENODO_API % record,
                                     headers={"User-Agent": "galaxy-ms2query-data-manager"})
    with urllib.request.urlopen(request, timeout=120) as response:
        return json.loads(response.read())


def download(url, destination, expected_md5=None, attempts=5):
    for attempt in range(1, attempts + 1):
        try:
            request = urllib.request.Request(
                url, headers={"User-Agent": "galaxy-ms2query-data-manager"})
            with urllib.request.urlopen(request, timeout=300) as response:
                with open(destination, "wb") as handle:
                    shutil.copyfileobj(response, handle, 1024 * 1024)
            if expected_md5 and md5(destination) != expected_md5:
                raise ValueError("MD5 mismatch for %s" % destination)
            return
        except (urllib.error.URLError, OSError, ValueError) as error:
            if attempt == attempts:
                raise
            print("Attempt %d/%d failed for %s (%s), retrying"
                  % (attempt, attempts, url, error), file=sys.stderr)
            time.sleep(5 * attempt)


def validate_bundle(directory):
    names = sorted(name for name in os.listdir(directory)
                   if os.path.isfile(os.path.join(directory, name)))
    found = {}
    problems = []
    for role, suffix in REQUIRED_SUFFIXES.items():
        matches = [name for name in names if name.endswith(suffix)]
        if len(matches) == 1:
            found[role] = matches[0]
        elif not matches:
            problems.append("missing file with suffix '%s' (%s)" % (suffix, role))
        else:
            problems.append("ambiguous files for '%s' (%s): %s"
                            % (role, suffix, ", ".join(matches)))
    if "s2v_model" in found:
        model = found["s2v_model"]
        for name in names:
            if name.endswith(SPEC2VEC_COMPANION_SUFFIXES) and not name.startswith(model + "."):
                problems.append("gensim companion file '%s' does not belong to the "
                                "Spec2Vec model '%s'" % (name, model))
    if problems:
        sys.exit("Not a valid MS2Query 1.2.x library bundle (%s): %s"
                 % (directory, "; ".join(problems)))
    return found


def canonicalize(directory, found):
    """Rename the identified library files to their canonical names."""
    targets = {
        "sqlite": "ms2query_library.sqlite",
        "s2v_model": "spec2vec_model.model",
        "ms2ds_model": "ms2deepscore_model" + os.path.splitext(found["ms2ds_model"])[1],
        "ms2query_model": "ms2query_model.onnx",
        "s2v_embeddings": "s2v_embeddings.pickle",
        "ms2ds_embeddings": "ms2ds_embeddings.pickle",
    }
    model = found["s2v_model"]
    for role, target in targets.items():
        source = found[role]
        if source == target:
            continue
        for name in sorted(os.listdir(directory)):
            if name == source:
                os.rename(os.path.join(directory, name), os.path.join(directory, target))
            elif role == "s2v_model" and name.startswith(model + ".") \
                    and name.endswith(SPEC2VEC_COMPANION_SUFFIXES):
                os.rename(os.path.join(directory, name),
                          os.path.join(directory, target + name[len(model):]))


def detect_polarity(directory):
    sqlite_files = [name for name in os.listdir(directory) if name.endswith(".sqlite")]
    if not sqlite_files:
        return None
    try:
        connection = sqlite3.connect(os.path.join(directory, sqlite_files[0]))
        try:
            row = connection.execute("SELECT metadata FROM spectrum_data LIMIT 1").fetchone()
        finally:
            connection.close()
    except sqlite3.Error:
        return None
    if not row or not row[0]:
        return None
    try:
        metadata = ast.literal_eval(row[0])
    except (ValueError, SyntaxError):
        return None
    ionmode = str(metadata.get("ionmode", "")).lower()
    if ionmode in ("pos", "positive"):
        return "positive"
    if ionmode in ("neg", "negative"):
        return "negative"
    return None


def install_download(args, target):
    bundle = BUNDLES[args.bundle]
    os.makedirs(target)
    metadata = None
    if args.run_test:
        for canonical in bundle["files"]:
            open(os.path.join(target, canonical), "w").close()
        return bundle["slug"], bundle["name"], bundle["doi"], bundle["description"]

    metadata = fetch_metadata(bundle["record"])
    available = {entry["key"]: entry for entry in metadata.get("files", [])}
    title = sanitize(metadata.get("metadata", {}).get("title", bundle["description"]))
    for canonical, remote in bundle["files"].items():
        if remote not in available:
            sys.exit("Zenodo record %s does not provide the file '%s'. Available files: %s"
                     % (bundle["record"], remote, ", ".join(sorted(available))))
        checksum = available[remote].get("checksum", "")
        expected_md5 = checksum.split(":")[1] if checksum.startswith("md5:") else None
        url = available[remote].get("links", {}).get("self") \
            or ZENODO_FILE % (bundle["record"], remote)
        print("Downloading %s -> %s" % (remote, canonical), file=sys.stderr)
        download(url, os.path.join(target, canonical), expected_md5)
    description = "%s (%s)" % (bundle["description"], title) if title else bundle["description"]
    return bundle["slug"], bundle["name"], bundle["doi"], description


def extract_archive(archive, target):
    with zipfile.ZipFile(archive) as handle:
        for member in handle.infolist():
            name = member.filename
            if name.startswith("/") or ".." in name.split("/"):
                sys.exit("Refusing to extract unsafe path '%s' from %s" % (name, archive))
        handle.extractall(target)
    entries = [name for name in os.listdir(target)]
    if len(entries) == 1 and os.path.isdir(os.path.join(target, entries[0])):
        inner = os.path.join(target, entries[0])
        for name in sorted(os.listdir(inner)):
            shutil.move(os.path.join(inner, name), os.path.join(target, name))
        os.rmdir(inner)


def main(argv=None):
    args = parse_args(argv)

    if args.mode == "download":
        if not args.bundle:
            sys.exit("--bundle is required in download mode")
        bundle = BUNDLES[args.bundle]
        target = bundle["slug"]
        if args.run_test and os.path.exists(target):
            shutil.rmtree(target)
        value, name, doi, description = install_download(args, target)
        polarity = args.bundle
    else:
        if not args.archive:
            sys.exit("--archive is required in archive mode")
        name = sanitize(args.name or "")
        if not name:
            sys.exit("A name is required when installing a local library archive")
        target = slugify(name)
        if os.path.exists(target):
            shutil.rmtree(target)
        os.makedirs(target)
        extract_archive(args.archive, target)
        found = validate_bundle(target)
        canonicalize(target, found)
        value = target
        doi = ""
        description = sanitize(args.description)
        detected = detect_polarity(target)
        if args.polarity == "auto":
            if not detected:
                sys.exit("Could not determine the ionization mode from the library SQLite "
                         "file. Please select the polarity explicitly.")
            polarity = detected
        else:
            polarity = args.polarity
            if detected and detected != polarity:
                print("Warning: the library spectra are in %s mode but %s was selected"
                      % (detected, polarity), file=sys.stderr)

    validate_bundle(target)

    entry = {
        "value": value,
        "name": name,
        "path": target,
        "polarity": polarity,
        "ms2query_version": args.ms2query_version,
        "doi": doi,
        "description": description.replace("\t", " "),
    }
    with open(args.out, "w") as handle:
        json.dump({"data_tables": {"ms2query_libraries": [entry]}}, handle, indent=2)
        handle.write("\n")
    print("Registered MS2Query library '%s' (%s, %s mode) for MS2Query %s"
          % (entry["name"], entry["value"], entry["polarity"], entry["ms2query_version"]))


if __name__ == "__main__":
    main()
