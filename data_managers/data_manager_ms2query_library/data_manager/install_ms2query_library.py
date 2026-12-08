#!/usr/bin/env python
"""Install a pre-trained MS2Query library for the ms2query_libraries table.

Downloads an MS2Query 1.2.x library bundle (models, embeddings and a SQLite
spectra library) from Zenodo, verifies the MD5 checksums reported by the Zenodo
API and writes the data manager JSON that registers the library.

The data table value (and the on-disk directory name) is the library DOI with
"/" replaced by "_", which is unique and stable: re-installing a newer version
of the same library adds a new row instead of overwriting the old one.
"""

import argparse
import hashlib
import json
import os
import re
import shutil
import sys
import time
import urllib.error
import urllib.request

ZENODO_API = "https://zenodo.org/api/records/%s"
ZENODO_FILE = "https://zenodo.org/records/%s/files/%s?download=1"

# Pre-trained bundles in the MS2Query 1.2.x model format. The Zenodo file
# names are kept as they are: MS2Query locates the files by suffix, so there is
# no reason to rename them, and the original names document their provenance.
BUNDLES = {
    "positive": {
        "record": 7947603,
        "name": "GNPS 15-12-2021 (positive mode)",
        "doi": "10.5281/zenodo.7947603",
        "description": (
            "MS2Query pre-trained GNPS library 15-12-2021, "
            "positive ionization mode"
        ),
        "files": [
            "ms2query_library.sqlite",
            "spec2vec_model_GNPS_15_12_2021.model",
            "spec2vec_model_GNPS_15_12_2021.model.syn1neg.npy",
            "spec2vec_model_GNPS_15_12_2021.model.wv.vectors.npy",
            "ms2ds_model_GNPS_15_12_2021.hdf5",
            "ms2query_random_forest_model.onnx",
            "library_GNPS_15_12_2021_s2v_embeddings.pickle",
            "library_GNPS_15_12_2021_ms2ds_embeddings.pickle",
        ],
    },
    "negative": {
        "record": 7944658,
        "name": "GNPS 15-12-2021 (negative mode)",
        "doi": "10.5281/zenodo.7944658",
        "description": (
            "MS2Query pre-trained GNPS library 15-12-2021, "
            "negative ionization mode"
        ),
        "files": [
            "negative_mode_15_12_2021.sqlite",
            "neg_mode_spec2vec_model_GNPS_15_12_2021.model",
            "neg_mode_spec2vec_model_GNPS_15_12_2021.model.syn1neg.npy",
            "neg_mode_spec2vec_model_GNPS_15_12_2021"
            ".model.wv.vectors.npy",
            "neg_GNPS_15_12_2021_ms2ds_model.hdf5",
            "neg_GNPS_15_12_2021_ms2query_random_forest_model.onnx",
            "neg_mode_GNPS_15_12_2021_s2v_embeddings.pickle",
            "neg_mode_GNPS_15_12_2021_ms2ds_embeddings.pickle",
        ],
    },
}

# file roles MS2Query 1.2.x looks up by suffix
# (ms2query.ms2library.select_files_for_ms2query)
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
    parser.add_argument("--bundle", required=True, choices=sorted(BUNDLES))
    parser.add_argument("--ms2query-version", default="1.2.3")
    parser.add_argument("--target", required=True,
                        help="directory to install the library files into, "
                             "i.e. the extra files path of the output")
    parser.add_argument("--out", required=True,
                        help="data manager JSON output")
    parser.add_argument("--run-test", action="store_true",
                        help="do not download (used by the tool test)")
    return parser.parse_args(argv)


def sanitize(value):
    return re.sub(r"[\t\r\n]+", " ", str(value)).strip()


def value_from_doi(doi):
    """Data table value / directory name: DOI with a filesystem-safe slash."""
    value = doi.replace("/", "_")
    assert re.match(r"^[A-Za-z0-9._-]+$", value), \
        "unexpected characters in DOI %s" % doi
    return value


def md5(path, blocksize=1024 * 1024):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(blocksize), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch_metadata(record):
    request = urllib.request.Request(
        ZENODO_API % record,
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
            problems.append("missing file with suffix '%s' (%s)"
                            % (suffix, role))
        else:
            problems.append("ambiguous files for '%s' (%s): %s"
                            % (role, suffix, ", ".join(matches)))
    if "s2v_model" in found:
        model = found["s2v_model"]
        for name in names:
            if name.endswith(SPEC2VEC_COMPANION_SUFFIXES) \
                    and not name.startswith(model + "."):
                problems.append(
                    "gensim companion file '%s' does not belong to the "
                    "Spec2Vec model '%s'" % (name, model))
    if problems:
        sys.exit("Not a valid MS2Query 1.2.x library bundle (%s): %s"
                 % (directory, "; ".join(problems)))
    return found


def install(bundle, target, run_test):
    os.makedirs(target, exist_ok=True)
    if run_test:
        for name in bundle["files"]:
            placeholder = os.path.join(target, name)
            if not os.path.exists(placeholder):
                open(placeholder, "w").close()
        return
    metadata = fetch_metadata(bundle["record"])
    available = {entry["key"]: entry
                 for entry in metadata.get("files", [])}
    for remote_name in bundle["files"]:
        if remote_name not in available:
            sys.exit(
                "Zenodo record %s does not provide the file '%s'. "
                "Available files: %s"
                % (bundle["record"], remote_name,
                   ", ".join(sorted(available))))
        entry = available[remote_name]
        checksum = entry.get("checksum", "")
        expected_md5 = checksum.split(":")[1] \
            if checksum.startswith("md5:") else None
        destination = os.path.join(target, remote_name)
        if expected_md5 and os.path.isfile(destination) \
                and md5(destination) == expected_md5:
            print("Reusing %s" % remote_name, file=sys.stderr)
            continue
        url = entry.get("links", {}).get("self") \
            or ZENODO_FILE % (bundle["record"], remote_name)
        print("Downloading %s" % remote_name, file=sys.stderr)
        download(url, destination, expected_md5)


def main(argv=None):
    args = parse_args(argv)
    bundle = BUNDLES[args.bundle]
    value = value_from_doi(bundle["doi"])

    install(bundle, args.target, args.run_test)
    validate_bundle(args.target)

    entry = {
        "value": value,
        "name": bundle["name"],
        # placeholder: the data manager moves the output's extra files
        # directory to ${GALAXY_DATA_MANAGER_DATA_PATH}/ms2query_libraries/
        # ${value} and replaces this with the final absolute path
        "path": value,
        "polarity": args.bundle,
        "ms2query_version": args.ms2query_version,
        "doi": bundle["doi"],
        "description": sanitize(bundle["description"]),
    }
    with open(args.out, "w") as handle:
        json.dump({"data_tables": {"ms2query_libraries": [entry]}},
                  handle, indent=2)
        handle.write("\n")
    print("Registered MS2Query library '%s' (%s, %s mode, MS2Query %s)"
          % (entry["name"], entry["value"], entry["polarity"],
             entry["ms2query_version"]))


if __name__ == "__main__":
    main()
