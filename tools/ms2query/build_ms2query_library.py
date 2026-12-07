#!/usr/bin/env python
"""Galaxy driver to build an MS2Query library bundle.

Two modes:

``create``
    Build library files (SQLite + Spec2Vec/MS2Deepscore embeddings) for an
    annotated in-house mass spectral library, re-using the Spec2Vec and
    MS2Deepscore models of an installed MS2Query library. No retraining.

``train``
    Train new MS2Deepscore, Spec2Vec and MS2Query models on the given library
    and build all library files from them. Takes hours to days and requires
    network access (PubChem annotation harmonisation, ClassyFire/NPClassifier
    compound classes).

Both modes write a flat archive that is a complete MS2Query library bundle and
can be installed with the MS2Query library data manager.
"""

import argparse
import os
import shutil
import sqlite3
import sys
import zipfile


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", required=True, choices=["create", "train"])
    parser.add_argument("--spectra", required=True, help="annotated library spectra")
    parser.add_argument("--ionmode", required=True, choices=["positive", "negative"])
    parser.add_argument("--bundle-dir", required=True, help="directory for the new bundle files")
    parser.add_argument("--library", default=None,
                        help="directory of an installed MS2Query library (models to reuse, create mode)")
    parser.add_argument("--output-zip", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--add-classes", action="store_true",
                        help="look up ClassyFire/NPClassifier compound classes (needs network)")
    parser.add_argument("--pubchem", action="store_true",
                        help="harmonise InChIKey/SMILES via PubChem (needs network)")
    parser.add_argument("--ms2ds-epochs", type=int, default=500)
    parser.add_argument("--ms2ds-validation", type=int, default=30,
                        help="percentage of spectra used for validation during MS2Deepscore training")
    parser.add_argument("--spec2vec-iterations", type=int, default=30)
    parser.add_argument("--ms2query-pairs", type=int, default=40,
                        help="percentage of spectra pairs used to train the MS2Query random forest")
    return parser.parse_args(argv)


def select_models(library_dir):
    from ms2query.ms2library import select_files_for_ms2query
    from ms2query.utils import select_files_in_directory

    if not library_dir or not os.path.isdir(library_dir):
        sys.exit("An installed MS2Query library is needed to reuse its models (--library)")
    file_names = select_files_in_directory(library_dir)
    selected = select_files_for_ms2query(file_names, ["s2v_model", "ms2ds_model", "ms2query_model"])
    missing = [role for role, name in selected.items() if name is None]
    if missing:
        sys.exit(
            "The selected MS2Query library is incomplete, could not find: %s (files: %s)"
            % (", ".join(missing), ", ".join(sorted(file_names)))
        )
    return {role: os.path.join(library_dir, name) for role, name in selected.items()}


def copy_spec2vec_model(source, bundle_dir):
    """Copy a gensim Spec2Vec model together with its companion .npy arrays."""
    base = os.path.basename(source)
    target_base = "spec2vec_model.model"
    for name in os.listdir(os.path.dirname(source)):
        full = os.path.join(os.path.dirname(source), name)
        if name == base:
            shutil.copyfile(full, os.path.join(bundle_dir, target_base))
        elif name.startswith(base + "."):
            shutil.copyfile(full, os.path.join(bundle_dir, target_base + name[len(base):]))


def copy_models(models, bundle_dir):
    copy_spec2vec_model(models["s2v_model"], bundle_dir)
    ms2ds_suffix = os.path.splitext(models["ms2ds_model"])[1].lower()
    shutil.copyfile(models["ms2ds_model"], os.path.join(bundle_dir, "ms2deepscore_model" + ms2ds_suffix))
    shutil.copyfile(models["ms2query_model"], os.path.join(bundle_dir, "ms2query_model.onnx"))


def validate_bundle(bundle_dir):
    from ms2query.ms2library import select_files_for_ms2query

    file_names = sorted(os.listdir(bundle_dir))
    selected = select_files_for_ms2query(file_names)
    missing = [role for role, name in selected.items() if name is None]
    if missing:
        sys.exit("Incomplete MS2Query library bundle, missing: %s (files: %s)"
                 % (", ".join(missing), ", ".join(file_names)))
    return selected


def count_spectra(sqlite_file_name):
    connection = sqlite3.connect(sqlite_file_name)
    try:
        return connection.execute("SELECT count(*) FROM spectrum_data").fetchone()[0]
    finally:
        connection.close()


def write_zip(bundle_dir, output_zip):
    with zipfile.ZipFile(output_zip, "w", compression=zipfile.ZIP_STORED) as archive:
        for name in sorted(os.listdir(bundle_dir)):
            full = os.path.join(bundle_dir, name)
            if os.path.isfile(full):
                archive.write(full, arcname=name)


def main(argv=None):
    args = parse_args(argv)

    try:
        from ms2query.utils import load_matchms_spectrum_objects_from_file
    except ImportError as error:
        sys.exit(
            "MS2Query could not be imported (%s). This usually means the tool "
            "environment is inconsistent (for example a conda installation where "
            "ms2deepscore/matchms versions do not match). Run the tool in the "
            "container the wrapper declares." % error
        )

    if os.path.exists(args.bundle_dir):
        shutil.rmtree(args.bundle_dir)
    os.makedirs(args.bundle_dir)

    print("MS2Query library build mode: %s" % args.mode)
    print("Library spectra: %s" % args.spectra)
    spectra = load_matchms_spectrum_objects_from_file(args.spectra)
    print("Loaded %d spectra" % len(spectra))

    try:
        if args.mode == "create":
            from ms2query.clean_and_filter_spectra import \
                clean_normalize_and_split_annotated_spectra
            from ms2query.create_new_library.library_files_creator import \
                LibraryFilesCreator

            models = select_models(args.library)
            annotated, unannotated = clean_normalize_and_split_annotated_spectra(
                spectra, args.ionmode, do_pubchem_lookup=args.pubchem)
            print("Annotated spectra: %d, unannotated spectra (dropped): %d"
                  % (len(annotated), len(unannotated)))
            if not annotated:
                sys.exit("No annotated spectra left. A library needs spectra with "
                         "InChIKey/SMILES annotations in the requested ion mode.")

            creator = LibraryFilesCreator(
                annotated,
                output_directory=args.bundle_dir,
                s2v_model_file_name=models["s2v_model"],
                ms2ds_model_file_name=models["ms2ds_model"],
                add_compound_classes=args.add_classes,
            )
            creator.create_all_library_files()
            copy_models(models, args.bundle_dir)
        else:
            from ms2query.create_new_library.train_models import \
                clean_and_train_models

            clean_and_train_models(
                args.spectra,
                args.ionmode,
                args.bundle_dir,
                model_train_settings={
                    "ms2ds_epochs": args.ms2ds_epochs,
                    "ms2ds_fraction_validation_spectra": args.ms2ds_validation,
                    "spec2vec_iterations": args.spec2vec_iterations,
                    "ms2query_fraction_for_making_pairs": args.ms2query_pairs,
                },
            )
    except (OSError, ConnectionError, RuntimeError, ValueError) as error:
        sys.exit("MS2Query library build failed: %s\nIf this looks like a network "
                 "problem note that annotation harmonisation and compound class "
                 "lookups need internet access." % error)

    selected = validate_bundle(args.bundle_dir)
    number_of_spectra = count_spectra(os.path.join(args.bundle_dir, selected["sqlite"]))
    print("Library spectra in the new SQLite library: %d" % number_of_spectra)

    write_zip(args.bundle_dir, args.output_zip)

    with open(args.summary, "w") as handle:
        handle.write("MS2Query library bundle\n")
        handle.write("=======================\n\n")
        handle.write("mode: %s\n" % args.mode)
        handle.write("ion mode: %s\n" % args.ionmode)
        handle.write("input spectra: %d\n" % len(spectra))
        handle.write("library spectra: %d\n" % number_of_spectra)
        handle.write("files in bundle:\n")
        for name in sorted(os.listdir(args.bundle_dir)):
            full = os.path.join(args.bundle_dir, name)
            if os.path.isfile(full):
                handle.write("  %s (%d bytes)\n" % (name, os.path.getsize(full)))
    print("Bundle written to %s" % args.output_zip)


if __name__ == "__main__":
    main()
