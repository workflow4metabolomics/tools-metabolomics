#!/usr/bin/env python
"""Galaxy driver for MS2Query library search.

Wraps ``ms2query.run_ms2query`` with the ``SettingsRunMS2Query`` knobs that are
not exposed by the ``ms2query`` command line interface (number of reported
analogues, minimal metascore, preselection cutoff, additional score columns).
"""

import argparse
import csv
import glob
import os
import shutil
import sys


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectra", required=True, help="query spectra file")
    parser.add_argument("--library", required=True,
                        help="directory with the MS2Query library files")
    parser.add_argument("--library-version", default=None,
                        help="ms2query version the library is registered for "
                             "(data manager metadata)")
    parser.add_argument("--ionmode", default=None,
                        choices=["positive", "negative"],
                        help="ionization mode of the library")
    parser.add_argument("--results", default="results",
                        help="results directory")
    parser.add_argument("--output", required=True,
                        help="path of the output table (tab separated)")
    parser.add_argument("--nr-analogs", type=int, default=1,
                        help="number of analogues to store per query spectrum")
    parser.add_argument("--min-metascore", type=float, default=0.0,
                        help="minimal MS2Query random forest score to report "
                             "a match")
    parser.add_argument("--preselection", type=int, default=2000,
                        help="number of library spectra preselected by "
                             "MS2Deepscore")
    parser.add_argument("--additional-metadata", default="",
                        help="space/comma separated spectrum metadata keys "
                             "to add as columns")
    parser.add_argument("--score-columns", default="",
                        help="comma separated list of additional score "
                             "columns")
    parser.add_argument("--filter-ionmode", action="store_true",
                        help="skip query spectra whose IONMODE differs from "
                             "the library polarity")
    return parser.parse_args(argv)


def split_list(value):
    return tuple(item for item in value.replace(",", " ").split() if item)


def read_version():
    try:
        import ms2query
        return str(ms2query.__version__)
    except Exception:  # pragma: no cover - only hit with a broken environment
        return None


def main(argv=None):
    args = parse_args(argv)

    version = read_version()
    # library files are tied to a model-format generation (1.2.x: .hdf5/pickle,
    # 1.3+: .pt/parquet); compare major.minor only, since e.g. the 1.2.3
    # release still reports __version__ == 1.2.2
    if args.library_version and version:
        library_generation = ".".join(args.library_version.split(".")[:2])
        tool_generation = ".".join(version.split(".")[:2])
        if library_generation != tool_generation:
            sys.exit(
                "MS2Query library generation mismatch: the selected library "
                "was installed for MS2Query %s but this tool runs MS2Query "
                "%s. Please select a compatible library or ask your "
                "administrator to install one."
                % (args.library_version, version)
            )

    try:
        from ms2query.ms2library import create_library_object_from_one_dir
        from ms2query.run_ms2query import run_ms2query_single_file
        from ms2query.utils import SettingsRunMS2Query
    except ImportError as error:
        sys.exit(
            "MS2Query could not be imported (%s). This usually means the tool "
            "environment is inconsistent (for example a conda installation "
            "where ms2deepscore/matchms versions do not match). Run the tool "
            "in the container the wrapper declares." % error
        )

    if not os.path.isdir(args.library):
        sys.exit("MS2Query library directory not found: %s" % args.library)

    ms2library = create_library_object_from_one_dir(args.library)

    library_polarity = getattr(ms2library, "ionization_mode", None)
    if library_polarity in ("n/a", ""):
        library_polarity = None
    if library_polarity and args.ionmode and library_polarity != args.ionmode:
        sys.exit(
            "The library is in %s ionization mode but the tool was "
            "configured for %s. The library registration in the data table is "
            "inconsistent; please report this to your Galaxy administrator."
            % (library_polarity, args.ionmode)
        )

    ionmode = library_polarity or args.ionmode
    number_of_library_spectra = len(
        getattr(ms2library, "precursors_library", []))
    print("MS2Query version: %s" % version)
    print("Library: %s" % args.library)
    print("Library ionization mode: %s" % (library_polarity or "unknown"))
    print("Library spectra: %d" % number_of_library_spectra)

    settings = SettingsRunMS2Query(
        nr_of_top_analogs_to_save=args.nr_analogs,
        # The score cutoff is applied below, on the result file. ms2query 1.2.x
        # cannot handle the case that no candidate passes it:
        # ResultsTable.export_to_dataframe returns None, which
        # analog_search_store_in_csv then passes to .to_csv() (AttributeError).
        # "No match" is a valid result, so the job must not fail on it.
        minimal_ms2query_metascore=0.0,
        additional_metadata_columns=split_list(args.additional_metadata),
        additional_ms2query_score_columns=split_list(args.score_columns),
        preselection_cut_off=args.preselection,
        filter_on_ion_mode=ionmode if args.filter_ionmode else None,
    )

    spectra_path = os.path.abspath(args.spectra)
    results_folder = os.path.abspath(args.results)
    if os.path.exists(results_folder):
        shutil.rmtree(results_folder)
    os.makedirs(results_folder)

    run_ms2query_single_file(
        spectrum_file_name=os.path.basename(spectra_path),
        folder_with_spectra=os.path.dirname(spectra_path),
        results_folder=results_folder,
        ms2library=ms2library,
        settings=settings,
    )

    produced = sorted(glob.glob(os.path.join(results_folder, "*.csv")))
    if not produced:
        sys.exit("MS2Query did not produce any result file for %s. This "
                 "means that MS2Query itself failed, not that no query "
                 "spectrum had a match (that case yields a file with only "
                 "the header)." % spectra_path)

    # MS2Query always writes comma separated results; convert to a tab
    # separated table for Galaxy without re-formatting the values, and keep
    # only the matches that pass the score cutoff.
    with open(produced[0], newline="", encoding="utf-8") as infile, \
            open(args.output, "w", newline="", encoding="utf-8") as outfile:
        reader = csv.reader(infile)
        header = next(reader)
        writer = csv.writer(outfile, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        score_column = header.index("ms2query_model_prediction")
        number_of_rows = 0
        for row in reader:
            # the same (strict) comparison ms2query uses internally
            if row and float(row[score_column]) > args.min_metascore:
                writer.writerow(row)
                number_of_rows += 1
    if number_of_rows == 0:
        print("No match passed the minimum MS2Query score of %s; the output "
              "contains only the header" % args.min_metascore,
              file=sys.stderr)
    print("Written %s (%d matches)" % (args.output, number_of_rows))


if __name__ == "__main__":
    main()
