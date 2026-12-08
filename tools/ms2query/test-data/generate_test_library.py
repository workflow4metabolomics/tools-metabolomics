#!/usr/bin/env python
"""Create the tiny MS2Query test library used by the planemo tests.

The published MS2Query models are far larger than the 1 MB per-file limit that
this repository's CI enforces, so the test suite uses this synthetic bundle
instead: real MS2Query code paths, toy-sized models.

The bundle is a valid MS2Query 1.2.x library and can be used through the
``ms2query_libraries`` data table, exactly like a production library.

Run inside the tool environment (ms2query 1.2.3 + ms2deepscore 0.5.0)::

    python generate_test_library.py \
        --spectra 100_test_spectra.mgf \
        --output ms2query_library \
        --query-spectra 3 query.mgf
"""

import argparse
import os

EMBEDDING_DIM = 8
N_BINS = 1000


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectra", required=True,
                        help="annotated library spectra (mgf/msp/mzml/json)")
    parser.add_argument("--output", required=True,
                        help="output directory for the library bundle")
    parser.add_argument("--library-spectra", type=int, default=30,
                        help="number of spectra to keep in the toy library")
    parser.add_argument("--query-spectra", type=int, default=3,
                        help="number of query spectra in the query file")
    parser.add_argument("--query-output", default=None,
                        help="optional mgf file with query spectra")
    return parser.parse_args()


def build_s2v_model(spectra, file_name):
    from spec2vec.model_building import train_new_word2vec_model
    from ms2query.clean_and_filter_spectra import create_spectrum_documents

    documents = create_spectrum_documents(spectra)
    # a tiny embedding size keeps the model far below the 1 MB test-data limit
    train_new_word2vec_model(documents, iterations=2, filename=file_name,
                             vector_size=16, min_count=1, workers=1,
                             progress_logger=False)


def build_ms2ds_model(spectra, file_name):
    from ms2deepscore import SpectrumBinner
    from ms2deepscore.models import SiameseModel

    binner = SpectrumBinner(N_BINS, mz_min=10.0, mz_max=1000.0,
                            peak_scaling=0.5,
                            allowed_missing_percentage=100)
    binner.fit_transform(spectra)
    model = SiameseModel(binner, base_dims=(10, 10),
                         embedding_dim=EMBEDDING_DIM)
    model.save(file_name)


def build_ms2query_model(file_name):
    """Minimal ONNX score model standing in for the MS2Query random forest.

    MS2Query only needs a model that maps the five features to one score per
    spectrum, so a two-leaf regression tree with the same input contract is
    enough for the test fixture (and is a few kB instead of 0.6 MB).
    """
    from onnx import TensorProto, helper
    from onnx.checker import check_model
    from onnx import save

    graph = helper.make_graph(
        nodes=[helper.make_node(
            "TreeEnsembleRegressor",
            inputs=["input"],
            outputs=["variable"],
            domain="ai.onnx.ml",
            n_targets=1,
            nodes_treeids=[0, 0, 0],
            nodes_nodeids=[0, 1, 2],
            nodes_featureids=[0, 0, 4],
            nodes_modes=["BRANCH_LEQ", "LEAF", "LEAF"],
            nodes_values=[0.5, 0.0, 0.0],
            nodes_truenodeids=[1, 0, 0],
            nodes_falsenodeids=[2, 0, 0],
            nodes_missing_value_tracks_true=[0, 0, 0],
            target_treeids=[0, 0],
            target_nodeids=[1, 2],
            target_ids=[0, 0],
            target_weights=[0.2, 0.8],
            aggregate_function="SUM",
            post_transform="NONE",
        )],
        name="ms2query_test_forest",
        inputs=[helper.make_tensor_value_info(
            "input", TensorProto.FLOAT, [None, 5])],
        outputs=[helper.make_tensor_value_info(
            "variable", TensorProto.FLOAT, [None, 1])],
    )
    model = helper.make_model(
        graph,
        opset_imports=[helper.make_opsetid("", 13),
                       helper.make_opsetid("ai.onnx.ml", 2)],
    )
    model.ir_version = 8
    check_model(model)
    save(model, file_name)


def write_query_spectra(spectra, number, file_name):
    search = spectra[-number:]

    def spectrum_to_mgf(spectrum):
        lines = ["BEGIN IONS",
                 "PEPMASS=%s" % spectrum.get("precursor_mz"),
                 "CHARGE=%s" % (spectrum.get("charge") or "1+"),
                 "MSLEVEL=2",
                 "IONMODE=%s" % (spectrum.get("ionmode") or "positive")]
        for key in ("retention_time", "feature_id"):
            if spectrum.get(key) is not None:
                lines.append("%s=%s" % (key.upper(), spectrum.get(key)))
        peaks = spectrum.peaks
        for mz, intensity in zip(peaks.mz, peaks.intensities):
            lines.append("%s %s" % (mz, intensity))
        lines.append("END IONS")
        return "\n".join(lines)

    with open(file_name, "w") as handle:
        handle.write("\n".join(
            spectrum_to_mgf(spectrum) for spectrum in search))
        handle.write("\n")


def main():
    args = parse_args()

    from ms2query.clean_and_filter_spectra import \
        clean_normalize_and_split_annotated_spectra
    from ms2query.create_new_library.library_files_creator import \
        LibraryFilesCreator
    from ms2query.utils import load_matchms_spectrum_objects_from_file

    spectra = load_matchms_spectrum_objects_from_file(args.spectra)
    print("read %d spectra" % len(spectra))
    if args.query_output:
        write_query_spectra(spectra, args.query_spectra, args.query_output)
        print("wrote query spectra: %s" % args.query_output)
    spectra = spectra[:args.library_spectra]

    annotated, _ = clean_normalize_and_split_annotated_spectra(
        spectra, "positive", do_pubchem_lookup=False)
    print("%d of %d spectra kept as annotated library spectra"
          % (len(annotated), len(spectra)))

    os.makedirs(args.output, exist_ok=True)
    s2v_model = os.path.join(args.output, "spec2vec_model.model")
    ms2ds_model = os.path.join(args.output, "ms2deepscore_model.hdf5")
    build_s2v_model(annotated, s2v_model)
    build_ms2ds_model(annotated, ms2ds_model)
    build_ms2query_model(os.path.join(args.output, "ms2query_model.onnx"))

    creator = LibraryFilesCreator(
        annotated,
        output_directory=args.output,
        s2v_model_file_name=s2v_model,
        ms2ds_model_file_name=ms2ds_model,
        add_compound_classes=False,
    )
    creator.create_all_library_files()

    total = 0
    for name in sorted(os.listdir(args.output)):
        size = os.path.getsize(os.path.join(args.output, name))
        total += size
        print("%10d  %s" % (size, name))
    print("total: %d bytes in %s" % (total, args.output))


if __name__ == "__main__":
    main()
