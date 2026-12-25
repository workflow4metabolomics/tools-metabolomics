#!/usr/bin/env python
"""Regenerate the synthetic test fixtures of the metaboigniter tool suite.

The fixtures are tiny (a handful of spectra and features) so that the whole
suite can be tested in seconds without downloading data. Run with an
environment that has pyopenms:

    python generate_test_data.py <output dir>

Only the files that are *inputs* of the tests are written here; the expected
output files were created by running the tools on them. The fixtures of the
2.0.1 tools were written with pyopenms 2.9.1 and are still valid inputs.

    python generate_test_data.py --requant <output dir>

writes three synthetic centroided MS1 runs S1-S3.mzML for the
requantification tools instead. They are not part of the test data;
generate_requant_test_data.sh runs the nf-core/metaboigniter 2.1.0
requantification chain (OpenMS 3.6) on them and writes the requant_*
fixtures.
"""

import math
import os
import sys

import numpy as np

import pyopenms as py

TAB = "\t"


def make_spectrum(level, rt, mz, intensity, precursor_mz=None, charge=None):
    spectrum = py.MSSpectrum()
    spectrum.setMSLevel(level)
    spectrum.setRT(rt)
    spectrum.set_peaks(
        (np.array(mz, dtype=np.float64), np.array(intensity, dtype=np.float32))
    )
    if precursor_mz is not None:
        precursor = py.Precursor()
        precursor.setMZ(precursor_mz)
        precursor.setCharge(charge)
        spectrum.setPrecursors([precursor])
    return spectrum


def write_mzml(path, spectra):
    experiment = py.MSExperiment()
    source_file = py.SourceFile()
    source_file.setNameOfFile(os.path.basename(path))
    source_file.setPathToFile(os.path.abspath(path))
    source_file.setFileType("mzML")
    # Thermo RAW native ID format, needed by pyopenms.SpectrumLookup
    source_file.setNativeIDType("Thermo RAW file")
    source_file.setNativeIDTypeAccession("MS:1000768")
    experiment.setSourceFiles([source_file])
    for index, spectrum in enumerate(spectra, start=1):
        native_id = "controllerType=0 controllerNumber=1 scan=%d" % index
        spectrum.setNativeID(native_id)
        experiment.addSpectrum(spectrum)
    py.MzMLFile().store(path, experiment)


def make_mzml(path, ms2_spectra):
    """One MS1 spectrum plus one MS2 spectrum per entry of ``ms2_spectra``.

    ``ms2_spectra`` is a list of (retention time, precursor m/z) tuples.
    """
    spectra = [
        make_spectrum(
            1,
            100.0,
            [181.0707, 182.0740, 150.0, 100.0, 200.0],
            [10000.0, 500.0, 8000.0, 300.0, 200.0],
        )
    ]
    for rt, precursor_mz in ms2_spectra:
        spectra.append(
            make_spectrum(
                2,
                rt,
                [163.0601, 145.0495, 127.0390, 85.0284, 61.0284, 43.0180],
                [500.0, 400.0, 300.0, 200.0, 150.0, 100.0],
                precursor_mz=precursor_mz,
                charge=1,
            )
        )
    write_mzml(path, spectra)


def add_isotope_annotation(consensus_feature, intensity):
    """Attach the C13 metadata that bin/c13detection.py writes."""
    peptide = py.PeptideIdentification()
    peptide.setRT(consensus_feature.getRT())
    peptide.setMZ(consensus_feature.getMZ())
    mz_values = [
        consensus_feature.getMZ(),
        consensus_feature.getMZ() + 1.00335,
    ]
    intensities = [intensity, intensity / 10.0]
    peptide.setIdentifier("UNKNOWN_SEARCH_RUN_IDENTIFIER")
    peptide.setMetaValue("masstrace_centroid_mz", mz_values)
    peptide.setMetaValue("masstrace_intensity", intensities)
    peptide.setMetaValue("isotope_calcdist_mz", mz_values)
    peptide.setMetaValue("isotope_calcdist_int", intensities)
    peptide.setMetaValue("feature_quality", 1.0)
    peptide.setMetaValue("map_index", 0)
    peptide.setMetaValue("normalized_intensity", 1.0)
    consensus_feature.setPeptideIdentifications([peptide])


def make_consensus(path, n_maps, features, annotate_isotopes=False):
    """Write a consensus map from (mz, rt, [intensity, ...]) tuples."""
    consensus_map = py.ConsensusMap()
    headers = {}
    for index in range(n_maps):
        header = py.ColumnHeader()
        header.filename = f"map_{index + 1}.mzML"
        header.size = 1
        header.unique_id = 1000 + index
        headers[index] = header
    consensus_map.setColumnHeaders(headers)
    if annotate_isotopes:
        run = py.ProteinIdentification()
        run.setIdentifier("UNKNOWN_SEARCH_RUN_IDENTIFIER")
        consensus_map.setProteinIdentifications([run])
    for number, (mz, rt, intensities) in enumerate(features):
        consensus_feature = py.ConsensusFeature()
        consensus_feature.setMZ(mz)
        consensus_feature.setRT(rt)
        consensus_feature.setCharge(1)
        total = 0.0
        for map_index, intensity in enumerate(intensities):
            handle = py.BaseFeature()
            handle.setUniqueId((number + 1) * 100 + map_index)
            handle.setMZ(mz)
            handle.setRT(rt)
            handle.setIntensity(intensity)
            handle.setCharge(1)
            consensus_feature.insert(map_index, handle)
            total += intensity
        consensus_feature.setIntensity(total)
        if annotate_isotopes:
            add_isotope_annotation(consensus_feature, total)
        consensus_map.push_back(consensus_feature)
    consensus_map.sortByMZ()
    consensus_map.setUniqueIds()
    py.ConsensusXMLFile().store(path, consensus_map)


def make_featuremap(path, features):
    """features: list of (unique_id, mz, rt, intensity)."""
    feature_map = py.FeatureMap()
    for unique_id, mz, rt, intensity in features:
        feature = py.Feature()
        feature.setUniqueId(unique_id)
        feature.setMZ(mz)
        feature.setRT(rt)
        feature.setCharge(1)
        feature.setIntensity(intensity)
        feature.setOverallQuality(1.0)
        feature_map.push_back(feature)
    py.FeatureXMLFile().store(path, feature_map)


MANY_SPECTRA = "".join(
    "BEGIN IONS\nTITLE=spectrum_%d\nPEPMASS=%.1f\nCHARGE=1+\nMSLEVEL=2\n"
    "100.0 10\n110.0 5\nEND IONS\n" % (index + 1, 100.0 + 10 * index)
    for index in range(12)
)


def write_text(path, text):
    with open(path, "w", newline="\n") as handle:
        handle.write(text)


ISOTOPE_SPACING = 1.003355
# (m/z of the monoisotopic [M+H]+, apex RT in s, apex intensity per sample)
REQUANT_COMPOUNDS = [
    (200.1000, 50.0, {"S1": 1.0e5, "S2": 1.2e5, "S3": 0.9e5}),
    (300.1500, 90.0, {"S1": 2.0e5, "S2": 1.8e5, "S3": 2.2e5}),
    # below the FeatureFinderMetabo noise threshold (10) in S3: requantified
    (400.2000, 130.0, {"S1": 3.0e5, "S2": 2.5e5, "S3": 9.0}),
    # absent in S3: no candidate
    (500.2500, 170.0, {"S1": 1.5e5, "S2": 1.4e5}),
]


def make_requant_run(sample, path, sigma_s=3.0, rt_step_s=0.5):
    """Gaussian elution peaks (one isotope trace) on random background."""
    # fixed seed per sample: the fixtures are reproducible
    rng = np.random.default_rng({"S1": 1, "S2": 2, "S3": 3}[sample])
    experiment = py.MSExperiment()
    rt_values = np.arange(0.0, 200.0 + 1e-9, rt_step_s)
    for scan, rt in enumerate(rt_values, start=1):
        mz_values, intensities = [], []
        for mono_mz, apex_rt, apex in REQUANT_COMPOUNDS:
            height = apex.get(sample, 0.0) * math.exp(
                -((rt - apex_rt) ** 2) / (2 * sigma_s**2)
            )
            if height < 0.5:
                continue
            for k, ratio in enumerate((1.0, 0.2)):
                mz_values.append(mono_mz + k * ISOTOPE_SPACING)
                intensities.append(height * ratio)
        # without background OpenMS' noise estimation finds a single mass trace
        mz_values.extend(rng.uniform(150.0, 600.0, 40).tolist())
        intensities.extend(rng.uniform(20.0, 200.0, 40).tolist())
        spectrum = py.MSSpectrum()
        spectrum.setMSLevel(1)
        spectrum.setRT(float(rt))
        spectrum.setType(py.SpectrumSettings.SpectrumType.CENTROID)
        native_id = f"controllerType=0 controllerNumber=1 scan={scan}"
        spectrum.setNativeID(native_id)
        order = np.argsort(mz_values)
        spectrum.set_peaks(
            (
                np.asarray(mz_values, dtype=np.float64)[order],
                np.asarray(intensities, dtype=np.float32)[order],
            )
        )
        experiment.addSpectrum(spectrum)
    py.MzMLFile().store(path, experiment)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--requant":
        out = sys.argv[2] if len(sys.argv) > 2 else "."
        os.makedirs(out, exist_ok=True)
        for sample in ("S1", "S2", "S3"):
            make_requant_run(sample, os.path.join(out, f"{sample}.mzML"))
        return
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    os.makedirs(out, exist_ok=True)

    def path(name):
        return os.path.join(out, name)

    make_mzml(path("tiny.mzML"), [(100.0, 181.0707)])
    make_mzml(path("tiny_ms2.mzML"), [(100.0, 181.0707), (200.0, 150.0)])
    make_mzml(path("tiny_ms2b.mzML"), [(400.0, 182.0740)])

    # three input maps; the last feature has a missing value in map 3
    make_consensus(
        path("three_maps.consensusXML"),
        3,
        [
            (100.0, 100.0, [1000.0, 2000.0, 3000.0]),
            (150.0, 200.0, [4000.0, 5000.0, 6000.0]),
            (181.0707, 100.0, [7000.0, 8000.0]),
        ],
        annotate_isotopes=True,
    )

    # feature maps with unique ids that match the consensus feature handles
    make_featuremap(
        path("three_maps.featureXML"),
        [
            (100, 100.0, 100.0, 1000.0),
            (101, 150.0, 200.0, 4000.0),
            (102, 181.0707, 100.0, 7000.0),
        ],
    )

    # >9 features/spectra: only then does the lexical vs numeric ordering of
    # the part collection differ (1, 10, 11, ..., 2)
    many_features = [
        (100.0 + 10 * index, 100.0 + index, [1000.0 + index])
        for index in range(12)
    ]
    make_consensus(path("many_features.consensusXML"), 1, many_features)
    write_text(path("many_spectra.mgf"), MANY_SPECTRA)
    write_text(path("empty.mgf"), "# no spectra\n")

    write_text(
        path("sirius_sample.tsv"),
        TAB.join(["Feature_ID", "molecularFormula", "adduct", "rank"]) + "\n"
        + TAB.join(["e_100", "C6H12O6", "[M+H]+", "1"]) + "\n"
        + TAB.join(["e_101", "C9H12N2O4", "[M+H]+", "1"]) + "\n",
    )
    write_text(
        path("fingerid_sample.tsv"),
        TAB.join(["Feature_ID", "inchi", "smiles", "rank"]) + "\n"
        + TAB.join(["e_100", "InChI=1S/C6H12O6", "OCC1OC(O)C(O)C(O)C1O", "1"])
        + "\n"
        + TAB.join(["e_101", "InChI=1S/C9H12N2O4", "NC(=O)c1ccccc1", "1"])
        + "\n",
    )
    write_text(
        path("ms2query_sample.tsv"),
        TAB.join(["feature_id", "ms2query_model_prediction", "smiles"]) + "\n"
        + TAB.join(["e_300", "0.85", "OCC1OC(O)C(O)C(O)C1O"]) + "\n",
    )


if __name__ == "__main__":
    main()
