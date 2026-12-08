#!/usr/bin/env python
"""Regenerate the synthetic test fixtures of the metaboigniter tool suite.

The fixtures are tiny (a handful of spectra and features) so that the whole
suite can be tested in seconds without downloading data. Run with an
environment that has pyopenms 2.9.1:

    python generate_test_data.py <output dir>

Only the files that are *inputs* of the tests are written here; the expected
output files are created by running the tools (see README.rst).
"""

import os
import sys

import numpy as np
import pyopenms as py

TAB = "\t"


def make_spectrum(level, rt, mz, intensity, precursor_mz=None, charge=None):
    spectrum = py.MSSpectrum()
    spectrum.setMSLevel(level)
    spectrum.setRT(rt)
    spectrum.set_peaks((np.array(mz, dtype=np.float64), np.array(intensity, dtype=np.float32)))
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
        spectrum.setNativeID("controllerType=0 controllerNumber=1 scan=%d" % index)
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
    mz_values = [consensus_feature.getMZ(), consensus_feature.getMZ() + 1.00335]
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
    """features: list of (mz, rt, [intensity, ...]) with one intensity per map."""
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


def write_text(path, text):
    with open(path, "w", newline="\n") as handle:
        handle.write(text)


SIRIUS_INPUT = """>compound 1-1--1--UNKOWN
>parentmass 181.07066
>charge 1
>rt 100.0
>ms1peaks
181.07066 10000
182.074 500
163.0601 900

>collision 35
163.0601 500
145.0495 400
127.039 300
85.0284 200
61.0284 150
43.018 100

>compound 2-2--2--UNKOWN
>parentmass 221.09262
>charge 1
>rt 200.0
>ms1peaks
221.09262 8000
179.0582 1200

>collision 35
179.0582 600
161.0477 200
135.0441 150
72.0089 100

>compound 3-3--3--UNKOWN
>parentmass 268.10403
>charge 1
>rt 300.0
>ms1peaks
268.10403 5000
136.0618 2500

>collision 35
136.0618 900
119.0354 300
94.0405 100
"""


def main():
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
    make_consensus(path("single_map.consensusXML"), 1, [(181.0707, 100.0, [9000.0])])

    # feature maps with unique ids that match the consensus feature handles
    make_featuremap(
        path("three_maps.featureXML"),
        [(100, 100.0, 100.0, 1000.0), (101, 150.0, 200.0, 4000.0), (102, 181.0707, 100.0, 7000.0)],
    )
    make_featuremap(
        path("requant_map1.featureXML"),
        [(100, 100.0, 100.0, 1100.0), (999, 300.0, 300.0, 50.0)],
    )
    make_featuremap(
        path("requant_map2.featureXML"),
        [(101, 150.0, 200.0, 4100.0), (102, 181.0707, 100.0, 7100.0)],
    )
    make_featuremap(path("single_map.featureXML"), [(200, 181.0707, 100.0, 9000.0)])

    write_text(path("sirius_input.ms"), SIRIUS_INPUT)

    write_text(
        path("sirius_sample.tsv"),
        TAB.join(["Feature_ID", "molecularFormula", "adduct", "rank"]) + "\n"
        + TAB.join(["e_100", "C6H12O6", "[M+H]+", "1"]) + "\n"
        + TAB.join(["e_101", "C9H12N2O4", "[M+H]+", "1"]) + "\n",
    )
    write_text(
        path("fingerid_sample.tsv"),
        TAB.join(["Feature_ID", "inchi", "smiles", "rank"]) + "\n"
        + TAB.join(["e_100", "InChI=1S/C6H12O6", "OCC1OC(O)C(O)C(O)C1O", "1"]) + "\n"
        + TAB.join(["e_101", "InChI=1S/C9H12N2O4", "NC(=O)c1ccccc1", "1"]) + "\n",
    )
    write_text(
        path("ms2query_sample.tsv"),
        TAB.join(["feature_id", "ms2query_model_prediction", "smiles"]) + "\n"
        + TAB.join(["e_300", "0.85", "OCC1OC(O)C(O)C(O)C1O"]) + "\n",
    )
    write_text(
        path("sirius_sample_part1.tsv"),
        TAB.join(["Feature_ID", "molecularFormula"]) + "\n" + TAB.join(["e_100", "C6H12O6"]) + "\n",
    )
    write_text(
        path("sirius_sample_part2.tsv"),
        TAB.join(["Feature_ID", "molecularFormula"]) + "\n" + TAB.join(["e_101", "C9H12N2O4"]) + "\n",
    )


if __name__ == "__main__":
    main()
