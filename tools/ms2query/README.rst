MS2Query
========

Galaxy wrappers for `MS2Query <https://github.com/iomega/ms2query>`_, a tool for
MS/MS spectral library matching that reports both exact matches and chemically
similar analogues (de Jonge et al., *Nat Commun* 14, 1752 (2023),
https://doi.org/10.1038/s41467-023-37446-4).

Tools
-----

``ms2query``
    Search MS/MS spectra (mgf, msp, mzML, mzXML, json) against an installed
    MS2Query library and report the best exact/analogue matches with scores,
    precursor m/z differences, structures and compound classes.

``ms2query_build_library``
    Build an MS2Query library bundle from an annotated mass spectral library,
    either by re-using the published MS2Deepscore/Spec2Vec models or by training
    new models. The resulting zip is installed with the data manager below.

Libraries
---------

Libraries (models + embeddings + SQLite spectra database) are installed per
instance by the *MS2Query library* data manager from the companion repository
``data_manager_ms2query_library``:

- GNPS 15-12-2021, positive mode -- https://doi.org/10.5281/zenodo.7947603 (~2 GB)
- GNPS 15-12-2021, negative mode -- https://doi.org/10.5281/zenodo.7944658 (~0.9 GB)
- locally built bundles (output of ``ms2query_build_library``)

After installation, libraries appear in the library selection of both tools.

Version note
------------

These wrappers target MS2Query **1.2.3**, the version used by
nf-core/metaboigniter, with the 2021 GNPS library of the same generation
(MS2Deepscore ``.hdf5`` model, pickled embeddings). MS2Query >= 1.3 uses a
different model/embedding format (``.pt`` + parquet) and needs separate wrappers
and library installations.

Resources
---------

MS2Query loads the whole library into memory (about 2 GB for the GNPS positive
library) and searches roughly one spectrum per second per core. Give search jobs
at least 4-8 GB of RAM.

Tests
-----

The search tests use a 100-spectrum subset of the GNPS 15-12-2021 library with
the published MS2Query 1.2.3 models
(``test-data/ms2query_library``, taken from the ``tests/test_files`` folder of
the upstream MS2Query repository, Apache-2.0). Run::

    planemo test --biocontainers ms2query.xml ms2query_build_library.xml
