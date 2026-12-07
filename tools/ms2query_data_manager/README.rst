MS2Query library data manager
=============================

Installs MS2Query libraries into the ``ms2query_libraries`` tool data table.

Library sources
---------------

**Pre-trained GNPS libraries** are downloaded from Zenodo on request, with MD5
verification against the checksums reported by the Zenodo API:

===========================  ==========================================  ==========
 Library                      DOI                                         Size
===========================  ==========================================  ==========
 GNPS 15-12-2021 (positive)   10.5281/zenodo.7947603                      ~2 GB
 GNPS 15-12-2021 (negative)   10.5281/zenodo.7944658                      ~0.9 GB
===========================  ==========================================  ==========

**Local bundles** are zip archives produced by the ``ms2query_build_library``
tool (an in-house library built from your own spectra). The data manager
validates the six file types MS2Query 1.2.x needs (``.sqlite``, Spec2Vec
``.model`` + ``.npy`` arrays, MS2Deepscore ``.hdf5``, ``.onnx``, and the two
``*_embeddings.pickle`` files), renames them to canonical names and detects the
ionization mode from the SQLite library.

Installation
------------

1. Install this repository (``data_manager_ms2query_library``) from the Tool
   Shed; the Tool Shed data manager framework adds the data manager tool to
   ``data_manager_conf.xml`` and the ``ms2query_libraries`` table to
   ``tool_data_table_conf.xml`` on the Galaxy side.
2. Run the data manager tool (Local data > *MS2Query library*), pick a bundle and
   execute. Files are stored below
   ``$GALAXY_DATA_MANAGER_DATA_PATH/ms2query_libraries/<value>/``.
3. If Galaxy runs jobs in containers, make sure that directory is mounted into
   the job containers (it is part of the standard ``tool_data_path`` handling).

Data table columns
------------------

``value``, ``name``, ``path``, ``polarity``, ``ms2query_version``, ``doi``,
``description``

Tests
-----

The tests run offline: the download operation is exercised in a ``--run-test``
mode that skips the actual download, and the local-archive operation uses a
dummy bundle in ``test-data/``. Run::

    planemo test tool_data_table_conf.xml.test data_manager/ms2query_library_manager.xml
