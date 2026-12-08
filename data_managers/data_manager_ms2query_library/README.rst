MS2Query library data manager
=============================

Installs pre-trained MS2Query libraries into the ``ms2query_libraries`` tool data
table used by the ``ms2query`` tool (repository ``ms2query``).

Libraries
---------

===========================  ==========================================  ==========
 Library                      DOI                                         Size
===========================  ==========================================  ==========
 GNPS 15-12-2021 (positive)   10.5281/zenodo.7947603                      ~2 GB
 GNPS 15-12-2021 (negative)   10.5281/zenodo.7944658                      ~0.9 GB
===========================  ==========================================  ==========

The files are downloaded from Zenodo on request and verified against the MD5
checksums reported by the Zenodo API. Files that already exist with the expected
checksum are reused, so repeating an installation (or a nightly test with a cached
data path) does not download them again.

The download is written to the ``extra_files_path`` of the data manager output
dataset. When the data manager finishes, the Galaxy data manager framework moves
that directory to ``$GALAXY_DATA_MANAGER_DATA_PATH/ms2query_libraries/<value>``
(merging into an existing directory) and stores the final absolute path in the
data table.

The data table ``value`` (and therefore the directory name) is the library DOI
with ``/`` replaced by ``_``, e.g. ``10.5281_zenodo.7947603``. DOIs are unique and
version specific, so installing a newer version of a library adds a separate
entry instead of replacing one that existing workflows may still point to.

The download runs on the Galaxy server and needs internet access plus about
twice the library size in free disk space. If Galaxy runs tools in containers,
check that the ``ms2query_libraries`` directory is mounted into job containers
(part of the standard ``tool_data_path`` handling).

Data table columns
------------------

``value``, ``name``, ``path``, ``polarity``, ``ms2query_version``, ``doi``,
``description``

Tests
-----

The tests exercise both bundles in a ``--run-test`` mode that skips the actual
download, so they run offline; they assert the attribute/value pairs of the
emitted ``data_manager_json`` and run for both bundles::

    planemo test data_manager/ms2query_library_manager.xml

``tool_data_table_conf.xml.test`` (pointing at ``test-data/ms2query_libraries.loc``)
gives the data manager framework a writable location, so a successful data manager
job also exercises the ``<move>``/``<value_translation>`` machinery. Rows written
there are development artefacts and can be deleted.

End-to-end checks
-----------------

Without Galaxy (validates the data contract, needs the download)::

    python data_manager/install_ms2query_library.py --bundle negative \
        --ms2query-version 1.2.3 --target ./extra_files --out dm.json
    # then move ./extra_files to $GALAXY_DATA_MANAGER_DATA_PATH/ms2query_libraries/<value>,
    # write the loc row with that absolute path, and run the ms2query tool with
    # --library/--ionmode/--library-version taken from the loc row

With Galaxy (validates the framework seam), serve the data manager and the
consumer tool in one instance and run the data manager from *Local data*::

    planemo serve data_managers/data_manager_ms2query_library \
        --extra_tools tools/ms2query --galaxy_root /path/to/galaxy \
        --biocontainers
