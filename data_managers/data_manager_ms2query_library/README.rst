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
checksums reported by the Zenodo API. They are stored below
``$GALAXY_DATA_MANAGER_DATA_PATH/ms2query_libraries/<value>/``.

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
download, so they run offline. Run::

    planemo test data_manager/ms2query_library_manager.xml
