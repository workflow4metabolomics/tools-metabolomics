SIRIUS structure database data manager
======================================

Installs a custom `SIRIUS <https://github.com/sirius-ms/sirius>`_ structure
database into the ``sirius_databases`` tool data table and makes it selectable in
the ``metaboigniter_sirius_search`` tool.

Background
----------

SIRIUS computes molecular formulas locally, but CSI:FingerID fingerprint and
structure prediction are web services and need an account plus internet access.
A *custom structure database* is the offline alternative: SIRIUS searches it
locally with ``sirius structure --db <location>``. Such a database is created on
any machine with SIRIUS installed::

    sirius custom-db --input structures.tsv --name my_db --location my_db.siriusdb
    zip -r my_db.zip my_db.siriusdb

Data table
----------

``tool-data/sirius_databases.loc``, five tab separated columns::

    value   name   path   version   description

``path`` points to the installed database directory below
``$GALAXY_DATA_MANAGER_DATA_PATH/sirius_databases/``.

Installation
------------

1. Install this repository (``data_manager_sirius_structure_db``) from the Tool
   Shed and run the "SIRIUS structure database" data manager.
2. Upload a zip archive of the database, give it a name, and optionally a version
   and a description.
3. The database appears in the "Custom structure database" select of the SIRIUS
   tool.

The archive is checked for absolute paths, ``..`` entries and symbolic links
before it is unpacked.

Part of the W4M project: http://workflow4metabolomics.org
