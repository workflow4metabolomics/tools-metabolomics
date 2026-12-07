metaboigniter helper tools
==========================

Galaxy wrappers for the helper scripts that `nf-core/metaboigniter
<https://github.com/nf-core/metaboigniter>`_ ships in its ``bin/`` directory,
plus the SIRIUS driver used by the pipeline.

None of the scripts is published as a package, so they are vendored into
``bin/`` (MIT licence, taken from nf-core/metaboigniter 2.0.1, commit
``795cc0ead15bb893c24dd30a5eb1415711f54daf``) and each one is wrapped by its own
tool XML. Every tool declares the script it calls in ``<required_files>`` and uses
the ``pyopenms`` (or ``pandas``/``sirius-csifingerid``) requirements of the
pipeline.

Tools
-----

===============================================  ===============================
Tool id                                          bin/ script
===============================================  ===============================
``metaboigniter_pyopenms_split``                 ``bin/split.py``
``metaboigniter_pyopenms_reloadmaps``            ``bin/reloadmaps.py``
``metaboigniter_pyopenms_libbuilder``            ``bin/lib_generator.py``
``metaboigniter_pyopenms_merge``                 ``bin/merge.py``
``metaboigniter_pyopenms_c13detection``          ``bin/c13detection.py``
``metaboigniter_pyopenms_msmapping``             ``bin/extract_mapping.py``
``metaboigniter_pyopenms_splitconsensus``        ``bin/split_consensus.py``
``metaboigniter_pyopenms_generatesearchparams``  ``bin/generate_ms_params.py``
``metaboigniter_pyopenms_conctsv``               ``bin/conc_tsv.py``
``metaboigniter_pyopenms_export``                ``bin/cleanup.py``
``metaboigniter_pyopenms_splitmgf``              ``bin/split_mgf.py``
``metaboigniter_general_mergefile``              ``cat`` (pipeline step)
``metaboigniter_sirius_search``                  ``bin/siriussearch.sh``
===============================================  ===============================

The tool ids are identical to the placeholder ids in the Galaxy conversion of
the pipeline, so a converted workflow can be re-pointed at these tools without
editing the ``tool_id`` fields.

Data types
----------

The OpenMS formats (``consensusxml``, ``featurexml``, ``mzml``) and ``mgf`` are
Galaxy built-in datatypes. The SIRIUS ``.ms`` format has no datatype in Galaxy;
those files are handled as ``txt``.

Tests
-----

The fixtures are synthetic and tiny (a few spectra and features, generated with
``test-data/generate_test_data.py``), so the suite runs in seconds::

    planemo test tools/metaboigniter/

Dependencies
------------

* ``pyopenms 2.9.1`` (11 tools) -- the version the pipeline pins; it brings
  ``python 3.11``, ``numpy 1.23`` and ``pandas``.
* ``pandas 2.1.4`` (``metaboigniter_pyopenms_conctsv``)
* ``sirius-csifingerid 5.8.6`` and ``bash`` (``metaboigniter_sirius_search``)
* ``coreutils`` (``metaboigniter_general_mergefile``)

Custom SIRIUS structure databases for ``metaboigniter_sirius_search`` are
installed with ``tools/sirius_data_manager`` (repository
``data_manager_sirius_structure_db``).

Licence
-------

The wrappers are released under the MIT licence, like nf-core/metaboigniter. The
vendored scripts keep their original copyright (Payam Emami, Axel Walter) and
MIT licence header.
