MS-DIAL Console for Galaxy
==========================

This wrapper uses the upstream Linux x86-64 container for LC-MS analysis.
The wrapper selects release tag ``5.5.261105``. The tested image has digest
``sha256:56a900efcbacde14c75ddbd85db9888992ea9a1e737e84292655ab93927c407d``.
Its rebuilt console reports version 5.5.261208 from the same upstream source commit.
The source is licensed under LGPL-3.0 and the MS-DIAL assembly under CC BY 4.0.
See the `MS-DIAL release <https://github.com/systemsomicslab/MsdialWorkbench/tree/MSDIAL-v5.5.261105#source-code-license>`_
and the `published image <https://github.com/systemsomicslab/docker-MSDIAL.console/pkgs/container/msdial-console>`_.

Galaxy executes a job script inside the container. The image's Docker
entrypoint launches MS-DIAL, so route tool ID ``msdial_console`` to a
Docker-enabled job destination with this setting in ``job_conf.yml``::

    docker_run_extra_arguments: --entrypoint=/usr/bin/env

For a local Docker test, run::

    planemo test --docker --docker_run_extra_arguments=--entrypoint=/usr/bin/env tools/msdial_console

The test mzML contains a synthetic chromatographic peak at m/z 150.1234 and
one tandem spectrum. The small MSP library matches that spectrum.
