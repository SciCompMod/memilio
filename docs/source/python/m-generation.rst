MEmilio Generation
===================

The ``memilio-generation`` package contains two independent tools, each with its own dependencies and installation requirements:

* **Model Generator:** generates a C++ compartmental model with Python bindings from a YAML/TOML configuration file. See :doc:`m-modelgenerator`.
* **Bindings Generator:** automatically generates Python bindings from existing C++ model source files using libclang. See :doc:`m-bindingsgenerator`.

.. toctree::
   :maxdepth: 1
   :hidden:

   m-modelgenerator
   m-bindingsgenerator

Installation
------------

.. code-block:: console

    # Model Generator only (no libclang required)
    python -m pip install -e pycode/memilio-generation

    # Model Generator + Bindings Generator (installs python clang)
    python -m pip install -e "pycode/memilio-generation[bindings]"

The Model Generator only requires ``jinja2``, ``pyyaml``, and (on Python < 3.11) ``tomli``.
The Bindings Generator additionally needs the python package ``clang==21.*`` and the
``python3.x-dev`` system libraries (see :doc:`m-bindingsgenerator` for details).

For the general installation guide, see :ref:`python-package-installation`.
