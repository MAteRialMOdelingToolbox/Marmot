Installation
============

Requirements
************

Marmot itself requires the `Eigen <https://eigen.tuxfamily.org/>`_ library
and `Fastor <https://github.com/romeric/Fastor>`_.

These are header-only libraries, so no compilation is required.
Automatic differentiation uses Marmot's own number types and needs no further library.

Marmot requires Eigen 5. Fastor needs a patch on arm64 (Apple Silicon) that is not released upstream.
The conda channel ``https://repo.prefix.dev/matthiasneuner/edelweiss``
(recipes: `edelweiss-conda-channel <https://github.com/matthiasneuner/edelweiss-conda-channel>`_)
provides both, Fastor with this patch; install them from there, together with conda-forge:

.. code-block:: console

    mamba install -c https://repo.prefix.dev/matthiasneuner/edelweiss -c conda-forge "eigen>=5" fastor

Since they are headers only, they can also serve a build with another compiler, e.g., the system compiler of an
Abaqus installation: point ``CMAKE_PREFIX_PATH`` to the environment.
Marmot's CI builds and tests with the locked environment of EdelweissFE (``conda-lock.yml``),
which EdelweissFE and EdelweissMeshfree use, too.

Prebuilt conda package
**********************

Released versions of Marmot are available as the conda package ``marmot``
(Linux x86-64, macOS arm64 and x86-64, Windows x86-64), together with its dependencies:

.. code-block:: console

    conda create -n marmot -c https://repo.prefix.dev/matthiasneuner/edelweiss -c conda-forge marmot

The package contains the library, the headers and the CMake package files (``find_package(Marmot)``),
built from the public modules of this repository with portable compiler flags.
EdelweissFE's conda package ``edelweissfe`` depends on it.

Build Marmot yourself instead (see below) to develop it, to add modules
(including private ones), or to optimize for your CPU (``-DMARMOT_MARCH_NATIVE=ON``).
Do this in a separate environment, never in one with the ``marmot`` package installed:
installing a self-built Marmot there overwrites files conda manages, and packages compiled against the
packaged Marmot (such as ``edelweissfe``) would then run against a library they were not compiled for.

The package recipe is ``conda/recipe.yaml``; the ``conda`` workflow builds and tests it on every pull request
and uploads it for a release tag.

Building with Anaconda
**********************

Building with anaconda is the easiest way to get a working version of Marmot.

Assuming that you are in an empty directory,
you can quickly get a working version of Marmot in a Linux based
environment:

Installation steps
__________________

If necessary, get Miniforge:

.. code-block:: console
   :caption: Step 1

    curl -L -O \
        "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
    bash "Miniforge3-$(uname)-$(uname -m).sh" -b -p ./miniforge3

Add conda to your environment:

.. code-block:: console
   :caption: Step 2

    export MARMOTROOT=$PWD
    export PATH=$MARMOTROOT/miniforge3/bin:$PATH
    conda init --all
    exit

Restart shell and activate conda, then install the compilers and the dependencies:

.. code-block:: console
   :caption: Step 3

    export MARMOTROOT=$PWD
    conda activate
    mamba install -c https://repo.prefix.dev/matthiasneuner/edelweiss -c conda-forge \
        cmake make compilers "eigen>=5" fastor

Get Marmot:

.. code-block:: console
   :caption: Step 4

    cd $MARMOTROOT
    git clone https://github.com/MAteRialMOdelingToolbox/Marmot.git
    cd Marmot
    mkdir build
    cd build
    cmake \
        -DCMAKE_INSTALL_PREFIX=$CONDA_PREFIX \
        -DMARMOT_BUILD_PYTHON_BINDINGS=ON \
        ..
    make install
    ctest --output-on-failure

Build options
*************

The following CMake options adjust the build:

* ``-DBUILD_TESTING=OFF`` skips the test executables, e.g., for install-only builds.
* ``-DMARMOT_MARCH_NATIVE=ON`` compiles for the host CPU (``-march=native``, GCC/Clang only), which lets Fastor
  vectorize with AVX2/FMA. The resulting library does not run on older CPUs.
* ``-DMARMOT_ENABLE_COVERAGE=ON`` instruments the library and the tests for ``gcov`` (with ``-DCMAKE_BUILD_TYPE=Debug``).
* ``-DMARMOT_BUILD_PYTHON_BINDINGS=ON`` builds the Python bindings.

Modules
*******

Marmot consists of modules, one directory ``modules/<category>/<Name>/`` each, with the categories
``core``, ``materials``, ``elements``, ``particles``, ``materialpoints``, ``cells`` and ``cellelements``.
Every such directory containing a ``module.cmake`` is found automatically; a module of your own is added by placing
its directory there. The variables ``CORE_MODULES``, ``MATERIAL_MODULES``, ``ELEMENT_MODULES``, ``PARTICLE_MODULES``,
``MATERIALPOINT_MODULES``, ``CELL_MODULES`` and ``CELLELEMENT_MODULES`` (default ``all``) select a subset, e.g.,
``-DMATERIAL_MODULES="LinearElastic;VonMises"``; a name matching no module, e.g., ``none``, selects none of that category.

A ``module.cmake`` declares the module and, with ``REQUIRES``, the modules whose headers it includes, except modules
already required by a listed one:

.. code-block:: cmake

    marmot_add_module(MyMaterial
        REQUIRES MarmotFiniteStrainMechanicsCore)

Without a filter, every module must be buildable: requiring a module that does not exist (e.g., a misspelled name, or
a module whose repository is not checked out) fails configuring. With a filter, a module whose required module is
filtered out or does not exist is skipped with a warning; if it was selected explicitly, configuring fails instead.
A module sees only the headers of the modules it requires, so a missing ``REQUIRES`` shows as a compile error.
All modules are compiled into the one library ``libMarmot``.

Modules kept outside the Marmot source tree, e.g. in a private repository, are added with
``-DMARMOT_EXTRA_MODULE_DIRS="<dir>[;<dir>...]"``, each directory laid out like ``modules/``
(``<dir>/<category>/<Name>/module.cmake``). They are found, filtered and built like the modules in ``modules/``;
module names must be unique across all directories. Marmot can also be added to another CMake project with
``add_subdirectory``, which then sets ``MARMOT_EXTRA_MODULE_DIRS`` before adding it:

.. code-block:: cmake

    set(MARMOT_EXTRA_MODULE_DIRS "${CMAKE_CURRENT_SOURCE_DIR}/modules" CACHE STRING "" FORCE)
    add_subdirectory(external/Marmot)

Installing copies the headers of every built module to ``<prefix>/include/Marmot``.
Other CMake projects use the installed library through ``find_package``:

.. code-block:: cmake

    find_package(Marmot REQUIRED)
    target_link_libraries(<target> PRIVATE Marmot::Marmot)

``Marmot::Marmot`` brings along Eigen and Fastor; Fastor is found either through its CMake package or, if it was
installed as plain headers, through a header search.

Building on Windows
*******************

Marmot builds as a DLL with MSVC (Visual Studio 2022), in the ``Release`` configuration.
Install the dependencies from the conda channel as above (conda puts their headers under
``%CONDA_PREFIX%\Library``), then build Marmot from a *Developer PowerShell for VS 2022*,
with ``<prefix>`` = ``%CONDA_PREFIX%\Library``:

.. code-block:: console

    cmake -S Marmot -B Marmot/build -DCMAKE_PREFIX_PATH=<prefix> -DCMAKE_INSTALL_PREFIX=<prefix>
    cmake --build Marmot/build --config Release --parallel
    ctest --test-dir Marmot/build -C Release --output-on-failure
    cmake --install Marmot/build --config Release

This installs ``Marmot.dll`` into ``<prefix>/bin`` and its import library ``Marmot.lib`` into ``<prefix>/lib``.
Programs linking Marmot must find ``Marmot.dll`` at run time, e.g., through ``PATH``.

A Windows DLL exports only what is marked for export, which in Marmot is ``MARMOT_API``
(defined in ``Marmot/MarmotPortability.h``).
The rule for what is marked: the exported API is the interface layer through which a consumer drives Marmot,
that is, the element and material factories, the interface classes they hand out (``Marmot::Discretizations::Elements::Element``,
``Marmot::Discretizations::MaterialSection``, ``Marmot::Discretizations::ElementProperties``), and the few non-virtual functions a consumer calls on them,
marked at the smallest granularity that links (a single member rather than its class, where the class is otherwise
reached through virtual functions only).
Everything else is used through the virtual functions of the objects the factories create.
Exporting everything instead is not an option: it exceeds the limit of 65535 exported symbols of a Windows DLL,
since that would include every Eigen, Fastor and automatic differentiation template instantiated in Marmot.
Code that needs more of Marmot must mark it ``MARMOT_API``, following the rule above.
To check this without Windows, configure with ``-DMARMOT_EXPORT_API_ONLY=ON``,
which exports only the ``MARMOT_API`` symbols on Linux and macOS, too; the Ubuntu CI builds this way as well.
The module tests link Marmot's object files directly and are not affected.
The one test that is, ``TestExportedAPI`` in ``tests/consumer``, links the shared library only and uses Marmot
as a consumer does; it is the test that fails when the exported API is incomplete.

Marmot's global constants are defined ``inline const`` in the headers, not ``extern const`` in a source file:
exported data would have to be marked ``MARMOT_API`` as well, and could not be used in constant expressions
across the DLL boundary.
An ``inline`` variable is instantiated in every translation unit that includes its header, so everything its
initializer calls must be defined in a header, too (or be marked ``MARMOT_API``). New modules must follow this.
Likewise, include ``Marmot/MarmotPortability.h`` (e.g., through ``Marmot/MarmotJournal.h``) before using
``__PRETTY_FUNCTION__``, which MSVC does not provide.
The Python bindings are not yet supported on Windows, nor with ``MARMOT_EXPORT_API_ONLY``;
configuring with ``-DMARMOT_BUILD_PYTHON_BINDINGS=ON`` fails there.

Building with Python Bindings
*****************************

Marmot optionally provides a Python interface using `nanobind <https://github.com/wjakob/nanobind>`_ (Python 3.10 or
newer). It also builds with a free-threaded Python, such as the Python 3.14 of the EdelweissFE environment, which
requires CMake 3.30 or newer; the module then runs without the GIL, and every call of a solver locks that solver.
To enable the Python module, configure CMake with `-DMARMOT_BUILD_PYTHON_BINDINGS=ON`:

.. code-block:: console

    cmake -DCMAKE_INSTALL_PREFIX=$CONDA_PREFIX -DMARMOT_BUILD_PYTHON_BINDINGS=ON ..
    make install
    ctest --output-on-failure

After installation, the ``marmot`` package is available directly in Python:

.. code-block:: python

    import marmot
    import numpy as np

    props = np.array([20000.0, 0.25])
    solver = marmot.solvers.HypoElasticSolver("LINEARELASTIC", props)


