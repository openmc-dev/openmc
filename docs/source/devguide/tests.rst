.. _devguide_tests:

==========
Test Suite
==========

Use the regression suite (``tests/regression_tests/``) to check whether OpenMC
output matches a saved baseline from a previous run, typically stored in
``results_true.dat``. Depending on the test harness, the comparison can use
selected output values, a hash, or an output file.

The Python unit test suite (``tests/unit_tests/``) covers individual Python API
functions and classes as well as focused checks of OpenMC behavior. Use this
suite for tests that run OpenMC and check the results against an analytical
expectation.

Prerequisites
-------------

- The test suite relies on the third-party `pytest <https://docs.pytest.org>`_
  package. To run either or both the regression and unit test suites, it is
  assumed that you have OpenMC fully installed, i.e., the :ref:`scripts_openmc`
  executable is available on your :envvar:`PATH` and the :mod:`openmc` Python
  module is importable. In development where it would be onerous to continually
  install OpenMC every time a small change is made, it is recommended to install
  OpenMC in development/editable mode. With setuptools, this is accomplished by
  running::

      python -m pip install -e .[test]

- The test suite requires a specific set of cross section data in order for
  tests to pass. A download URL for the data that OpenMC expects can be found
  within ``tools/ci/download-xs.sh``. Once the tarball is downloaded and
  unpacked, set the :envvar:`OPENMC_CROSS_SECTIONS` environment variable to the
  path of the ``cross_sections.xml`` file within the unpacked data.
- In addition to the HDF5 data, some tests rely on ENDF files. A download URL
  for those can also be found in ``tools/ci/download-xs.sh``. Once the tarball
  is downloaded and unpacked, set the :envvar:`OPENMC_ENDF_DATA` environment
  variable to the top-level directory of the unpacked tarball.
- Some tests require `NJOY <https://www.njoy21.io/NJOY2016>`_ to preprocess
  cross section data. The test suite assumes that you have an ``njoy``
  executable available on your :envvar:`PATH`.
- OpenMC should be compiled with ``-DOPENMC_ENABLE_STRICT_FP=on`` to ensure
  reproducible floating-point results across platforms and optimization levels.
  Without this flag, regression tests may not match reference values.

Running Tests
-------------

To execute the Python test suite, go to the ``tests/`` directory and run::

    pytest

If you want to collect information about source line coverage in the Python API,
you must have the `pytest-cov <https://pypi.org/project/pytest-cov>`_ plugin
installed and run::

    pytest --cov=../openmc --cov-report=html

To execute the C++ test suite, go to your build directory and run::

    ctest

If you want to view testing output on failure run::

    ctest --output-on-failure

Possible Reasons for Test Failures
----------------------------------

You may find that when you run the test suite, not everything passes. First,
make sure you have satisfied all the prerequisites above. After you have done
that, consider the following:

- When building OpenMC, make sure you run CMake with
  ``-DOPENMC_ENABLE_STRICT_FP=on``. This prevents the compiler from applying
  floating-point optimizations (such as replacing math library calls with
  builtins or contracting multiply-add into FMA instructions) that can produce
  bit-level differences across platforms and optimization levels. Any
  ``CMAKE_BUILD_TYPE`` can be used.
- Because tallies involve the sum of many floating point numbers, the
  non-associativity of floating point numbers can result in different answers
  especially when the number of threads is high (different order of operations).
  Thus, if you are running on a CPU with many cores, you may need to limit the
  number of OpenMP threads used. It is recommended to set the
  :envvar:`OMP_NUM_THREADS` environment variable to 2.
- Recent versions of NumPy use instruction dispatch that may generate different
  results depending the particular ISA that you are running on. To avoid issues,
  you may need to disable AVX512 instructions. This can be done by setting the
  :envvar:`NPY_DISABLE_CPU_FEATURES` environment variable to "AVX512F
  AVX512_SKX". When NumPy/SciPy are built against OpenBLAS, you may also need to
  limit the number of threads that OpenBLAS uses internally; this can be done by
  setting the :envvar:`OPENBLAS_NUM_THREADS` environment variable to 1.

Comparing Recorded Particle Histories
------------------------------------

``tools/dev/compare_tracks.py`` compares two completed, self-contained version-3.0
or 3.1 track files using :class:`openmc.Tracks`. It reports the first difference
in the recorded states without rerunning transport or changing its random-number
stream. From a checkout with the OpenMC Python package installed, run::

    python tools/dev/compare_tracks.py reference/tracks.h5 candidate/tracks.h5

The JSON report has a ``status`` of ``match``, ``mismatch``, or ``invalid_input``.
The corresponding exit codes are 0, 1, and 2. Save the report using shell
redirection if needed. Both input files are read-only. Invalid file types,
unsupported versions, malformed state schemas, and inconsistent particle
offsets are reported as invalid input, rather than treated as matching data.
Two files with no recorded histories are also invalid for this comparison.
Version-3.0 particle indices are normalized to the corresponding PDG numbers
used in version 3.1, so equivalent particle types compare equal across formats.

Histories are aligned by their numeric ``(batch, generation, particle number)``
identifier, independent of HDF5 dataset order. Within a history, particle tracks
and their states are compared in recorded order. State fields are compared in
the order ``r.x``, ``r.y``, ``r.z``, ``u.x``, ``u.y``, ``u.z``, ``E``, ``time``,
``wgt``, ``cell_id``, ``cell_instance``, and ``material_id``. The earliest
differing state takes precedence over field order. Common prefixes are checked
before reporting an extra particle track or state. Missing histories, differing
particle types, and differing record counts have distinct report kinds.

A numerical mismatch includes the history identifier, zero-based
``particle_index`` and ``state_index``, field name, values from both runs, and
the binary64 bit patterns for floating-point fields. Finite floating-point
values also include ``ulp_distance``: the number of representable steps between
them, counting the two signed zeros as the same numeric point. For example,
``1.0`` and its next larger representable value differ by one step. Signed zeros
nevertheless compare unequal because their bits differ. NaNs and infinities
are compared by bits, including NaN payloads, and have no finite ULP distance
(``null`` in JSON). Floating-point values are represented as strings so that
nonfinite values remain valid JSON. Integer fields compare exactly.

The comparison ignores HDF5 padding, byte order, and incidental file attributes
such as timestamps. It does not compare complete HDF5 file bytes. The reader
loads both files into memory; select a small set of histories for a focused
diagnostic run.

For a cross-platform investigation, start with serial, single-threaded
fixed-source runs and explicit track identifiers. For example, configure the
same model before exporting it on each system:

.. code-block:: python

    model.settings.run_mode = 'fixed source'
    model.settings.batches = 2
    model.settings.particles = 100
    model.settings.seed = 1
    model.settings.event_based = False
    model.settings.shared_secondary_bank = False
    model.settings.track = [(1, 1, 1), (1, 1, 2), (2, 1, 1)]

Use the same source distribution and nuclear data, build with
``OPENMC_ENABLE_STRICT_FP=ON``, and set ``OMP_NUM_THREADS=1``. Explicit
:attr:`openmc.Settings.track` identifiers avoid relying on which histories a
parallel run encounters before reaching ``max_tracks``. Repeat each native
configuration before comparing platforms. Retain the source revision, compiler
commands, build configuration, executable and input digests, dependency
versions, RNG settings, and floating-point environment with each result.
Strict compiler settings do not themselves make different system math libraries
produce identical values.

With the local secondary bank used above, ``particle_index=0`` denotes the
primary particle and subsequent indices denote the recorded secondary
execution sequence. These indices are not persistent genealogy IDs. Shared
secondary-bank transport uses separate particle identifiers and should be
investigated separately. The tool reports the first *recorded-state*
difference, not necessarily the first differing numerical operation: track
files do not contain operation operands, reaction identifiers, or RNG state.
Use the reported history and its preceding matching states to narrow further
debugger or operation-level tracing without introducing additional RNG draws.
A match establishes equality of the selected recorded histories, not of every
unrecorded operation or tally in the calculation.

Debugging Tests in CI
---------------------

Tests can be debugged in CI using a feature called 
`tmate <https://github.com/mxschmitt/action-tmate?tab=readme-ov-file#debug-your-github-actions-by-using-tmate>`_. 
CI debugging can be
enabled by including "[gha-debug]" in the commit message. When the test fails, a
link similar to the one shown below will be provided in the GitHub Actions
output after failure occurs. Logging into the provided link will allow you to
debug the test in the CI environment. The following is an example of the output
shown in the CI log that provides the link to the tmate session:

.. code-block:: text
   :linenos:

   Created new session successfully
   ssh 2VcykjU7vNdvAzEjQcc839GM2@nyc1.tmate.io
   https://tmate.io/t/2VcykjU7vNdvAzEjQcc839GM2
   Entering main loop
   Web shell: https://tmate.io/t/2VcykjU7vNdvAzEjQcc839GM2
   SSH: ssh 2VcykjU7vNdvAzEjQcc839GM2@nyc1.tmate.io
   ...


Generating XML Inputs
---------------------

Many of the regression tests rely on the Python API to build an appropriate
model. However, it can sometimes be desirable to work directly with the XML
input files rather than having to run a script in order to run the problem/test.
To build the input files for a test without actually running the test, you can
run::

    pytest --build-inputs <name-of-test>

Adding C++ Unit Tests
---------------------

The C++ test suite uses Catch2 integrated with CTest. Each header file should
have a corresponding test file in ``tests/cpp_unit_tests/``. If the test file
does not exist run::

    touch test_<name-of-header-file>.cpp

The file must be added to the CMake build system in
``tests/cpp_unit_tests/CMakeLists.txt``. ``test_<name-of-header-file>`` should
be added to ``TEST_NAMES``.

To add a test case to ``test_<name-of-header-file>.cpp`` ensure
``catch2/catch_test_macros.hpp`` is included. A unit test can then be added
using the ``TEST_CASE`` macro and the ``REQUIRE`` assertion from Catch2.

Adding Tests to the Regression Suite
------------------------------------

To add a new test to the regression test suite, create a sub-directory in the
``tests/regression_tests/`` directory. To configure a test you need to add the
following files to your new test directory:

    * OpenMC input XML files, if they are not generated through the Python API
    * **test.py** - Python test driver script; please refer to other tests to
      see how to construct. Any output files that are generated during testing
      must be removed at the end of this script.
    * **inputs_true.dat** - ASCII file that contains Python API-generated XML
      files concatenated together. When the test is run, inputs that are
      generated are compared to this file.
    * **results_true.dat** - ASCII file that contains the expected results from
      the test. The file *results_test.dat* is compared to this file during the
      execution of the python test driver script. When the above files have been
      created, generate a *results_test.dat* file and copy it to this name and
      commit. It should be noted that this file should be generated with basic
      compiler options during openmc configuration and build (e.g., no MPI, no
      debug/optimization).

For tests using the Python API, both the **inputs_true.dat** and
**results_true.dat** files can be generated automatically in the correct format
via::

    pytest --update <name-of-test>

In addition to this description, please see the various types of tests that are
already included in the test suite to see how to create them. If all is
implemented correctly, the new test will automatically be discovered by pytest.
