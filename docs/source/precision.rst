Floating-Point Precision
========================

A ``real_t`` type is defined in :cpp-source:`real_type.H` and is used
for the floating-point type.  This is set at compile-time based
on the ``PRECISION`` make variable.

Four different floating-point precisions are supported:

* 64-bit : this is the standard C++ ``double``.

  This is enabled by compiling with ``PRECISION=DOUBLE``.

* 80-bit : this is available on x86 architectures as ``long double``.  It gets about
  3 significant digits more precision.

  .. note::

     Intel-based processors (via the `x87 floating point unit <https://en.wikipedia.org/wiki/X87>`_) have
     direct hardware support for 80-bit math, so this precision is fast.

  This is enabled by compiling with ``PRECISION=LONG_DOUBLE``.

  .. warning::

     On ARM-based Macs, this will give the same precision as 64-bit.

* 128-bit : this is implemented using ``__float128`` and `libquadmath <https://gcc.gnu.org/onlinedocs/libquadmath/>`_.

  This is enabled by compiling with ``PRECISION=FLOAT128``.

  .. warning::

     apple-clang does not support ``__float128``, so on a Mac, you
     need to install the latest GCC via ``brew`` and build with ``CXX=g++-15``
     (for GCC 15).

* 256-bit : this is implement using the `Boost library <https://www.boost.org/>`_ and
  ``boost::multiprecision``.

  This is enabled by compiling with ``PRECISION=BOOST256``.


Checking floating point properties
----------------------------------

You can use ``tests/test_precision.cpp`` to check the precision on your computer.  This
is built (e.g. for 80-bit precision) as:

.. prompt:: bash

   cd tests
   make -B PRECISION=LONG_DOUBLE

and then run as:

.. prompt:: bash

   ./test_precision

.. tip::

   The ``-B`` flag forces a rebuild in case the precision changes.  You can also
   do ``make clean`` before rebuilding.

This will report both the data size and floating point properties as well as test out
the printing functions.

The floating point properties are:

.. list-table::
   :header-rows: 1

   * - type
     - storage bytes
     - machine ε
     - min exponent
     - max exponent
   * - ``double``
     - 8
     - 2.220e-16
     - 10**-307
     - 10**308
   * - ``long double``
     - 16
     - 1.084e-19
     - 10**-4931
     - 10**4932
   * - ``__float128``
     - 16
     - 1.926e-34
     - 10**-4931
     - 10**4932
   * - Boost 256-bit
     - 64
     - 9.056e-72
     - 10**-78862
     - 10**78862

.. note::

   GCC uses a 16-byte memory slot to hold the 80-bit ``long double``, with padding to align
   to memory boundaries.  This still uses the hardware support for 80-bit precision.

   Boost has overhead for storing the 256-bit floating point in its implementation.

Initializing constants
----------------------

The :cpp-source:`real_type.H` provides several tools for initializing ``real_t`` constants
with the correct precision:

* :cpp-source:`str_to_real_t() <real_type.H:str_to_real_t()>` : This takes a
  ``const char*`` and converts it to a ``real_t`` using the parser appropriate for the data type.

* ``_rt`` suffix : Writing a number like ``0.1_rt`` will initialize the literal
  with the full precision of the ``real_t``.

  For 128- and 256-bit types, floating-point literals are interpreted as
  a character pack and then parsed using :cpp-source:`str_to_real_t() <real_type.H:str_to_real_t()>`.

.. important::

   Floating-point ``_rt`` literals are parsed at runtime in 128- and 256-bit
   builds and cannot initialize a ``constexpr`` variable.


Math functions
--------------

:cpp-source:`mp_math.H` provides wrappers for all of the math library functions needed
by the EOS.  These should be used in place of the standard library version.
E.g., use :cpp-source:`mp::pow(x, y) <mp_math.H:pow()>` instead of ``std::pow(x, y)``.

Printing different precisions
-----------------------------

:cpp-source:`util.H` provides several functions for printing a ``real_t``.

.. important::

   ``std::cout`` does not work with ``__float128`` directly.
   We provide a :cpp-source:`println() <util.H:println()>` function for printing.

.. important::

   In Boost 256-bit builds and in ``__float128`` builds with Clang or on
   AArch64, the printing helpers cast ``real_t`` arguments to ``long double``.
   This can reduce the precision and range of the output to those of the
   platform's ``long double``.

The main interfaces are:

* :cpp-source:`util::println() <util.H:println()>` : this uses ``std::println`` and takes a format
  string in the style of ``std::format``.

* :cpp-source:`util::format() <util.H:format()>` : this returns a ``std::string`` given a format string
  in the style of ``std::format``.

A few interfaces add ANSI color codes to the output:

* :cpp-source:`util::green_println() <util.H:green_println()>` : color the text green

* :cpp-source:`util::red_println() <util.H:red_println()>` : color the text red

* :cpp-source:`util::threshold_println() <util.H:threshold_println()>` : this takes a
  value, ``val``, and colors the output red if ``abs(val) > 1.e-10``.

