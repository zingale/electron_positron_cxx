Precision and Quadrature
========================

Floating-point precision
------------------------

A ``real_t`` type is defined in ``real_type.H`` and is used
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
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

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
^^^^^^^^^^^^^^^^^^^^^^

The ``real_type.H`` provides several tools for initializing ``real_t`` constants
with the correct precision:

* ``str_to_real_t()`` : This takes a ``const char*`` and converts it to a ``real_t``
  using the casting appropriate for the data type.

* ``_rt`` suffix : Writing a number like ``0.1_rt`` will initialize the literal
  with the full precision of the ``real_t``.

  For 128- and 256-bit types, it works by interpreting the literal as
  a character pack and then uses the ``str_to_real_t()`` function to
  return a constant.

.. important::

   Literals cannot be ``constexpr`` because of the way we support 128-bit and 256-bit
   precision.


Printing different precisions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``util.H`` provides several functions for printing a ``real_t``.

.. important::

   ``std::cout`` does not work with ``__float128`` directly.
   We provide a ``println()`` function for printing.

.. important::

   Boost 256-bit precision and ``_float128`` on Clang / ARM casts to
   ``long double`` for all types, which means that while computation
   can be done at higher precision, the outputted results may be
   reduced to 80-bit precision.

The main interfaces are:

* ``util::println()`` : this uses ``std::println`` and takes a format
  string in the style of ``std::format``.  The main job of this wrapper
  is to cast 256-bit real into a type that can work with ``std::println``

* ``util::format()`` : this returns a ``std::string`` given a format string
  in the style of ``std::format``.

A few interfaces add ANSI color codes to the output:

* ``util::green_println()`` : color the text green

* ``util::red_println()`` : color the text red

* ``util::threshold_println()`` : this takes a value, ``val``, and colors the output
  red if the ``abs(val) > 1.e-10_rt``.

