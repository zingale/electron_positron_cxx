Computing the Fermi Integrals
=============================

We want to compute

.. math::

   F_k(\eta, \beta) = \int_0^\infty
           \frac{x^k [1 + \beta x/2]^{1/2}}{e^{x-\eta} + 1} dx


We use the work of :cite:t:`gong:2001` to perform the quadrature.
This in turn uses the ideas from :cite:t:`aparicio:1998`.  The
basic idea is that the integration range is split into 4 regions.
In the first 3 regions, Gauss-Legendre quadrature is used.  In the
last region (which extends to infinity), Gauss-Laguerre quadrature
is used.  In the first interval, the integration is performed
in terms of dimensionless pressure instead of energy, following
the work of :cite:t:`cloutman:1989`.

.. important::

   :cite:t:`gong:2001` used 128-bit precision and 200 quadrature
   points per interval.  ``electron_positron_cxx`` can use higher
   precision (256-bit) and more quadrature points (up to 800 per
   interval) as needed.

Gong provides the expressions for the derivatives of $F_k(\eta,\beta)$
up to third-order in $\eta$ and $\beta$.  These analytic kernels are
integrated separately, instead of relying on differencing or autodiff
to ensure accurate computation of the derivatives.

The ``FermiIntegral`` class in ``fermi_integrals`` manages the computation
for a single value of $\eta$ and $\beta$.


Generating quadrature nodes and weights
---------------------------------------

The quadrature nodes and weights are computed with 100-digit precision
using Sympy, with the notebook ``tools/generate_quadrature_weights.ipynb``.

.. note::

   This can be very slow to run for large numbers of quadrature points.
