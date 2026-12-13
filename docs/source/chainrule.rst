Derivatives and the Chain Rule
==============================

Generic form
------------

Number density, pressure, and internal energy can be written generically as:

.. math::

   q^- &= A \beta^{p/2}\left [ F_{k}(\eta, \beta) + c \beta F_{k+1}(\eta, \beta) \right ] \\
   q^+ &= A \beta^{p/2} \left [ F_{k}\left (-\eta-\frac{2}{\beta}, \beta\right ) + c \beta F_{k+1}\left (-\eta-\frac{2}{\beta}, \beta \right)  \right ]

where $A$ and $c$ are constants, $p$ is a positive integer.

.. note::

   We still need to add the rest mass energy correction to the positron
   energy.

We can use this form to compute the first-, second-, and
third-derivatives of all three thermodynamic quantities with a single
generic form.

In the section below we show how this methodology works for the
first-derivatives.  The derivation of the terms for higher-order
derivatives is presented in the Jupyter / Sympy notebook :doc:`derivations/degenerate_derivatives`.


Chain rule
----------

Ultimately, we want the derivatives with respect to density and temperature.
Given the form above, this means that we need to know the derivatives
of $\eta$ and $\beta$ with respect to both density and temperature.


.. note::

   These are implemented in ``chain_rule`` in
   ``electron_positron.H``.


Implementation of chain rule
^^^^^^^^^^^^^^^^^^^^^^^^^^^^
For a function $f$, we can compute the derivatives with respect
to $\rho$ and $T$ through the intermediate $\eta$ and $\beta$
dependence, by thinking of $f$ as:

$$f(\eta(\rho, T), \beta(T))$$

(where we note that $\beta$ is independent of $\rho$).

The first derivatives are 



Derivatives of $\eta$ and $\beta$ with respect to $\rho$, $T$
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Since

$$\beta = \frac{kT}{m_e c^2}$$

we have

.. math::

   \frac{\partial \beta}{\partial T} &= \frac{k}{m_e c^2} \\
   \frac{\partial \beta}{\partial \rho} &= 0

with no higher derivatives.

To compute the derivatives of $\eta$, we start with the charge balance:

$$\rho N_A Y_e  = n^-(\eta,\beta) - n^+(\eta, \beta)$$


.. note::

   These are implemented in ``get_eta_thermo_derivs`` in
   ``electron_positron.H``.

Derivatives of $q^\pm$ with respect to $\eta$ and $\beta$
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^





.. note::

   These are implemented in ``get_func_eta_beta_derivs`` in
   ``electron_positron.H``.
