``ElectronPositronEOS`` Class
=============================

The :cpp-source:`ElectronPositronEOS` class orchestrates the root
finding on the constraint for $\eta$, construction of the Fermi
integrals, and evaluation of the thermodynamic quantities and their
derivatives.

Within the class, the member function :cpp-source:`pe_state
<electron_positron.H:pe_state()>` is the interface for evaluating all
the EOS quantities at a particular thermodynamic state ($\rho$, $T$,
and $Y_e$).  It returns a :cpp-source:`EOSState` object.

.. note::

   `ElectronPositronEOS` is templated on the derivative-level desired
   in the output.  This can be ``0``, ``1``, ``2``, or ``3`` (for no
   derivatives, first-derivatives only, up to second-derivatives, or
   up to third-derivatives)

Equation of state flowchart
---------------------------

The computation of the thermodynamic properties proceeds as follows:

* Solve for $\eta$ from the constraint:

  $$\rho Y_e N_A - [n^-(\eta) - n^+(\eta)] = 0$$

  This is managed by :cpp-source:`get_eta <electron_positron.H:get_eta()>`
  using `Brent's method <https://en.wikipedia.org/wiki/Brent%27s_method>`_
  (implemented in :cpp-source:`brent.H`).  

  Brent's method needs a bracket
  containing the root---we precompute $\eta$ on a grid of $(T, \rho Y_e)$
  using the code in ``generate_etas/``.  The resulting tabulation is stored in
  :cpp-source:`degeneracy_parameter_bounds.H`.


* Evaluate the Fermi integrals for $k = 1/2$, $3/2$, and $5/2$, including the
  necessary derivatives, using :cpp-source:`FermiIntegral`.

* Compute the number density, $n$, pressure, $P$, and energy / volume,
  $E$, for both electrons and positrons using our
  :ref:`sec:generic_form`.

  .. note::

     $E^+$ will be corrected with the rest mass and convert to specific
     internal energy, $e$, later.

* Compute the derivatives of $n^-$ and $n^+$ with respect to $\eta$ and $\beta$
  using the expressions given in :ref:`sec:thermo_derivs`.  
  This is done by :cpp-source:`get_func_eta_beta_derivs <electron_positron.H:get_func_eta_beta_derivs()>` and returns
  a pair of :cpp-source:`EtaBetaDerivs` objects (one for electrons and one for positrons).  

  This contains (depending on the derivative level):

  * $\frac{\partial n^-}{\partial \eta}$,
    $\frac{\partial n^-}{\partial \beta}$
  * $\frac{\partial^2 n^-}{\partial \eta^2}$,
    $\frac{\partial^2 n^-}{\partial \eta \beta}$,
    $\frac{\partial^2 n^-}{\partial \beta^2}$
  * $\frac{\partial^3 n^-}{\partial \eta^3}$,
    $\frac{\partial^3 n^-}{\partial \eta^2 \beta}$,
    $\frac{\partial^3 n^-}{\partial \eta \beta^2}$,
    $\frac{\partial^3 n^-}{\partial \beta^3}$

  (for electrons, and similarly for positrons).

* Compute the derivatives of $\eta$ with respect to $\rho$ and $T$
  using the expressions in :ref:`sec:eta_beta_derivs`.  This is 
  done by :cpp-source:`get_eta_thermo_derivs <electron_positron.H:get_eta_thermo_derivs()>` and returns a :cpp-source:`RhoTDerivs` object.

  This provides
  
