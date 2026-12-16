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
   in the output.  This can be ``1``, ``2``, or ``3`` (for
   first-derivatives only, up to second-derivatives, or up to
   third-derivatives)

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


* Evaluate the Fermi integrals for $k = 1/2$, $3/2$, and $5/2$,
  including the necessary derivatives, using
  :cpp-source:`FermiIntegral`.

  * For the electron versions, we use $\eta$ as found above.

  * For the positron evaluation, we use $\tilde{\eta} = - \eta - 2/\beta$.

* Compute the number density, $n$, pressure, $P$, and energy / volume,
  $E$, for both electrons and positrons using our
  :ref:`sec:generic_form`.

  For the positron energy, $E^+$, we add the rest mass correction
  here ($2 m_e c^2 n^+$).

  .. note::

     $E^\pm$ will be converted to specific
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

  This provides (depending on the derivative level):

  * $\frac{\partial \eta}{\partial \rho}$,
    $\frac{\partial \eta}{\partial T}$
  * $\frac{\partial^2 \eta}{\partial \rho^2}$,
    $\frac{\partial^2 \eta}{\partial \rho T}$,
    $\frac{\partial^2 \eta}{\partial T^2}$,
  * $\frac{\partial^3 \eta}{\partial \rho^3}$,
    $\frac{\partial^3 \eta}{\partial \rho^2 T}$,
    $\frac{\partial^3 \eta}{\partial \rho T^2}$,
    $\frac{\partial^3 \eta}{\partial T^3}$
  
* Store the derivatives of $\eta$ in the ``EOSState``

* Use the chain rule to compute the derivatives of all the
  thermodynamic quantities and store them in ``EOSState``.
  This follows the procedure in :ref:`sec:chain_rule`.

  .. note::

     For number density, we compute the positron derivatives this way,
     but we compute the electron number density derivatives via
     the charge neutrality constraint:

     $$n^- = \rho Y_e N_A + n^+$$

     This has better numerical properties that prevent large electron
     term cancellations / roundoff when positrons are scarce.

  We also add the rest mass correction $2 m_e c^2 n^+$ to the positron
  energy here.  Since we are dealing with derivatives, this means that
  the appropriate derivatives of $n^+$ are used. 

* Correct the energy to be specific energy, $e = E / \rho$,  The
  derivatives also need to be corrected by differentiating the $1/\rho$
  dependence.

* Compute the specific entropy, following :cite:t:`CoxGiuli` Eq. 24.368d:

  $$
  s^- &= \frac{h^-}{T} - \frac{n^- k \eta}{\rho} \\
  s^+ &= \frac{h^+}{T} - \frac{n^+ k \eta^+}{\rho} \\
  $$

  where $h$ is specific enthalpy ($h = e + P/\rho$).
  Since $\eta^+ = -\eta$, we get:

  $$s = \frac{h}{T} - \frac{\eta k (n^- - n^+)}{\rho}$$

  This is differentiated directly to compute the entropy
  derivatives.

* Compute the total thermodynamic quantities (sum of electron
  and positron contributions).

  .. note::

     As before, for number density, we use the charge neutrality
     constraint to minimize roundoff in the derivatives:

     $$n = n^- + n^+ = \rho Ye N_A + 2 n^+$$

