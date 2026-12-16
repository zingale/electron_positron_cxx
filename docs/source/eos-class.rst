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
