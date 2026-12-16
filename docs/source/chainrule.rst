Derivatives and the Chain Rule
==============================

.. _sec:generic_form:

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


.. tip::

   In the section below we show how this methodology works for the
   first-derivatives.  The derivation of the terms for higher-order
   derivatives is presented in the Jupyter / Sympy notebook :doc:`derivations/degenerate_derivatives`.

.. _sec:chain_rule:

Chain rule
----------

Ultimately, we want the derivatives with respect to density and temperature.
Given the form above, this means that we need to know the derivatives
of $\eta$ and $\beta$ with respect to both density and temperature.

For a function $f$, we can compute the derivatives with respect
to $\rho$ and $T$ through the intermediate $\eta$ and $\beta$
dependence, by thinking of $f$ as:

$$f(\eta(\rho, T), \beta(T))$$

(where we note that $\beta$ is independent of $\rho$).

The first derivatives are 

.. math::

   \boxed{
   \begin{aligned}
   \left . \frac{\partial f}{\partial \rho} \right |_T &= \left .\frac{\partial f}{\partial \eta} \right |_\beta
                                                          \left .\frac{\partial \eta}{\partial \rho} \right |_T \\
   \left . \frac{\partial f}{\partial T} \right |_\rho &= \left .\frac{\partial f}{\partial \eta} \right |_\beta
                                                          \left .\frac{\partial \eta}{\partial T} \right |_\rho +
                                                          \left .\frac{\partial f}{\partial \beta} \right |_\eta
                                                          \left .\frac{\partial \beta}{\partial T} \right |_\rho
   \end{aligned}
   }

.. note::

   These and the high-order derivatves implemented in
   :cpp-source:`chain_rule <electron_positron.H:chain_rule()>` in
   :cpp-source:`electron_positron.H`.

We use these for any of our thermodynamic quantities.  For example, for electron pressure, we'd have $f \rightarrow p^-$
and get:

.. math::

We will see how to compute :math:`\partial \eta/\partial \rho |_T`, :math:`\partial \eta/\partial T _\rho`, and :math:`\partial \beta /\partial T|_\rho`
in :ref:`sec:eta_beta_derivs`.

We will see how to compute :math:`\partial p^-/\partial \eta |_\beta` and :math:`\partial p^-/\partial \beta |_\eta` in :ref:`sec:thermo_derivs`.

.. _sec:eta_beta_derivs:

Derivatives of η and β with respect to ρ, T
-------------------------------------------

For the chain rule, we need $\partial \eta / \partial T$, $\partial \eta /\partial \rho$, and the higher-order derivatives.
We also need the derivative of $\beta$, which is trivial since it a constant multiplied by $T$:

$$\beta = \frac{kT}{m_e c^2}$$

giving:

.. math::

   \boxed{
   \begin{aligned}
   \frac{\partial \beta}{\partial T} &= \frac{k}{m_e c^2} \\
   \frac{\partial \beta}{\partial \rho} &= 0
   \end{aligned}
   }

with no higher derivatives.

To compute the derivatives of $\eta$, we start with the charge balance:

$$\rho N_A Y_e  = n^-(\eta,\beta) - n^+(\eta, \beta)$$

Differentiating with respect to $T$ gives:

.. math::

   \left . \frac{\partial n^-}{\partial \eta} \right |_\beta \left . \frac{\partial \eta}{\partial T} \right |_\rho
     + \left . \frac{\partial n^-}{\partial \beta} \right |_\eta \left . \frac{\partial \beta}{\partial T} \right |_\rho
     - \left . \frac{\partial n^+}{\partial \eta} \right |_\beta \left . \frac{\partial \eta}{\partial T} \right |_\rho
     - \left . \frac{\partial n^+}{\partial \beta} \right |_\eta \left . \frac{\partial \beta}{\partial T} \right |_\rho = 0

which can be solved as:

.. math::

   \boxed{
   \left . \frac{\partial \eta}{\partial T} \right |_\rho =
         \frac{\left ( - \left . \frac{\partial n^-}{\partial \beta} \right |_\eta +
                         \left . \frac{\partial n^+}{\partial \beta} \right |_\eta \right )
               \left . \frac{\partial \beta}{\partial T} \right |_\rho}
         { \left . \frac{\partial n^-}{\partial \eta} \right |_\beta
          -\left . \frac{\partial n^+}{\partial \eta} \right |_\beta}
    }

Instead differentiating with respect to $\rho$ gives:

.. math::

   \left . \frac{\partial n^-}{\partial \eta} \right |_\beta \left . \frac{\partial \eta}{\partial \rho} \right |_T
    - \left . \frac{\partial n^+}{\partial \eta} \right |_\beta \left . \frac{\partial \eta}{\partial \rho} \right |_T = N_A Y_e

which gives:

.. math::

   \boxed{
   \left . \frac{\partial \eta}{\partial \rho} \right |_T = \frac{N_A Y_e}
         { \left . \frac{\partial n^-}{\partial \eta} \right |_\beta
          -\left . \frac{\partial n^+}{\partial \eta} \right |_\beta}
   }

.. note::

   These and the higher-order derivatives are implemented in
   :cpp-source:`get_eta_thermo_derivs <electron_positron.H:get_eta_thermo_derivs()>` in :cpp-source:`electron_positron.H`.
   They require the derivatives of $n^-$ and $n^+$ with respect
   to $\eta$ and $\beta$, which are formed using
   :cpp-source:`get_func_eta_beta_derivs <electron_positron.H:get_func_eta_beta_derivs()>`
   described in the next section.

.. _sec:thermo_derivs:

Derivatives of q⁺/q⁻ with respect to η and β
--------------------------------------------

The final piece we need is the derivative of our $q^\pm$ with respect to $\eta$ and $\beta$.

First the electron quantities.  Differentiating $q^-$ with respect to $\eta$ gives:

.. math::

   \boxed{
   \left . \frac{\partial q^-}{\partial \eta} \right |_\beta = A \beta^{p/2}
        \left (\left . \frac{\partial F_k}{\partial \eta} \right |_\beta +
             c \beta \left . \frac{\partial F_{k+1}}{\partial \eta} \right |_\beta \right )
   }

and differentiating with respect to $\beta$ gives:

.. math::

   \boxed{
   \begin{aligned}
   \left . \frac{\partial q^-}{\partial \beta} \right |_\eta =\
      &A \frac{p}{2}\beta^{p/2-1} (F_k + c \beta F_{k+1}) + \\
      &A \beta^{p/2}  \left (\left . \frac{\partial F_k}{\partial \beta} \right |_\eta +
             c \beta \left . \frac{\partial F_{k+1}}{\partial \beta} \right |_\eta 
             + c F_{k+1} \right )
   \end{aligned}
   }


For the positrons, $q^+$ with respect to $\eta$ gives:

.. math::

   \boxed{
   \left . \frac{\partial q^+}{\partial \eta} \right |_\beta = -A \beta^{p/2}
        \left (\left . \frac{\partial \tilde{F}_k}{\partial \tilde{\eta}} \right |_\beta +
             c \beta \left . \frac{\partial \tilde{F}_{k+1}}{\partial \tilde{\eta}} \right |_\beta \right )
   }

where we use the notation $\tilde{F}_k$ to mean $F_k(\tilde{\eta}, \beta)$.
Differentiating with respect to $\beta$ gives:

.. math::

   \boxed{
   \begin{aligned}
   \left . \frac{\partial q^+}{\partial \beta} \right |_\eta = \frac{1}{2} A \beta^{-2}
        \Biggl \{ &\beta^{p/2+1} \left [ c(p+2) \beta \tilde{F}_{k+1} + p \tilde{F}_k \right ] + \\
                 &2 \beta^{p/2} \biggl [ \beta^2 \left ( \left . \frac{\partial \tilde{F}_k}{\partial \beta} \right |_{\tilde{\eta}}
                                      + c \beta \left . \frac{\partial \tilde{F}_{k+1}}{\partial \beta} \right |_{\tilde{\eta}} \right ) + 
                 2 \left ( \left . \frac{\partial \tilde{F}_k}{\partial \tilde{\eta}} \right |_\beta + c \beta \left . \frac{\partial \tilde{F}_{k+1}}{\partial \tilde{\eta}} \right |_\beta \right ) \biggr ] \Biggr \}
    \end{aligned}
    }


.. note::

   These and the higher-order derivatives 1are implemented in
   :cpp-source:`get_func_eta_beta_derivs <electron_positron.H:get_func_eta_beta_derivs()>` in :cpp-source:`electron_positron.H`.


