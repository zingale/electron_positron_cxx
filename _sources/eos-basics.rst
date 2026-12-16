Electron-Positron Thermodynamics
================================

Fermi-Dirac distribution
------------------------

Degenerate matter follows `Fermi-Dirac
statistics <https://en.wikipedia.org/wiki/Fermi%E2%80%93Dirac_statistics>`_,
with the distribution function taking the form:

$$n(p) = \frac{g}{h^3} \frac{1}{e^{(\mathcal{E}(p) + m_e c^2 -
\mu)/k_BT} + 1}$$

where $\mathcal{E}(p)$ is the kinetic energy of a single particle,
$m_e c^2$ is the rest mass (assuming electrons, $m_e$, here), $\mu$ is
the chemical potential, and $g$ is the degeneracy of states ($g = 2$
for electrons).

Defining the degeneracy parameter:

$$\eta = \frac{\mu - m_e c^2}{k_BT}$$

we can write this as:

$$n(p) = \frac{2}{h^3} \frac{1}{e^{(\mathcal{E}(p)/k_BT - \eta)} +1}$$


Electron number density
^^^^^^^^^^^^^^^^^^^^^^^

To get the number density of electrons, we would integrate over
momentum-space (in spherical coordinates), giving:

$$n^- = \frac{8\pi}{h^3} \int_0^\infty \frac{p^2}{e^{(\mathcal{E}(p)/k_BT - \eta)} + 1} dp$$

.. note::

   Here we converted from Cartesian momentum coordinates to spherical,
   taking $d^3p \rightarrow 4\pi p^2 dp$

We can express the relation between energy and momentum (using a
relativistic expression) as:

$$\mathcal{E}(p) = m_e c^2 \left [ \left (1 + \left(\frac{p}{m_e c}\right )^2 \right )^{1/2} - 1 \right ]$$

Traditionally, we do the integral in terms of dimensionless energy, $x \equiv \mathcal{E}/k_BT$, which requires us to express $p$ in terms of $\mathcal{E}$ as:

$$p = \frac{1}{c} \left [\mathcal{E}^{1/2} (\mathcal{E} + 2 m_e c^2)^{1/2}\right ]$$

Defining

$$\beta = \frac{k_B T}{m_e c^2}$$

and working through the change in variables, we have

.. math:: 

   n^- = \frac{8 \sqrt{2} \pi}{h^3} m_e^3 c^3 \beta^{3/2}
      \left [ \underbrace{\int_0^\infty \frac{x^{1/2} \left(1 + \beta x/2 \right )^{1/2}}{e^{x-\eta} + 1} dx}_{F_{1/2}(\eta, \beta)} +
              \beta \underbrace{\int_0^\infty \frac{x^{3/2} \left(1 + \beta x/2 \right )^{1/2}}{e^{x-\eta} + 1} dx}_{F_{3/2}(\eta, \beta)}
      \right ]

where the $F_k(\eta, \beta)$ are called the Fermi-Dirac integrals:

.. math::

   \boxed{
   F_k(\eta, \beta) = \int_0^\infty
           \frac{x^k [1 + \beta x/2]^{1/2}}{e^{x-\eta} + 1} dx \label{eq:fd}
   }

You can see this form, for example, in :cite:t:`CoxGiuli` and :cite:t:`timmes:1999`
(although note that the $\beta$ factor in front of $F_{3/2}$ is
missing in the latter reference).

.. note::

   These integrals are computed in ``fermi_integrals.H``.


Positrons
---------

At high temperatures, when

$$kT \sim 2 m_e c^2$$

we can create electron-positron pairs via:

$$e^- + e^+ \leftrightarrow \gamma$$

These will be in addition to the free electrons corresponding to the mass density
of the thermodynamic state.  If we consider electron-positron pairs in thermodynamic equilibrium, then we can regard
positrons as having an "ionization potential" or binding energy of $2 m_e c^2$ compared to electrons (see :cite:t:`CoxGiuli`, section 24.9),
and we can express the number density of positrons as:

$$n^+ = \frac{8\pi}{h^3} \int_0^\infty \frac{p^2}{e^{(\mathcal{E}(p)/k_BT - \eta^+ + 2m_e c^2)} + 1} dp$$

Since the photon chemical potential is zero, chemical equilibrium requires:

$$\eta^+ = - \eta$$

If we define an effective $\tilde{\eta}$,

$$\tilde{\eta} = -\eta - \frac{2}{\beta}$$

(since $2/\beta = 2m_e c^2 / (k_b T)$).
Then this looks like $n^-$ above, and we can write the positron number density in terms of the Fermi integrals as:

.. math:: 

   n^+ = \frac{8 \sqrt{2} \pi}{h^3} m_e^3 c^3 \beta^{3/2}
      \left [ F_{1/2}(\tilde{\eta}, \beta) + \beta F_{3/2}(\tilde{\eta}, \beta) \right ]


Other thermodynamic quantities
------------------------------

The pressure is obtained from the distribution function as

.. math::

   P = \frac{1}{3} \int p v(p) n(p) d^3 p

We get the velocity via:

.. math::

   v = \frac{\partial \mathcal{E}}{\partial p} = \frac{p}{m} \left [ 1 + \left ( \frac{p}{mc} \right )^2 \right ]^{-1/2}

This gives:

.. math::

   \boxed{
   \begin{aligned}
   P^- &= \frac{16 \sqrt{2} \pi}{h^3} m_e^4 c^5 \beta^{5/2}
      \left [ F_{3/2}(\eta, \beta) + \frac{\beta}{2} F_{5/2}(\eta, \beta) \right ] \\
   P^+ &= \frac{16 \sqrt{2} \pi}{h^3} m_e^4 c^5 \beta^{5/2}
      \left [ F_{3/2}(\tilde{\eta}, \beta) + \frac{\beta}{2} F_{5/2}(\tilde{\eta}, \beta) \right ] \\
   \end{aligned}
   }


We work with specific internal energy, $e$, which we compute via the energy density integral:

.. math::

   \rho e = \int \mathcal{E}(p) n(p) d^3p

This gives:

.. math::

   \boxed{
   \begin{aligned}
   \rho e^- &= \frac{8 \sqrt{2} \pi}{h^3} m_e^4 c^5 \beta^{5/2}
      \left [ F_{3/2}(\eta, \beta) + \beta F_{5/2}(\eta, \beta) \right ] \\
   \rho e^+ &= \frac{8 \sqrt{2} \pi}{h^3} m_e^4 c^5 \beta^{5/2}
      \left [ F_{3/2}(\tilde{\eta}, \beta) + \beta F_{5/2}(\tilde{\eta}, \beta) \right ] + 2 m_e c^2 n^+
   \end{aligned}
   }

where we see that the positron internal energy has an additional $2
m_e c^2$ per particle, representing the choice that the free electron
kinetic energy was chosen to be zero (see :cite:t:`CoxGiuli`).

Constraint
----------

To find the thermodynamic properties of an electron-positron gas, we first find
the degeneracy parameter by requiring that the number density of
electrons satisfy a charge neutrality constraint:

$$\rho N_A Y_e  = n^- - n^+$$

where $N_A$ is Avogadro's number and
$Y_e$ is the electron fraction, and $n^-$ and $n^+$ are the number
densities of electrons and positrons

