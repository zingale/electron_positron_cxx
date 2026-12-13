Overview of the EOS
===================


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

$$\eta = (\mu - m_e c^2)/k_BT$$

we can write this as:

$$n(p) = \frac{2}{h^3} \frac{1}{e^{(\mathcal{E}(p)/k_BT - \eta)} +1}$$


Electron number density
^^^^^^^^^^^^^^^^^^^^^^^

To get the number density of electrons, we would integrate over
momentum-space (in spherical coordinates), giving:

$$n_e = \frac{8\pi}{h^3} \int_0^\infty \frac{p^2}{e^{(\mathcal{E}(p)/k_BT - \eta)} + 1} dp$$

and we can express the relation between energy and momentum (using a
relativistic expression) as:

$$\mathcal{E}(p) = m_e c^2 \left [ \left (1 + \left(\frac{p}{m_e c}\right )^2 \right )^{1/2} - 1 \right ]$$

Traditionally, we do the integral in terms of dimensionless energy, $x \equiv \mathcal{E}/k_BT$, which requires us to express $p$ in terms of $\mathcal{E}$ as:

$$p = \frac{1}{c} \left [\mathcal{E}^{1/2} (\mathcal{E} + 2 m_e c^2)^{1/2}\right ]$$

Defining

$$\beta = \frac{k_B T}{m_e c^2}$$

and working through the change in variables, we have

.. math:: 

   n_e = \frac{8 \sqrt{2} \pi}{h^3} m_e^3 c^3 \beta^{3/2}
      \left [ \underbrace{\int_0^\infty \frac{x^{1/2} \left(1 + \beta x/2 \right )^{1/2}}{e^{x-\eta} + 1} dx}_{F_{1/2}(\eta, \beta)} +
              \beta \underbrace{\int_0^\infty \frac{x^{3/2} \left(1 + \beta x/2 \right )^{1/2}}{e^{x-\eta} + 1} dx}_{F_{3/2}(\eta, \beta)}
      \right ]

where the $F_k(\eta, \beta)$ are called the Fermi-Dirac integrals.
You can see this form, for example, in :cite:t:`timmes:1999`
(although note that the $\beta$ factor in front of $F_{3/2}$ is
missing there).


Positrons
---------



Constraint
----------

To find the thermodynamic properties of an electron-positron gas, we first find
the degeneracy parameter by requiring that the number density of
electrons satisfy a charge neutrality constraint:

$$\rho N_A Y_e  = n^- - n^+$$

where $N_A$ is Avogadro's number and
$Y_e$ is the electron fraction, and $n^-$ and $n^+$ are the number
densities of electrons and positrons


Other thermodynamic quantities
------------------------------



Generic form
-------------

Number density, pressure, and internal energy can be written generically as:

.. math::

   q^- &= A \beta^{p/2}\left [ F_{k}(\eta, \beta) + c \beta F_{k+1}(\eta, \beta) \right ] \\
   q^+ &= A \beta^{p/2} \left [ F_{k}\left (-\eta-\frac{2}{\beta}, \beta\right ) + c \beta F_{k+1}\left (-\eta-\frac{2}{\beta}, \beta \right)  \right ]

where $A$ and $c$ are constants, $p$ is a positive integer.

