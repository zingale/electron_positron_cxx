# Residual Helmholtz table

Build and run this driver with GNU make.

    make -j4
    ./generate_residual_table

The defaults are 128-bit arithmetic, 400-point quadrature, and the grid
used by Microphysics's 128-bit Helmholtz table. The density coordinate
$d=\rho Y_e$ spans $10^{-10}$ to $10^{12}$ g/cm³ with 1101 nodes.
Temperature spans $10^3$ to $10^{11.4}$ K with 421 nodes. Both axes
are uniformly spaced in $\log_{10}$.

Supply the base-10 logarithms of the bounds and the point counts to use
a different grid. Each axis includes both endpoints.

    ./generate_residual_table --with-dpdr -10 12 5 3 11.4 4

The optional flag includes the directly calculated pressure-derivative
block for comparisons. Use the same ``PRECISION`` and ``QUAD_PTS`` make
variables as the original generator. Run ``make clean`` before
changing these build settings.

## File format

The file ``helm_residual_table_p<precision>_q<points>.dat`` begins with
a ``helmholtz_residual_v1`` format identifier and grid metadata.
Each block has a comment naming its columns.

- ``P0 P0_T P0_TT`` contains one row per temperature node, in increasing
  temperature order. These are the equilibrium pair pressure at zero
  net electron density and its first two temperature derivatives.
- ``G G_d G_T G_dd G_TT G_dT G_ddT G_dTT G_ddTT`` contains one
  row per density and temperature node. Density varies fastest.
- ``eta eta_d eta_T eta_dT`` and ``n n_d n_T n_dT`` contain the
  degeneracy parameter and the total electron-plus-positron number
  density with their bicubic interpolation data in the same grid order.
- ``P_d P_dd P_dT P_ddT`` is present when ``--with-dpdr`` was supplied.

The residual is $G=\Phi+P_0-\mu_0 d$, where $\Phi$ is the Helmholtz
free energy per volume and $\mu_0=-N_A m_e c^2$ in the generator's
rest-mass convention. The core calculation is in
``src/residual_helmholtz.H``. It uses the chemical potential and its
derivatives at finite density and the quadratic expansion from the
zero-density number susceptibility in the dilute pair regime.

The pressure and density slope follow from
$P=P_0+dG_d-G$ and $(\partial P/\partial\rho)_{T,Y_e}=Y_e dG_{dd}$.
The original Timmes-format generator is in ``generate_table/``.
The residual file format requires a residual-aware EOS reader.
