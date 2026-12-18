## MAST Data Products

| Parameter | LaTeX | Description | Units | Validity Range | Origin |
|---|---|---|---|---|---|
| a_minor | $a$ | Minor radius of the plasma boundary (defined as (Rmax-Rmin) / 2 of the boundary) | m | - | EFIT |
| beta_n | $\beta_N$ | Toroidal beta, defined as the volume-averaged total perpendicular | dimensionless | - | EFIT |
| beta_p | $\beta_p$ | Beta poloidal (EFIT) | dimensionless | - | EFIT |
| beta_t | $\beta_T$ | Beta toroidal (EFIT) | dimensionless | - | EFIT |
| bphi_rmag | $B_\phi(R_{\mathrm{mag}})$ | Bphi at rmag | T | - | EFIT |
| bvac_rmag | $B_{\mathrm{vac}}(R_{\mathrm{mag}})$ | Bvac at rmag | T | - | EFIT |
| d_alpha | $D_\alpha$ | D-alpha camera signal | V | - | Visible spectroscopy |
| dip_dt | $dI_p/dt$ | Time derivative of the Actual plasma current | A/s | - | Magnetics |
| dipprog_dt | $dI_{p,\mathrm{prog}}/dt$ | Time derivative of the programmed plasma current | A/s | - | Plasma control system (PCS) |
| dn_dt | $d\bar{n}_e/dt$ | Time derivative of the measured line-averaged electron density | m^-3*s^-1 | - | Interferometer |
| gas_inboard_total | $N_{\mathrm{gas,inboard}}$ | Gas injected by the inboard valves | cps | - | Gas injection system |
| gas_outboard_total | $N_{\mathrm{gas,outboard}}$ | Gas injected by the outboard valves | cps | - | Gas injection system |
| gas_total_injected | $N_{\mathrm{gas,total}}$ | Total cumulative injected gas | counts | - | Gas injection system |
| greenwald_fraction | $f_{\mathrm{GW}}$ | Greenwald fraction | dimensionless | - | EFIT, Interferometer, Magnetics |
| ip | $I_p$ | Actual plasma current | A | - | Magnetics |
| ip_prog | $I_{p,\mathrm{prog}}$ | Programmed plasma current | A | - | Plasma control system (PCS) |
| kappa | $\kappa$ | Elongation at plasma boundary (EFIT) | dimensionless | - | EFIT |
| li | $\ell_i$ | Internal inductance (EFIT) | dimensionless | - | EFIT |
| n_e | $\bar{n}_e$ | Measured line-averaged electron density | m^-3 | - | Interferometer |
| ne_core | $n_{e,\mathrm{core}}$ | Core electron density measurement | m^-3 | - | Thomson scattering |
| ne_peaking | $n_{e,\mathrm{core}}/\langle n_e \rangle$ | Peaking factor of the electron density profile measured by the Thomson scattering diagnostic | dimensionless | - | EFIT, Thomson scattering |
| p_nbi | $P_{\mathrm{NBI}}$ | NBI heating power | W | - | Neutral beam injection (NBI) system |
| p_oh | $P_{\mathrm{OH}}$ | Total Ohmic heating power | W | - | EFIT, Magnetics |
| p_rad | $P_{\mathrm{rad}}$ | Radiated power measured by the 2pi diode | W | - | Bolometer |
| prad_peaking | $P_{\mathrm{rad,core}}/\langle P_{\mathrm{rad}} \rangle$ | Peaking factor of the radiated power | dimensionless | - | Bolometer, EFIT |
| pressure_peaking | $p_{\mathrm{core}}/\langle p \rangle$ | Peaking factor of the electron pressure profile measured by the Thomson scattering diagnostic | dimensionless | - | EFIT, Thomson scattering |
| q95 | $q_{95}$ | q at 95% flux surface (EFIT) | dimensionless | - | EFIT |
| rmagx | $R_{\mathrm{mag}}$ | Major radius of the magnetic axis | m | - | EFIT |
| rmagz | $Z_{\mathrm{mag}}$ | Height of the magnetic axis | m | - | EFIT |
| sxr | $\mathrm{SXR}$ | Core soft X-ray measurement | V | - | Soft X-ray cameras |
| sxr_core | $\mathrm{SXR}_{\mathrm{core}}$ | Core soft X-ray measurement | V | - | Soft X-ray cameras |
| sxr_edge | $\mathrm{SXR}_{\mathrm{edge}}$ | Edge soft X-ray measurement | V | - | Soft X-ray cameras |
| te_core | $T_{e,\mathrm{core}}$ | Core electron temperature measurement | eV | - | Thomson scattering |
| te_peaking | $T_{e,\mathrm{core}}/\langle T_e \rangle$ | Peaking factor of the electron temperature profile measured by the Thomson scattering diagnostic | dimensionless | - | EFIT, Thomson scattering |
| te_width | $T_{e,\mathrm{width}}$ | Half-width at half-maximum of the Gaussian fit to the electron temperature profile | m | - | Thomson scattering |
| tribot | $\delta_{\mathrm{lower}}$ | Bottom triangularity (EFIT) | dimensionless | - | EFIT |
| tritop | $\delta_{\mathrm{upper}}$ | Top triangularity (EFIT) | dimensionless | - | EFIT |
| v_loop_dynamic | $V_{\mathrm{loop,dyn}}$ | Dynamic LCFS loop voltage from EFIT. Defined as V_loop(t) = loop int(B_p * V_point(t)) / loop int(B_p)(t) where V_point = -2 * pi * d(PSI at each point) / dt | V | - | EFIT |
| v_loop_static | $V_{\mathrm{loop,static}}$ | Static LCFS loop voltage from EFIT. Defined as V_loop = -2 * pi * d(psi at LCFS) / dt | V | - | EFIT |
| v_z | $v_z$ | Vertical velocity of the plasma current centroid | m/s | - | Magnetics, Plasma control system (PCS) |
| volume | $V_p$ | Volume of the plasma | m^3 | - | EFIT |
| wmhd | $W_{\mathrm{MHD}}$ | Total plasma energy (EFIT) | J | - | EFIT |
| z_error | $z_{\mathrm{err}}$ | Difference between the measured and programmed vertical position of the plasma current centroid | m | - | Magnetics, Plasma control system (PCS) |
| z_prog | $z_{\mathrm{prog}}$ | Programmed vertical position of the plasma current centroid | m | - | Plasma control system (PCS) |
| z_times_v_z | $z_{\mathrm{cur}} v_z$ | Product of the vertical position and vertical velocity of the plasma current centroid | m^2/s | - | Magnetics, Plasma control system (PCS) |
| zcur | $z_{\mathrm{cur}}$ | Measured vertical position of the plasma current centroid | m | - | Magnetics, Plasma control system (PCS) |
