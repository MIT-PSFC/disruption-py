## DIII-D Data Products

| Parameter | LaTeX | Description | Units | Validity Range | Origin |
|---|---|---|---|---|---|
| aminor | $a$ | Minor radius (EFIT) | m | - | EFIT |
| beta_n | $\beta_N$ | Normalized plasma beta computed from EFIT | dimensionless | [0, 2] | EFIT |
| beta_p | $\beta_p$ | Beta poloidal (EFIT) | dimensionless | [0, 1.5] | EFIT |
| beta_p_rt | $\beta_{p,\mathrm{RT}}$ | Beta poloidal from real-time EFIT calculation | dimensionless | [0, 1.5] | Real-time EFIT |
| btor | $B_T$ | Toroidal magnetic field strength | T | [-2.5, 2.5] | Magnetics |
| chisq | $\chi^2$ | Magnetic chi^2 (EFIT) | dimensionless | [0.1, 70] | EFIT |
| chisq_rt | $\chi^2_{\mathrm{RT}}$ | Magnetic chi^2 from real-time EFIT calculation | dimensionless | [0.1, 70] | Real-time EFIT |
| current_quench_time | $t_{\mathrm{CQ}}$ | Time of the current quench event. NaN for non-disruptive discharges | s | - | Magnetics |
| dbetap_dt | $d\beta_p/dt$ | Time derivative of the poloidal beta (EFIT) | s^-1 | - | EFIT |
| dbetap_dt_rt | $d\beta_{p,\mathrm{RT}}/dt$ | Time derivative of the poloidal beta from real-time EFIT calculation | s^-1 | - | Real-time EFIT |
| delta | $\delta$ | Triangularity at plasma boundary (EFIT) | dimensionless | - | EFIT |
| dip_dt | $dI_p/dt$ | Time derivative of the actual plasma current | A/s | - | Magnetics |
| dip_dt_rt | $dI_{p,\mathrm{RT}}/dt$ | Time derivative of the real-time actual plasma current | A/s | - | Plasma control system (PCS) |
| dipprog_dt | $dI_{p,\mathrm{prog}}/dt$ | Time derivative of the programmed plasma current | A/s | [-5e6, 5e6] | Plasma control system (PCS) |
| dipprog_dt_rt | $dI_{p,\mathrm{prog,RT}}/dt$ | Time derivative of the real-time programmed plasma current | A/s | [-5e6, 5e6] | Plasma control system (PCS) |
| dli_dt | $d\ell_i/dt$ | Time derivative of the internal inductance (EFIT) | s^-1 | - | EFIT |
| dn_dt | $d\bar{n}_e/dt$ | Time derivative of the measured line-averaged electron density | m^-3*s^-1 | - | CO2 interferometer |
| dn_dt_rt | $d\bar{n}_{e,\mathrm{RT}}/dt$ | Time derivative of the measured line-averaged electron density available to PCS in real-time | m^-3*s^-1 | - | Plasma control system (PCS) |
| dwmhd_dt | $dW_{\mathrm{MHD}}/dt$ | Time derivative of the total plasma energy (EFIT) | J/s | - | EFIT |
| greenwald_fraction | $f_{\mathrm{GW}}$ | Greenwald fraction | dimensionless | [0, 1.5] | CO2 interferometer, EFIT, Magnetics |
| greenwald_fraction_rt | $f_{\mathrm{GW,RT}}$ | Greenwald fraction calculated from real-time density | dimensionless | [0, 1.5] | Plasma control system (PCS), Real-time EFIT |
| h98 | $H_{98(y,2)}$ | H98 energy confinement time enhancement factor over the IPB98(y,2) scaling | dimensionless | [0.05, 1.75] | Transport analysis |
| h_alpha | $H_\alpha$ | H-alpha line emission intensity | W/(m^2*sr) | [0, 161.921] | Filterscopes |
| ip | $I_p$ | Measured plasma current (Rogowski coil) | A | - | Magnetics |
| ip_error | $I_{p,\mathrm{err}}$ | Difference between the measured and programmed plasma current | A | - | Magnetics, Plasma control system (PCS) |
| ip_error_rt | $I_{p,\mathrm{err,RT}}$ | Difference between the real-time measured and programmed plasma current | A | - | Plasma control system (PCS) |
| ip_prog | $I_{p,\mathrm{prog}}$ | Programmed plasma current | A | - | Plasma control system (PCS) |
| ip_prog_rt | $I_{p,\mathrm{prog,RT}}$ | Real-time programmed plasma current | A | - | Plasma control system (PCS) |
| ip_rt | $I_{p,\mathrm{RT}}$ | Real-time measured plasma current (Rogowski coil) | A | - | Plasma control system (PCS) |
| kappa | $\kappa$ | Elongation at plasma boundary (EFIT) | dimensionless | [0.8, 2] | EFIT |
| kappa_area | $\kappa_{\mathrm{area}}$ | Elongation calculated using the plasma area and minor radius from EFIT | dimensionless | [0.8, 2] | EFIT |
| li | $\ell_i$ | Normalized internal inductance, li(3) (EFIT) | dimensionless | [0.2, 4.5] | EFIT |
| li_rt | $\ell_{i,\mathrm{RT}}$ | Normalized internal inductance, li(3) from real-time EFIT calculation | dimensionless | [0.2, 4.5] | Real-time EFIT |
| lower_gap | $\mathrm{gap}_{\mathrm{lower}}$ | Bottom gap between x-point and wall (EFIT) | m | [0.025, 0.25] | EFIT |
| n1rms | $\delta B_{n=1,\mathrm{RMS}}$ | RMS amplitude of the n=1 magnetic field perturbation | T | [0, 0.02] | Magnetics |
| n1rms_normalized | $\delta B_{n=1,\mathrm{RMS}}/B_T$ | RMS of the n=1 mode normalized to the toroidal magnetic field strength | dimensionless | - | Magnetics |
| n_e | $\bar{n}_e$ | Measured line-averaged electron density | m^-3 | [2e19, 7e20] | CO2 interferometer |
| n_e_rt | $\bar{n}_{e,\mathrm{RT}}$ | Real-time measured line-averaged electron density available to PCS | m^-3 | [2e19, 7e20] | Plasma control system (PCS) |
| n_equal_1_mode | $\delta B_{n=1}$ | Amplitude of the n=1 mode | T | [0, 0.02] | Magnetics |
| n_equal_1_normalized | $\delta B_{n=1}/B_T$ | Amplitude of the n=1 mode normalized to the toroidal magnetic field | dimensionless | - | Magnetics |
| ne_peaking_cva_rt | $n_{e,\mathrm{core}}/\langle n_e \rangle_{\mathrm{RT}}$ | Peaking factor of the electron density profile, core vs all channels | dimensionless | - | EFIT, Thomson scattering |
| p_ech | $P_{\mathrm{ECH}}$ | Total electron cyclotron resonant heating power | W | [0, inf] | Electron cyclotron heating (ECH) system |
| p_nbi | $P_{\mathrm{NBI}}$ | Total neutral beam injection heating power | W | [0, inf] | Neutral beam injection (NBI) system |
| p_ohm | $P_{\mathrm{OH}}$ | Total Ohmic heating power | W | [0, 5e6] | EFIT, Magnetics |
| p_rad | $P_{\mathrm{rad}}$ | Total radiated power measured by 2pi foil bolometer | W | [0, inf] | Bolometer |
| power_supply_railed | $P_{\mathrm{railed}}$ | Power supply railed signal indicator for PCS feedback control of Ip | dimensionless | [0, 1] | Plasma control system (PCS) |
| prad_peaking_cva_rt | $P_{\mathrm{rad,core}}/\langle P_{\mathrm{rad}} \rangle_{\mathrm{RT}}$ | Peaking factor for the radiated power, core vs all-but-divertor channels | dimensionless | - | Bolometer, EFIT, Plasma control system (PCS) |
| prad_peaking_xdiv_rt | $P_{\mathrm{rad,div}}/\langle P_{\mathrm{rad}} \rangle_{\mathrm{RT}}$ | Peaking factor for the radiated power, divertor vs all-but-core channels | dimensionless | - | Bolometer, EFIT, Plasma control system (PCS) |
| q0 | $q_0$ | Safety factor at magnetic axis (EFIT) | dimensionless | [0, 2] | EFIT |
| q95 | $q_{95}$ | Safety factor at 95% flux surface (EFIT) | dimensionless | [0, inf] | EFIT |
| q95_rt | $q_{95,\mathrm{RT}}$ | Safety factor at 95% flux surface from real-time EFIT calculation | dimensionless | [0, inf] | Real-time EFIT |
| qstar | $q_*$ | Equivalent (kink) safety factor (EFIT) | dimensionless | [0, inf] | EFIT |
| radiated_fraction | $f_{\mathrm{rad}}$ | Total radiated power fraction | dimensionless | [0, 15] | Bolometer, ECH system, EFIT, Magnetics, NBI system |
| squareness | $\zeta$ | Average of lower-outer and upper-outer squareness, T. Luce PPCF 55 (2013) 095009 | dimensionless | - | EFIT |
| te_peaking_cva_rt | $T_{e,\mathrm{core}}/\langle T_e \rangle_{\mathrm{RT}}$ | Peaking factor of the electron temperature profile, core vs all channels | dimensionless | [0, inf] | EFIT, Thomson scattering |
| terror | $\Delta_\psi$ | Equilibrium convergence error (EFIT) | dimensionless | [0, 0.01] | EFIT |
| upper_gap | $\mathrm{gap}_{\mathrm{upper}}$ | Top gap between x-point and wall (EFIT) | m | [0, inf] | EFIT |
| v_loop | $V_{\mathrm{loop}}$ | Measured loop voltage | V | [-7, 7] | Magnetics |
| wmhd | $W_{\mathrm{MHD}}$ | Total plasma energy (EFIT) | J | [5000, 300000] | EFIT |
| wmhd_rt | $W_{\mathrm{MHD,RT}}$ | Total plasma energy from real-time EFIT calculation | J | [5000, 300000] | Real-time EFIT |
| z_eff | $Z_{\mathrm{eff}}$ | Effective charge | dimensionless | - | Visible bremsstrahlung |
| zcur | $z_{\mathrm{cur}}$ | Measured vertical position of the plasma current centroid | m | [-0.5, 0.5] | Plasma control system (PCS) |
| zcur_normalized | $z_{\mathrm{cur}}/a$ | Measured vertical position of the plasma current centroid normalized to plasma minor radius | dimensionless | - | EFIT, Plasma control system (PCS) |
