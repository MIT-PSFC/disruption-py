## C-Mod Data Product Descriptions

!!! info "Work in progress"
    This page will be updated with two additional columns once this 
    [pull request](https://github.com/MIT-PSFC/disruption-py/pull/609) is finalized and merged.


| Parameter | LaTeX | Description | Units | Validity Range |
|---|---|---|---|---|
| a_minor | $a$ | Minor radius (EFIT) | m | [0, inf] |
| beta_n | $\beta_N$ | Normalized plasma beta computed from EFIT | dimensionless | [0, 2] |
| beta_p | $\beta_p$ | Beta poloidal (EFIT) | dimensionless | [0, 1.5] |
| bt | $B_T$ | Toroidal magnetic field strength | T | - |
| chisq | $\chi^2$ | Magnetic chi^2 (EFIT) | dimensionless | [0.1, 40] |
| dbetap_dt | $d\beta_p/dt$ | Time derivative of the poloidal beta (EFIT) | s^-1 | - |
| dip_dt | $dI_p/dt$ | Time derivative of the actual plasma current | A/s | - |
| dip_smoothed | $dI_{p,\mathrm{smooth}}/dt$ | Time derivative of the smoothed measured plasma current | A/s | - |
| dipprog_dt | $dI_{p,\mathrm{prog}}/dt$ | Time derivative of the programmed plasma current | A/s | [-5e6, 5e6] |
| dli_dt | $d\ell_i/dt$ | Time derivative of the internal inductance (EFIT) | s^-1 | - |
| dn_dt | $d\bar{n}_e/dt$ | Time derivative of the measured line-averaged electron density | m^-3*s^-1 | - |
| dprad_dt | $dP_{\mathrm{rad}}/dt$ | Time derivative of the measured total radiated power | W/s | - |
| dwmhd_dt | $dW_{\mathrm{MHD}}/dt$ | Time derivative of the total plasma energy (EFIT) | J/s | - |
| greenwald_fraction | $f_{\mathrm{GW}}$ | Greenwald fraction | dimensionless | [0, 1.5] |
| h98 | $H_{98(y,2)}$ | H98 energy confinement time enhancement factor over the IPB98(y,2) scaling | dimensionless | [0.05, 1.75] |
| h_alpha | $H_\alpha$ | H-alpha line emission intensity | W/(m^2*sr) | [0, 161.921] |
| i_efc | $I_{\mathrm{EFC}}$ | Error field correction (EFC) coil current | A | - |
| ip | $I_p$ | Measured plasma current (Rogowski coil) | A | - |
| ip_error | $I_{p,\mathrm{err}}$ | Difference between the measured and programmed plasma current | A | - |
| ip_prog | $I_{p,\mathrm{prog}}$ | Programmed plasma current | A | - |
| kappa | $\kappa$ | Elongation at plasma boundary (EFIT) | dimensionless | [0.8, 2] |
| kappa_area | $\kappa_{\mathrm{area}}$ | Elongation calculated using the plasma area and minor radius from EFIT | dimensionless | [0.8, 2] |
| lh_power_threshold | $P_{\mathrm{thresh}}$ | Martin 2008 L-H transition power threshold scaling | W | [0, 1e7] |
| li | $\ell_i$ | Normalized internal inductance, li(3) (EFIT) | dimensionless | [0.2, 4.5] |
| lower_gap | $\mathrm{gap}_{\mathrm{lower}}$ | Bottom gap between x-point and wall (EFIT) | m | [0.025, 0.25] |
| n_e | $\bar{n}_e$ | Measured line-averaged electron density | m^-3 | [2e19, 7e20] |
| n_equal_1_mode | $\delta B_{n=1}$ | Amplitude of the n=1 mode | T | [0, 0.02] |
| n_equal_1_normalized | $\delta B_{n=1}/B_T$ | Amplitude of the n=1 mode normalized to the toroidal magnetic field | dimensionless | - |
| n_equal_1_phase | $\phi_{n=1}$ | Phase of the n=1 mode | rad | - |
| n_over_ncrit | $n/n_c$ | Vertical stability parameter, vacuum field index normalized to critical index. (EFIT) | dimensionless | [-3, 3] |
| ne_peaking | $n_{e,\mathrm{core}}/\langle n_e \rangle$ | Peaking factor of the electron density profile measured by the Thomson scattering diagnostic | dimensionless | - |
| p_icrf | $P_{\mathrm{ICRF}}$ | Total ion cyclotron resonant heating power | W | [0, inf] |
| p_input | $P_{\mathrm{input}}$ | Total input power (ohmic + LH + ICRF) | W | [0, inf] |
| p_lh | $P_{\mathrm{LH}}$ | Total lower hybrid heating power | W | [0, inf] |
| p_oh | $P_{\mathrm{OH}}$ | Total Ohmic heating power | W | [0, 5e6] |
| p_rad | $P_{\mathrm{rad}}$ | Total radiated power measured by the 2pi diode | W | [0, inf] |
| prad_peaking | $P_{\mathrm{rad,core}}/\langle P_{\mathrm{rad}} \rangle$ | Peaking factor of the radiated power | dimensionless | - |
| pressure_peaking | $p_{\mathrm{core}}/\langle p \rangle$ | Peaking factor of the pressure profile measured by the Thomson scattering diagnostic | dimensionless | - |
| q0 | $q_0$ | Safety factor at magnetic axis (EFIT) | dimensionless | [0, 2] |
| q95 | $q_{95}$ | Safety factor at 95% flux surface (EFIT) | dimensionless | [0, inf] |
| qstar | $q_*$ | Equivalent (kink) safety factor (EFIT) | dimensionless | [0, inf] |
| radiated_fraction | $f_{\mathrm{rad}}$ | Total radiated power fraction | dimensionless | [0, 15] |
| rmagx | $R_{\mathrm{mag}}$ | Major radius of magnetic axis (EFIT) | m | [0.6, 0.8] |
| ssep | $s_{\mathrm{sep}}$ | Outboard radial distance to external second separatrix for single null configurations. Positive for single top-null and negative for single bottom-null. Near-zero for double-null (EFIT) | m | [-1, 1] |
| sxr | $\mathrm{SXR}$ | Core soft X-ray measurement | W | [0, inf] |
| tau_rad | $\tau_{\mathrm{rad}}$ | Radiative cooling time-scale | s | [0, inf] |
| te_core_vs_avg_ece | $T_{e,\mathrm{core},\mathrm{ECE}}/\langle T_{e,\mathrm{ECE}} \rangle$ | Core-vs-average peaking factor of the electron temperature profile from the electron cyclotron emission (ECE) data | dimensionless | - |
| te_edge_vs_avg_ece | $T_{e,\mathrm{edge},\mathrm{ECE}}/\langle T_{e,\mathrm{ECE}} \rangle$ | Edge-vs-average peaking factor of the electron temperature profile from the electron cyclotron emission (ECE) data | dimensionless | - |
| te_peaking | $T_{e,\mathrm{core}}/\langle T_e \rangle$ | Peaking factor of the electron temperature profile measured by the Thomson scattering diagnostic | dimensionless | - |
| te_width | $T_{e,\mathrm{width}}$ | Half-width at half-maximum of the Gaussian fit to the core electron temperature profile | m | - |
| te_width_ece | $T_{e,\mathrm{width,ECE}}$ | Half-width at half-maximum of the Gaussian fit to the electron temperature profile from the electron cyclotron emission (ECE) data | m | - |
| thermal_quench_time | $t_{\mathrm{TQ}}$ | Time of the disruptive thermal quench onset. NaN for non-disruptive discharges | s | [0, 3] |
| tribot | $\delta_{\mathrm{lower}}$ | Bottom triangularity (EFIT) | dimensionless | - |
| tritop | $\delta_{\mathrm{upper}}$ | Top triangularity (EFIT) | dimensionless | - |
| upper_gap | $\mathrm{gap}_{\mathrm{upper}}$ | Top gap between x-point and wall (EFIT) | m | [0, inf] |
| v_loop | $V_{\mathrm{loop}}$ | Measured loop voltage | V | [-7, 7] |
| v_loop_efit | $V_{\mathrm{loop,EFIT}}$ | Reconstructed loop voltage (EFIT), smoothed using non-causal filter | V | [-7, 7] |
| v_surf | $V_{\mathrm{surf}}$ | Plasma surface voltage computed from EFIT | V | - |
| v_z | $v_z$ | Vertical velocity of the plasma current centroid | m/s | - |
| wmhd | $W_{\mathrm{MHD}}$ | Total plasma energy (EFIT) | J | [5000, 300000] |
| z_error | $z_{\mathrm{err}}$ | Difference between the measured and programmed vertical position of the plasma current centroid | m | [-1, 1] |
| z_prog | $z_{\mathrm{prog}}$ | Programmed vertical position of the plasma current centroid | m | - |
| z_times_v_z | $z_{\mathrm{cur}} v_z$ | Product of the vertical position and vertical velocity of the plasma current centroid | m^2/s | - |
| zcur | $z_{\mathrm{cur}}$ | Measured vertical position of the plasma current centroid | m | [-0.5, 0.5] |