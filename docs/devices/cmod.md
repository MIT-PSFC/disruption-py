# C-Mod Data Variables

<table>
 <thead>
  <tr>
   <th>Variable</th>
   <th>LaTeX</th>
   <th>Units</th>
   <th>Validity</th>
  </tr>
 </thead>
 <tbody>
  <tr id='a_minor'>
   <td><code>a_minor</code></td>
   <td>$a$</td>
   <td>m</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Minor radius (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/boundary/minor_radius</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='beta_n'>
   <td><code>beta_n</code></td>
   <td>$\beta_N$</td>
   <td>dimensionless</td>
   <td>[0, 2]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Normalized plasma beta computed from EFIT</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/beta_tor_norm</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='beta_p'>
   <td><code>beta_p</code></td>
   <td>$\beta_p$</td>
   <td>dimensionless</td>
   <td>[0, 1.5]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Beta poloidal (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/beta_pol</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='bt'>
   <td><code>bt</code></td>
   <td>$B_T$</td>
   <td>T</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Toroidal magnetic field strength</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/b0/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
  </tr>
  <tr id='chisq'>
   <td><code>chisq</code></td>
   <td>$\chi^2$</td>
   <td>dimensionless</td>
   <td>[0.1, 40]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Magnetic chi^2 (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='dbetap_dt'>
   <td><code>dbetap_dt</code></td>
   <td>$d\beta_p/dt$</td>
   <td>s^-1</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the poloidal beta (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='dip_dt'>
   <td><code>dip_dt</code></td>
   <td>$dI_p/dt$</td>
   <td>A/s</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the actual plasma current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
  </tr>
  <tr id='dip_smoothed'>
   <td><code>dip_smoothed</code></td>
   <td>$dI_{p,\mathrm{smooth}}/dt$</td>
   <td>A/s</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the smoothed measured plasma current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
  </tr>
  <tr id='dipprog_dt'>
   <td><code>dipprog_dt</code></td>
   <td>$dI_{p,\mathrm{prog}}/dt$</td>
   <td>A/s</td>
   <td>[-5e6, 5e6]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the programmed plasma current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS)</td>
  </tr>
  <tr id='dli_dt'>
   <td><code>dli_dt</code></td>
   <td>$d\ell_i/dt$</td>
   <td>s^-1</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the internal inductance (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='dn_dt'>
   <td><code>dn_dt</code></td>
   <td>$d\bar{n}_e/dt$</td>
   <td>m^-3*s^-1</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the measured line-averaged electron density</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/line_average/dn_e_dt</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Two-color interferometer (TCI)</td>
  </tr>
  <tr id='dprad_dt'>
   <td><code>dprad_dt</code></td>
   <td>$dP_{\mathrm{rad}}/dt$</td>
   <td>W/s</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the measured total radiated power</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Bolometer</td>
  </tr>
  <tr id='dwmhd_dt'>
   <td><code>dwmhd_dt</code></td>
   <td>$dW_{\mathrm{MHD}}/dt$</td>
   <td>J/s</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the total plasma energy (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='greenwald_fraction'>
   <td><code>greenwald_fraction</code></td>
   <td>$f_{\mathrm{GW}}$</td>
   <td>dimensionless</td>
   <td>[0, 1.5]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Greenwald fraction</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/greenwald_fraction/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Magnetics &nbsp; &bull; &nbsp; Two-color interferometer (TCI)</td>
  </tr>
  <tr id='h98'>
   <td><code>h98</code></td>
   <td>$H_{98(y,2)}$</td>
   <td>dimensionless</td>
   <td>[0.05, 1.75]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>H98 energy confinement time enhancement factor over the IPB98(y,2) scaling</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/h_98</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Heating systems &nbsp; &bull; &nbsp; Magnetics &nbsp; &bull; &nbsp; Two-color interferometer (TCI)</td>
  </tr>
  <tr id='h_alpha'>
   <td><code>h_alpha</code></td>
   <td>$H_\alpha$</td>
   <td>W/(m^2*sr)</td>
   <td>[0, 161.921]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>H-alpha line emission intensity</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/spectrometer_visible/channel(i1)/grating_spectrometer/processed_line(i2)/radiance</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Visible spectroscopy</td>
  </tr>
  <tr id='i_efc'>
   <td><code>i_efc</code></td>
   <td>$I_{\mathrm{EFC}}$</td>
   <td>A</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Error field correction (EFC) coil current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFC coil power supply</td>
  </tr>
  <tr id='ip'>
   <td><code>ip</code></td>
   <td>$I_p$</td>
   <td>A</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Measured plasma current (Rogowski coil)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/ip/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
  </tr>
  <tr id='ip_error'>
   <td><code>ip_error</code></td>
   <td>$I_{p,\mathrm{err}}$</td>
   <td>A</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Difference between the measured and programmed plasma current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics &nbsp; &bull; &nbsp; Plasma control system (PCS)</td>
  </tr>
  <tr id='ip_prog'>
   <td><code>ip_prog</code></td>
   <td>$I_{p,\mathrm{prog}}$</td>
   <td>A</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Programmed plasma current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/pulse_schedule/flux_control/ip/reference</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS)</td>
  </tr>
  <tr id='kappa'>
   <td><code>kappa</code></td>
   <td>$\kappa$</td>
   <td>dimensionless</td>
   <td>[0.8, 2]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Elongation at plasma boundary (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/boundary/elongation</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='kappa_area'>
   <td><code>kappa_area</code></td>
   <td>$\kappa_{\mathrm{area}}$</td>
   <td>dimensionless</td>
   <td>[0.8, 2]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Elongation calculated using the plasma area and minor radius from EFIT</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/boundary/elongation</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='lh_power_threshold'>
   <td><code>lh_power_threshold</code></td>
   <td>$P_{\mathrm{thresh}}$</td>
   <td>W</td>
   <td>[0, 1e7]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Martin 2008 L-H transition power threshold scaling</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Magnetics &nbsp; &bull; &nbsp; Two-color interferometer (TCI)</td>
  </tr>
  <tr id='li'>
   <td><code>li</code></td>
   <td>$\ell_i$</td>
   <td>dimensionless</td>
   <td>[0.2, 4.5]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Normalized internal inductance, li(3) (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/li_3</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='lower_gap'>
   <td><code>lower_gap</code></td>
   <td>$\mathrm{gap}_{\mathrm{lower}}$</td>
   <td>m</td>
   <td>[0.025, 0.25]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Bottom gap between x-point and wall (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/boundary/gap(i1)/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='n_e'>
   <td><code>n_e</code></td>
   <td>$\bar{n}_e$</td>
   <td>m^-3</td>
   <td>[2e19, 7e20]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Measured line-averaged electron density</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/line_average/n_e/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Two-color interferometer (TCI)</td>
  </tr>
  <tr id='n_equal_1_mode'>
   <td><code>n_equal_1_mode</code></td>
   <td>$\delta B_{n=1}$</td>
   <td>T</td>
   <td>[0, 0.02]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Amplitude of the n=1 mode</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/mhd_linear/time_slice(itime)/toroidal_mode(i1)/plasma/b_field_perturbed</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
  </tr>
  <tr id='n_equal_1_normalized'>
   <td><code>n_equal_1_normalized</code></td>
   <td>$\delta B_{n=1}/B_T$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Amplitude of the n=1 mode normalized to the toroidal magnetic field</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
  </tr>
  <tr id='n_equal_1_phase'>
   <td><code>n_equal_1_phase</code></td>
   <td>$\phi_{n=1}$</td>
   <td>rad</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Phase of the n=1 mode</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
  </tr>
  <tr id='n_over_ncrit'>
   <td><code>n_over_ncrit</code></td>
   <td>$n/n_c$</td>
   <td>dimensionless</td>
   <td>[-3, 3]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Vertical stability parameter, vacuum field index normalized to critical index. (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='ne_peaking'>
   <td><code>ne_peaking</code></td>
   <td>$n_{e,\mathrm{core}}/\langle n_e \rangle$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Peaking factor of the electron density profile measured by the Thomson scattering diagnostic</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Thomson scattering</td>
  </tr>
  <tr id='p_icrf'>
   <td><code>p_icrf</code></td>
   <td>$P_{\mathrm{ICRF}}$</td>
   <td>W</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total ion cyclotron resonant heating power</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/heating_current_drive/power_launched_ic/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; ICRF system</td>
  </tr>
  <tr id='p_input'>
   <td><code>p_input</code></td>
   <td>$P_{\mathrm{input}}$</td>
   <td>W</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total input power (ohmic + LH + ICRF)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; ICRF system &nbsp; &bull; &nbsp; LH system &nbsp; &bull; &nbsp; Magnetics</td>
  </tr>
  <tr id='p_lh'>
   <td><code>p_lh</code></td>
   <td>$P_{\mathrm{LH}}$</td>
   <td>W</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total lower hybrid heating power</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/heating_current_drive/power_launched_lh/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Lower hybrid (LH) system</td>
  </tr>
  <tr id='p_oh'>
   <td><code>p_oh</code></td>
   <td>$P_{\mathrm{OH}}$</td>
   <td>W</td>
   <td>[0, 5e6]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total Ohmic heating power</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/power_ohm/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Magnetics</td>
  </tr>
  <tr id='p_rad'>
   <td><code>p_rad</code></td>
   <td>$P_{\mathrm{rad}}$</td>
   <td>W</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total radiated power measured by the 2pi diode</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/bolometer/power_radiated_total</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Bolometer</td>
  </tr>
  <tr id='prad_peaking'>
   <td><code>prad_peaking</code></td>
   <td>$P_{\mathrm{rad,core}}/\langle P_{\mathrm{rad}} \rangle$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Peaking factor of the radiated power</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Absolute extreme ultraviolet (AXUV) diode arrays (AXA/AXJ) &nbsp; &bull; &nbsp; EFIT</td>
  </tr>
  <tr id='pressure_peaking'>
   <td><code>pressure_peaking</code></td>
   <td>$p_{\mathrm{core}}/\langle p \rangle$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Peaking factor of the pressure profile measured by the Thomson scattering diagnostic</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Thomson scattering</td>
  </tr>
  <tr id='q0'>
   <td><code>q0</code></td>
   <td>$q_0$</td>
   <td>dimensionless</td>
   <td>[0, 2]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Safety factor at magnetic axis (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/q_axis</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='q95'>
   <td><code>q95</code></td>
   <td>$q_{95}$</td>
   <td>dimensionless</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Safety factor at 95% flux surface (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/q_95</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='qstar'>
   <td><code>qstar</code></td>
   <td>$q_*$</td>
   <td>dimensionless</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Equivalent (kink) safety factor (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='radiated_fraction'>
   <td><code>radiated_fraction</code></td>
   <td>$f_{\mathrm{rad}}$</td>
   <td>dimensionless</td>
   <td>[0, 15]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total radiated power fraction</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Bolometer &nbsp; &bull; &nbsp; EFIT &nbsp; &bull; &nbsp; ICRF system &nbsp; &bull; &nbsp; LH system &nbsp; &bull; &nbsp; Magnetics</td>
  </tr>
  <tr id='rmagx'>
   <td><code>rmagx</code></td>
   <td>$R_{\mathrm{mag}}$</td>
   <td>m</td>
   <td>[0.6, 0.8]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Major radius of magnetic axis (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/magnetic_axis/r</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='ssep'>
   <td><code>ssep</code></td>
   <td>$s_{\mathrm{sep}}$</td>
   <td>m</td>
   <td>[-1, 1]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Outboard radial distance to external second separatrix for single null configurations. Positive for single top-null and negative for single bottom-null. Near-zero for double-null (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='sxr'>
   <td><code>sxr</code></td>
   <td>$\mathrm{SXR}$</td>
   <td>W</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Core soft X-ray measurement</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/soft_x_rays/channel(i1)/power</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Soft X-ray tomography (XTOMO)</td>
  </tr>
  <tr id='tau_rad'>
   <td><code>tau_rad</code></td>
   <td>$\tau_{\mathrm{rad}}$</td>
   <td>s</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Radiative cooling time-scale</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Bolometer &nbsp; &bull; &nbsp; EFIT</td>
  </tr>
  <tr id='te_core_vs_avg_ece'>
   <td><code>te_core_vs_avg_ece</code></td>
   <td>$T_{e,\mathrm{core},\mathrm{ECE}}/\langle T_{e,\mathrm{ECE}} \rangle$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Core-vs-average peaking factor of the electron temperature profile from the electron cyclotron emission (ECE) data</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; ECE (GPC2) &nbsp; &bull; &nbsp; EFIT</td>
  </tr>
  <tr id='te_edge_vs_avg_ece'>
   <td><code>te_edge_vs_avg_ece</code></td>
   <td>$T_{e,\mathrm{edge},\mathrm{ECE}}/\langle T_{e,\mathrm{ECE}} \rangle$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Edge-vs-average peaking factor of the electron temperature profile from the electron cyclotron emission (ECE) data</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; ECE (GPC2) &nbsp; &bull; &nbsp; EFIT</td>
  </tr>
  <tr id='te_peaking'>
   <td><code>te_peaking</code></td>
   <td>$T_{e,\mathrm{core}}/\langle T_e \rangle$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Peaking factor of the electron temperature profile measured by the Thomson scattering diagnostic</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/core_profiles/global_quantities/t_e_peaking</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Thomson scattering</td>
  </tr>
  <tr id='te_width'>
   <td><code>te_width</code></td>
   <td>$T_{e,\mathrm{width}}$</td>
   <td>m</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Half-width at half-maximum of the Gaussian fit to the core electron temperature profile</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Thomson scattering</td>
  </tr>
  <tr id='te_width_ece'>
   <td><code>te_width_ece</code></td>
   <td>$T_{e,\mathrm{width,ECE}}$</td>
   <td>m</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Half-width at half-maximum of the Gaussian fit to the electron temperature profile from the electron cyclotron emission (ECE) data</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; ECE (GPC2) &nbsp; &bull; &nbsp; EFIT</td>
  </tr>
  <tr id='terror'>
   <td><code>terror</code></td>
   <td>$\Delta_\psi$</td>
   <td>dimensionless</td>
   <td>[0, 0.01]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Equilibrium convergence error (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/convergence/grad_shafranov_deviation_value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='thermal_quench_time'>
   <td><code>thermal_quench_time</code></td>
   <td>$t_{\mathrm{TQ}}$</td>
   <td>s</td>
   <td>[0, 3]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time of the disruptive thermal quench onset. NaN for non-disruptive discharges</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics &nbsp; &bull; &nbsp; Soft X-ray tomography (XTOMO)</td>
  </tr>
  <tr id='tribot'>
   <td><code>tribot</code></td>
   <td>$\delta_{\mathrm{lower}}$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Bottom triangularity (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/boundary/triangularity_lower</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='tritop'>
   <td><code>tritop</code></td>
   <td>$\delta_{\mathrm{upper}}$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Top triangularity (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/boundary/triangularity_upper</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='upper_gap'>
   <td><code>upper_gap</code></td>
   <td>$\mathrm{gap}_{\mathrm{upper}}$</td>
   <td>m</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Top gap between x-point and wall (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/boundary/gap(i1)/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='v_loop'>
   <td><code>v_loop</code></td>
   <td>$V_{\mathrm{loop}}$</td>
   <td>V</td>
   <td>[-7, 7]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Measured loop voltage</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/v_loop/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
  </tr>
  <tr id='v_loop_efit'>
   <td><code>v_loop_efit</code></td>
   <td>$V_{\mathrm{loop,EFIT}}$</td>
   <td>V</td>
   <td>[-7, 7]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Reconstructed loop voltage (EFIT), smoothed using non-causal filter</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='v_surf'>
   <td><code>v_surf</code></td>
   <td>$V_{\mathrm{surf}}$</td>
   <td>V</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Plasma surface voltage computed from EFIT</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='v_z'>
   <td><code>v_z</code></td>
   <td>$v_z$</td>
   <td>m/s</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Vertical velocity of the plasma current centroid</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/current_centre/velocity_z</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics &nbsp; &bull; &nbsp; Plasma control system (PCS)</td>
  </tr>
  <tr id='wmhd'>
   <td><code>wmhd</code></td>
   <td>$W_{\mathrm{MHD}}$</td>
   <td>J</td>
   <td>[5000, 300000]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total plasma energy (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/energy_mhd</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='z_error'>
   <td><code>z_error</code></td>
   <td>$z_{\mathrm{err}}$</td>
   <td>m</td>
   <td>[-1, 1]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Difference between the measured and programmed vertical position of the plasma current centroid</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics &nbsp; &bull; &nbsp; Plasma control system (PCS)</td>
  </tr>
  <tr id='z_prog'>
   <td><code>z_prog</code></td>
   <td>$z_{\mathrm{prog}}$</td>
   <td>m</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Programmed vertical position of the plasma current centroid</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/pulse_schedule/position_control/current_centroid/z/reference</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS)</td>
  </tr>
  <tr id='z_times_v_z'>
   <td><code>z_times_v_z</code></td>
   <td>$z_{\mathrm{cur}} v_z$</td>
   <td>m^2/s</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Product of the vertical position and vertical velocity of the plasma current centroid</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics &nbsp; &bull; &nbsp; Plasma control system (PCS)</td>
  </tr>
  <tr id='zcur'>
   <td><code>zcur</code></td>
   <td>$z_{\mathrm{cur}}$</td>
   <td>m</td>
   <td>[-0.5, 0.5]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Measured vertical position of the plasma current centroid</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/current_centre/z</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics &nbsp; &bull; &nbsp; Plasma control system (PCS)</td>
  </tr>
 </tbody>
</table>
