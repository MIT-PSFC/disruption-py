# DIII-D Data Variables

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
  <tr id='aminor'>
   <td><code>aminor</code></td>
   <td>$a$</td>
   <td>m</td>
   <td>-</td>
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
  <tr id='beta_p_rt'>
   <td><code>beta_p_rt</code></td>
   <td>$\beta_{p,\mathrm{RT}}$</td>
   <td>dimensionless</td>
   <td>[0, 1.5]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Beta poloidal from real-time EFIT calculation</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/beta_pol</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Real-time EFIT</td>
  </tr>
  <tr id='btor'>
   <td><code>btor</code></td>
   <td>$B_T$</td>
   <td>T</td>
   <td>[-2.5, 2.5]</td>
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
   <td>[0.1, 70]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Magnetic chi^2 (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='chisq_rt'>
   <td><code>chisq_rt</code></td>
   <td>$\chi^2_{\mathrm{RT}}$</td>
   <td>dimensionless</td>
   <td>[0.1, 70]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Magnetic chi^2 from real-time EFIT calculation</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Real-time EFIT</td>
  </tr>
  <tr id='current_quench_time'>
   <td><code>current_quench_time</code></td>
   <td>$t_{\mathrm{CQ}}$</td>
   <td>s</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time of the current quench event. NaN for non-disruptive discharges</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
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
  <tr id='dbetap_dt_rt'>
   <td><code>dbetap_dt_rt</code></td>
   <td>$d\beta_{p,\mathrm{RT}}/dt$</td>
   <td>s^-1</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the poloidal beta from real-time EFIT calculation</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Real-time EFIT</td>
  </tr>
  <tr id='delta'>
   <td><code>delta</code></td>
   <td>$\delta$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Triangularity at plasma boundary (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/boundary/triangularity</code></td>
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
  <tr id='dip_dt_rt'>
   <td><code>dip_dt_rt</code></td>
   <td>$dI_{p,\mathrm{RT}}/dt$</td>
   <td>A/s</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the real-time actual plasma current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS)</td>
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
  <tr id='dipprog_dt_rt'>
   <td><code>dipprog_dt_rt</code></td>
   <td>$dI_{p,\mathrm{prog,RT}}/dt$</td>
   <td>A/s</td>
   <td>[-5e6, 5e6]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the real-time programmed plasma current</i></td>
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
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; CO2 interferometer</td>
  </tr>
  <tr id='dn_dt_rt'>
   <td><code>dn_dt_rt</code></td>
   <td>$d\bar{n}_{e,\mathrm{RT}}/dt$</td>
   <td>m^-3*s^-1</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the measured line-averaged electron density available to PCS in real-time</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/line_average/dn_e_dt</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS)</td>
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
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; CO2 interferometer &nbsp; &bull; &nbsp; EFIT &nbsp; &bull; &nbsp; Magnetics</td>
  </tr>
  <tr id='greenwald_fraction_rt'>
   <td><code>greenwald_fraction_rt</code></td>
   <td>$f_{\mathrm{GW,RT}}$</td>
   <td>dimensionless</td>
   <td>[0, 1.5]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Greenwald fraction calculated from real-time density</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/greenwald_fraction/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS) &nbsp; &bull; &nbsp; Real-time EFIT</td>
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
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Transport analysis</td>
  </tr>
  <tr id='h_alpha'>
   <td><code>h_alpha</code></td>
   <td>$H_\alpha$</td>
   <td>W/(m^2*sr)</td>
   <td>[0, 161.921]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>H-alpha line emission intensity</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Filterscopes</td>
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
  <tr id='ip_error_rt'>
   <td><code>ip_error_rt</code></td>
   <td>$I_{p,\mathrm{err,RT}}$</td>
   <td>A</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Difference between the real-time measured and programmed plasma current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS)</td>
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
  <tr id='ip_prog_rt'>
   <td><code>ip_prog_rt</code></td>
   <td>$I_{p,\mathrm{prog,RT}}$</td>
   <td>A</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Real-time programmed plasma current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/pulse_schedule/flux_control/ip/reference</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS)</td>
  </tr>
  <tr id='ip_rt'>
   <td><code>ip_rt</code></td>
   <td>$I_{p,\mathrm{RT}}$</td>
   <td>A</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Real-time measured plasma current (Rogowski coil)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/ip/value</code></td>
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
  <tr id='li_rt'>
   <td><code>li_rt</code></td>
   <td>$\ell_{i,\mathrm{RT}}$</td>
   <td>dimensionless</td>
   <td>[0.2, 4.5]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Normalized internal inductance, li(3) from real-time EFIT calculation</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/li_3</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Real-time EFIT</td>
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
  <tr id='n1rms'>
   <td><code>n1rms</code></td>
   <td>$\delta B_{n=1,\mathrm{RMS}}$</td>
   <td>T</td>
   <td>[0, 0.02]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>RMS amplitude of the n=1 magnetic field perturbation</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
  </tr>
  <tr id='n1rms_normalized'>
   <td><code>n1rms_normalized</code></td>
   <td>$\delta B_{n=1,\mathrm{RMS}}/B_T$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>RMS of the n=1 mode normalized to the toroidal magnetic field strength</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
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
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; CO2 interferometer</td>
  </tr>
  <tr id='n_e_rt'>
   <td><code>n_e_rt</code></td>
   <td>$\bar{n}_{e,\mathrm{RT}}$</td>
   <td>m^-3</td>
   <td>[2e19, 7e20]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Real-time measured line-averaged electron density available to PCS</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/line_average/n_e/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS)</td>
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
  <tr id='ne_peaking_cva_rt'>
   <td><code>ne_peaking_cva_rt</code></td>
   <td>$n_{e,\mathrm{core}}/\langle n_e \rangle_{\mathrm{RT}}$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Peaking factor of the electron density profile, core vs all channels</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Thomson scattering</td>
  </tr>
  <tr id='p_ech'>
   <td><code>p_ech</code></td>
   <td>$P_{\mathrm{ECH}}$</td>
   <td>W</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total electron cyclotron resonant heating power</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/heating_current_drive/power_launched_ec/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Electron cyclotron heating (ECH) system</td>
  </tr>
  <tr id='p_nbi'>
   <td><code>p_nbi</code></td>
   <td>$P_{\mathrm{NBI}}$</td>
   <td>W</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total neutral beam injection heating power</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/heating_current_drive/power_launched_nbi/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Neutral beam injection (NBI) system</td>
  </tr>
  <tr id='p_ohm'>
   <td><code>p_ohm</code></td>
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
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total radiated power measured by 2pi foil bolometer</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/bolometer/power_radiated_total</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Bolometer</td>
  </tr>
  <tr id='power_supply_railed'>
   <td><code>power_supply_railed</code></td>
   <td>$P_{\mathrm{railed}}$</td>
   <td>dimensionless</td>
   <td>[0, 1]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Power supply railed signal indicator for PCS feedback control of Ip</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS)</td>
  </tr>
  <tr id='prad_peaking_cva_rt'>
   <td><code>prad_peaking_cva_rt</code></td>
   <td>$P_{\mathrm{rad,core}}/\langle P_{\mathrm{rad}} \rangle_{\mathrm{RT}}$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Peaking factor for the radiated power, core vs all-but-divertor channels</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Bolometer &nbsp; &bull; &nbsp; EFIT &nbsp; &bull; &nbsp; Plasma control system (PCS)</td>
  </tr>
  <tr id='prad_peaking_xdiv_rt'>
   <td><code>prad_peaking_xdiv_rt</code></td>
   <td>$P_{\mathrm{rad,div}}/\langle P_{\mathrm{rad}} \rangle_{\mathrm{RT}}$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Peaking factor for the radiated power, divertor vs all-but-core channels</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Bolometer &nbsp; &bull; &nbsp; EFIT &nbsp; &bull; &nbsp; Plasma control system (PCS)</td>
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
  <tr id='q95_rt'>
   <td><code>q95_rt</code></td>
   <td>$q_{95,\mathrm{RT}}$</td>
   <td>dimensionless</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Safety factor at 95% flux surface from real-time EFIT calculation</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/q_95</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Real-time EFIT</td>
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
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Bolometer &nbsp; &bull; &nbsp; ECH system &nbsp; &bull; &nbsp; EFIT &nbsp; &bull; &nbsp; Magnetics &nbsp; &bull; &nbsp; NBI system</td>
  </tr>
  <tr id='squareness'>
   <td><code>squareness</code></td>
   <td>$\zeta$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Average of lower-outer and upper-outer squareness, T. Luce PPCF 55 (2013) 095009</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='te_peaking_cva_rt'>
   <td><code>te_peaking_cva_rt</code></td>
   <td>$T_{e,\mathrm{core}}/\langle T_e \rangle_{\mathrm{RT}}$</td>
   <td>dimensionless</td>
   <td>[0, inf]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Peaking factor of the electron temperature profile, core vs all channels</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Thomson scattering</td>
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
  <tr id='wmhd_rt'>
   <td><code>wmhd_rt</code></td>
   <td>$W_{\mathrm{MHD,RT}}$</td>
   <td>J</td>
   <td>[5000, 300000]</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total plasma energy from real-time EFIT calculation</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/energy_mhd</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Real-time EFIT</td>
  </tr>
  <tr id='z_eff'>
   <td><code>z_eff</code></td>
   <td>$Z_{\mathrm{eff}}$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Effective charge</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/local/magnetic_axis/zeff/value</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Visible bremsstrahlung</td>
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
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS)</td>
  </tr>
  <tr id='zcur_normalized'>
   <td><code>zcur_normalized</code></td>
   <td>$z_{\mathrm{cur}}/a$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Measured vertical position of the plasma current centroid normalized to plasma minor radius</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Plasma control system (PCS)</td>
  </tr>
 </tbody>
</table>
