# MAST Data Variables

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
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Minor radius of the plasma boundary (defined as (Rmax-Rmin) / 2 of the boundary)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/boundary/minor_radius</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='beta_n'>
   <td><code>beta_n</code></td>
   <td>$\beta_N$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Toroidal beta, defined as the volume-averaged total perpendicular</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/beta_tor_norm</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='beta_p'>
   <td><code>beta_p</code></td>
   <td>$\beta_p$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Beta poloidal (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/beta_pol</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='beta_t'>
   <td><code>beta_t</code></td>
   <td>$\beta_T$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Beta toroidal (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/beta_tor</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='bphi_rmag'>
   <td><code>bphi_rmag</code></td>
   <td>$B_\phi(R_{\mathrm{mag}})$</td>
   <td>T</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Bphi at rmag</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='bvac_rmag'>
   <td><code>bvac_rmag</code></td>
   <td>$B_{\mathrm{vac}}(R_{\mathrm{mag}})$</td>
   <td>T</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Bvac at rmag</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='d_alpha'>
   <td><code>d_alpha</code></td>
   <td>$D_\alpha$</td>
   <td>V</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>D-alpha camera signal</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Visible spectroscopy</td>
  </tr>
  <tr id='dip_dt'>
   <td><code>dip_dt</code></td>
   <td>$dI_p/dt$</td>
   <td>A/s</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the Actual plasma current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
  </tr>
  <tr id='dipprog_dt'>
   <td><code>dipprog_dt</code></td>
   <td>$dI_{p,\mathrm{prog}}/dt$</td>
   <td>A/s</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Time derivative of the programmed plasma current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Plasma control system (PCS)</td>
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
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Interferometer</td>
  </tr>
  <tr id='gas_inboard_total'>
   <td><code>gas_inboard_total</code></td>
   <td>$N_{\mathrm{gas,inboard}}$</td>
   <td>cps</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Gas injected by the inboard valves</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Gas injection system</td>
  </tr>
  <tr id='gas_outboard_total'>
   <td><code>gas_outboard_total</code></td>
   <td>$N_{\mathrm{gas,outboard}}$</td>
   <td>cps</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Gas injected by the outboard valves</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Gas injection system</td>
  </tr>
  <tr id='gas_total_injected'>
   <td><code>gas_total_injected</code></td>
   <td>$N_{\mathrm{gas,total}}$</td>
   <td>counts</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total cumulative injected gas</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Gas injection system</td>
  </tr>
  <tr id='greenwald_fraction'>
   <td><code>greenwald_fraction</code></td>
   <td>$f_{\mathrm{GW}}$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Greenwald fraction</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/greenwald_fraction</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Interferometer &nbsp; &bull; &nbsp; Magnetics</td>
  </tr>
  <tr id='ip'>
   <td><code>ip</code></td>
   <td>$I_p$</td>
   <td>A</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Actual plasma current</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/ip</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics</td>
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
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Elongation at plasma boundary (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/boundary/elongation</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='li'>
   <td><code>li</code></td>
   <td>$\ell_i$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Internal inductance (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/li_3</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='n_e'>
   <td><code>n_e</code></td>
   <td>$\bar{n}_e$</td>
   <td>m^-3</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Measured line-averaged electron density</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/line_average/n_e</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Interferometer</td>
  </tr>
  <tr id='ne_core'>
   <td><code>ne_core</code></td>
   <td>$n_{e,\mathrm{core}}$</td>
   <td>m^-3</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Core electron density measurement</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/thomson_scattering/channel(i1)/n_e</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Thomson scattering</td>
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
  <tr id='p_nbi'>
   <td><code>p_nbi</code></td>
   <td>$P_{\mathrm{NBI}}$</td>
   <td>W</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>NBI heating power</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/heating_current_drive/power_nbi</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Neutral beam injection (NBI) system</td>
  </tr>
  <tr id='p_oh'>
   <td><code>p_oh</code></td>
   <td>$P_{\mathrm{OH}}$</td>
   <td>W</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Total Ohmic heating power</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/summary/global_quantities/power_ohm</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Magnetics</td>
  </tr>
  <tr id='p_rad'>
   <td><code>p_rad</code></td>
   <td>$P_{\mathrm{rad}}$</td>
   <td>W</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Radiated power measured by the 2pi diode</i></td>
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
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Bolometer &nbsp; &bull; &nbsp; EFIT</td>
  </tr>
  <tr id='pressure_peaking'>
   <td><code>pressure_peaking</code></td>
   <td>$p_{\mathrm{core}}/\langle p \rangle$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Peaking factor of the electron pressure profile measured by the Thomson scattering diagnostic</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT &nbsp; &bull; &nbsp; Thomson scattering</td>
  </tr>
  <tr id='q95'>
   <td><code>q95</code></td>
   <td>$q_{95}$</td>
   <td>dimensionless</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>q at 95% flux surface (EFIT)</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/q_95</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='rmagx'>
   <td><code>rmagx</code></td>
   <td>$R_{\mathrm{mag}}$</td>
   <td>m</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Major radius of the magnetic axis</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/magnetic_axis/r</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='rmagz'>
   <td><code>rmagz</code></td>
   <td>$Z_{\mathrm{mag}}$</td>
   <td>m</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Height of the magnetic axis</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/magnetic_axis/z</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='sxr'>
   <td><code>sxr</code></td>
   <td>$\mathrm{SXR}$</td>
   <td>V</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Core soft X-ray measurement</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Soft X-ray cameras</td>
  </tr>
  <tr id='sxr_core'>
   <td><code>sxr_core</code></td>
   <td>$\mathrm{SXR}_{\mathrm{core}}$</td>
   <td>V</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Core soft X-ray measurement</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Soft X-ray cameras</td>
  </tr>
  <tr id='sxr_edge'>
   <td><code>sxr_edge</code></td>
   <td>$\mathrm{SXR}_{\mathrm{edge}}$</td>
   <td>V</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Edge soft X-ray measurement</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Soft X-ray cameras</td>
  </tr>
  <tr id='te_core'>
   <td><code>te_core</code></td>
   <td>$T_{e,\mathrm{core}}$</td>
   <td>eV</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Core electron temperature measurement</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/thomson_scattering/channel(i1)/t_e</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Thomson scattering</td>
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
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Half-width at half-maximum of the Gaussian fit to the electron temperature profile</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Thomson scattering</td>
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
  <tr id='v_loop_dynamic'>
   <td><code>v_loop_dynamic</code></td>
   <td>$V_{\mathrm{loop,dyn}}$</td>
   <td>V</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Dynamic LCFS loop voltage from EFIT. Defined as V_loop(t) = loop int(B_p * V_point(t)) / loop int(B_p)(t) where V_point = -2 * pi * d(PSI at each point) / dt</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='v_loop_static'>
   <td><code>v_loop_static</code></td>
   <td>$V_{\mathrm{loop,static}}$</td>
   <td>V</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Static LCFS loop voltage from EFIT. Defined as V_loop = -2 * pi * d(psi at LCFS) / dt</i></td>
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
  <tr id='volume'>
   <td><code>volume</code></td>
   <td>$V_p$</td>
   <td>m^3</td>
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Volume of the plasma</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/volume</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; EFIT</td>
  </tr>
  <tr id='wmhd'>
   <td><code>wmhd</code></td>
   <td>$W_{\mathrm{MHD}}$</td>
   <td>J</td>
   <td>-</td>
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
   <td>-</td>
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
   <td>-</td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> <i>Measured vertical position of the plasma current centroid</i></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> <code>/equilibrium/time_slice(itime)/global_quantities/current_centre/z</code></td>
  </tr><tr>
   <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; Magnetics &nbsp; &bull; &nbsp; Plasma control system (PCS)</td>
  </tr>
 </tbody>
</table>
