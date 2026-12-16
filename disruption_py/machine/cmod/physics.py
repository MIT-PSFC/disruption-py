#!/usr/bin/env python3

"""
Module for retrieving and calculating data for C-MOD physics methods.
"""

import warnings

import numpy as np
import scipy

from disruption_py.config import config
from disruption_py.core.physics_method.caching import cache_method
from disruption_py.core.physics_method.decorator import physics_method
from disruption_py.core.physics_method.errors import (
    CalculationError,
    DataError,
    FetchDataError,
    MismatchCalculationError,
    NanDataError,
)
from disruption_py.core.physics_method.params import PhysicsMethodParams
from disruption_py.core.utils.math import (
    causal_boxcar_smooth,
    gaussian_fit,
    gaussian_fit_with_fixed_mean,
    interp1,
)
from disruption_py.inout.mds import mdsExceptions
from disruption_py.machine.cmod.efit import CmodEfitMethods
from disruption_py.machine.cmod.thomson import CmodThomsonDensityMeasure
from disruption_py.machine.generic.physics import GenericPhysicsMethods
from disruption_py.machine.tokamak import Tokamak


class CmodPhysicsMethods:
    """
    This class provides methods to retrieve and calculate physics-related data
    for CMOD.
    """

    # pylint: disable=too-many-public-methods

    @staticmethod
    @cache_method
    def _get_active_wire_segments(params: PhysicsMethodParams):
        """
        Retrieve active wire segments from the MDSplus tree.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection and shot info.

        Returns
        -------
        list of tuple
            A list of tuples, where each tuple contains the node path of the
            active segment and its start time. The list is sorted by start time.
        """
        params.data_conn.open_tree(tree_name="pcs")
        root_nid = params.data_conn.get("GetDefaultNid()")
        children_nids = params.data_conn.get(
            'getnci(getnci($, "CHILDREN_NIDS"), "NID_NUMBER")', arguments=root_nid
        )
        children_paths = params.data_conn.get(
            'getnci($, "FULLPATH")', arguments=children_nids
        )

        # Collect active segments and their information
        active_segments = []
        for node_path in children_paths:
            node_path = node_path.strip()
            if node_path.split(".")[-1].startswith("SEG_"):
                is_on = params.get_data(
                    'getnci($, "STATE")', arguments=f"{node_path}:SEG_NUM"
                )
                # 0 represents node being on, 1 represents node being off
                if is_on != 0:
                    continue
                active_segments.append(
                    (
                        node_path,
                        params.get_data(f"{node_path}:start_time", tree_name="pcs"),
                    )
                )

        active_segments.sort(key=lambda n: n[1])
        return active_segments

    @staticmethod
    def _get_ip_parameters(times, ip, magtime, ip_prog, pcstime):
        """
        Calculates actual and programmed current as well as their derivatives
        and difference.

        The time derivatives are useful for discriminating between the ramp up, flattop,
        and ramp down phases.

        Parameters
        ----------
        times : array_like
            Time array for the shot.
        ip : array_like
            Actual plasma current.
        magtime : array_like
            Time array for the plasma current.
        ip_prog : array_like
            Programmed plasma current.
        pcstime : array_like
            Time array for the programmed plasma current.

        Returns
        -------
        ip : array_like
            Actual plasma current.
        dip_dt : array_like
            Time derivative of the actual plasma current.
        dip_smoothed : array_like
            Smoothed time derivative of the actual plasma current.
        ip_prog : array_like
            Programmed plasma current.
        dipprog_dt : array_like
            Time derivative of the programmed plasma current.
        ip_error : array_like
            Difference between the actual and programmed plasma current.

        Original Authors
        ----------------
        - Alex Tinguely
        - Robert Granetz
        - Ryan Sweeney

        Sources
        -------
        - matlab/cmod_matlab/matlab-core/get_Ip_parameters.m
        """
        dip = np.gradient(ip, magtime)
        # Apply 6-point causal boxcar smoothing to dip_dt
        # This introduces a delay of about 0.5 ms
        dip_smoothed = causal_boxcar_smooth(dip, 6)
        dipprog_dt = np.gradient(ip_prog, pcstime)
        ip_prog = interp1(
            pcstime, ip_prog, times, bounds_error=False, fill_value=ip_prog[-1]
        )
        dipprog_dt = interp1(pcstime, dipprog_dt, times, bounds_error=False)
        ip = interp1(magtime, ip, times)
        dip = interp1(magtime, dip, times)
        dip_smoothed = interp1(magtime, dip_smoothed, times)

        ip_error = (np.abs(ip) - np.abs(ip_prog)) * np.sign(ip)
        return {
            "ip": ip,
            "dip_dt": dip,
            "dip_smoothed": dip_smoothed,
            "ip_prog": ip_prog,
            "dipprog_dt": dipprog_dt,
            "ip_error": ip_error,
        }

    @staticmethod
    @physics_method(
        columns=["ip", "dip_dt", "dip_smoothed", "ip_prog", "dipprog_dt", "ip_error"],
        tokamak=Tokamak.CMOD,
    )
    def get_ip_parameters(params: PhysicsMethodParams):
        """
        Calculates actual and programmed current as well as their time derivatives
        and difference.

        The time derivatives are useful for discriminating between the ramp up, flattop,
        and ramp down phases.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing the interpolated Ip parameters, including
            `ip`, `dip_dt`, `dip_smoothed`, `ip_prog`, `dipprog_dt`, and `ip_error`.

        References
        -------
        - original source: [get_Ip_parameters.m](https://github.com/MIT-PSFC/
        disruption-py/blob/matlab/CMOD/matlab-core/get_Ip_parameters.m)
        - pull requests: #[181](https://github.com/MIT-PSFC/disruption-py/pull/181)
        - issues: #[175](https://github.com/MIT-PSFC/disruption-py/issues/175)
        """
        # Automatically generated
        active_segments = CmodPhysicsMethods._get_active_wire_segments(params=params)

        # Default PCS timebase is 1 KHZ
        pcstime = np.array(np.arange(-4, 12.383, 0.001))
        ip_prog = np.full(pcstime.shape, np.nan)

        # For each active segment:
        # 1.) Find the wire for IP control and check if it has non-zero PID gains
        # 2.) IF it does, interpolate IP programming onto the PCS timebase
        # 3.) Clip to the start and stop times of PCS timebase
        for node_path, start in active_segments:
            # Ip wire can be one of 16 but is normally no. 16
            for wire_index in range(16, 0, -1):
                wire_node_name = params.get_data(
                    f"{node_path}:P_{wire_index:02d}:name", tree_name="pcs"
                )
                if wire_node_name == "IP":
                    try:
                        pid_gains = params.get_data(
                            f"{node_path}:P_{wire_index:02d}:pid_gains",
                            tree_name="pcs",
                        )
                        if np.any(pid_gains):
                            signal, sigtime = params.get_data_with_dims(
                                f"{node_path}:P_{wire_index:02d}", tree_name="pcs"
                            )
                            ip_prog_temp = interp1(
                                sigtime,
                                signal,
                                pcstime,
                                bounds_error=False,
                                fill_value=signal[-1],
                            )
                            end = pcstime[
                                np.argmin(np.abs(pcstime - sigtime[-1]) + 0.0001)
                            ]
                            segment_indices = np.where(
                                (pcstime >= start) & (pcstime <= end)
                            )
                            ip_prog[segment_indices] = ip_prog_temp[segment_indices]
                    except mdsExceptions.MdsException as e:
                        params.logger.warning(repr(e))
                        params.logger.opt(exception=True).debug(e)
                    break  # Break out of wire_index loop
        ip, magtime = params.get_data_with_dims(
            r"\ip", tree_name="magnetics"
        )  # [A], [s]
        return CmodPhysicsMethods._get_ip_parameters(
            params.times, ip, magtime, ip_prog, pcstime
        )

    @staticmethod
    def _get_z_parameters(times, z_prog, pcstime, z_error_without_ip, ip, dpcstime):
        """
        Get values of Z_error, Z_prog, and derived signals from plasma control
        system (PCS).

        Z_prog is the programmed vertical position of the plasma current centroid,
        and Z_error is the difference between the actual position and that requested
        (Z_error = Z_cur - Z_prog). Thus, the actual (estimated) position, Z_cur,
        can be calculated. And the vertical velocity, v_z, can be taken from the
        time derivative, and the product z_times_v_z ( = Z_cur * v_z) is also calculated.

        Parameters
        ----------
        times : array_like
            Time array for the shot.
        z_prog : array_like
            Programmed vertical position of the plasma current centroid.
        pcstime : array_like
            Time array for the programmed vertical position of the plasma current
            centroid.
        z_error_without_ip : array_like
            Difference between the actual and programmed vertical position of the
            plasma current centroid.
        ip : array_like
            Actual plasma current.
        dpcstime : array_like
            Time array for the actual plasma current.

        Returns
        -------
        z_error : array_like
            Difference between the actual and programmed vertical position of the
            plasma current centroid.
        z_prog : array_like
            Programmed vertical position of the plasma current centroid.
        z_cur : array_like
            Actual (estimated) vertical position of the plasma current centroid.
        v_z : array_like
            Vertical velocity.
        z_times_v_z : array_like
            Product of the vertical position and vertical velocity.

        Original Authors
        ----------------
        - Alex Tinguely
        - Robert Granetz

        Sources
        -------
        - matlab/cmod_matlab/matlab-core/get_Z_parameters.m

        """
        divsafe_ip = np.where(ip != 0, ip, np.nan)
        z_error = -1 * z_error_without_ip / divsafe_ip  # [m]
        z_prog_dpcs = interp1(pcstime, z_prog, dpcstime)
        z_cur = z_prog_dpcs + z_error  # [m]
        v_z = np.gradient(z_cur, dpcstime)  # m/s
        z_times_v_z = z_cur * v_z  # m^2/s
        z_prog = interp1(pcstime, z_prog, times, "linear", False, z_prog[-1])
        z_error = interp1(dpcstime, z_error, times, "linear", False, z_error[-1])
        z_cur = interp1(dpcstime, z_cur, times, "linear", False, z_cur[-1])
        v_z = interp1(dpcstime, v_z, times, "linear", False, v_z[-1])
        z_times_v_z = interp1(
            dpcstime, z_times_v_z, times, "linear", False, z_times_v_z[-1]
        )
        return {
            "z_error": z_error,
            "z_prog": z_prog,
            "zcur": z_cur,
            "v_z": v_z,
            "z_times_v_z": z_times_v_z,
        }

    @staticmethod
    @physics_method(
        columns=["z_error", "z_prog", "zcur", "v_z", "z_times_v_z"],
        tokamak=Tokamak.CMOD,
    )
    def get_z_parameters(params: PhysicsMethodParams):
        r"""
        Get values of the programmed vertical position of the  plasma current
        centroid $z_\text{prog}$ and the control error $z_\text{error}$ from
        the plasma control system (PCS), then calculate the estimated current centroid
        position $z_\text{cur} = z_\text{prog} + z_\text{error}$, the vertical velocity
        $v_z = \frac{d}{dt}z_\text{cur}$, and the product $z_\text{cur} \cdot v_z$.
        Attempts to return $z_{\text{prog}}$ even if $z_{\text{cur}}$ calculation fails.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing the vertical position parameters, including `z_error`, `z_prog`,
            `zcur`, `v_z`, and `z_times_v_z`.

        References
        -------
        - original source: [get_Z_parameters.m](https://github.com/MIT-PSFC/
        disruption-py/blob/matlab/CMOD/matlab-core/get_Z_parameters.m)
        - pull requests: #[134](https://github.com/MIT-PSFC/disruption-py/pull/134),
          #[136](https://github.com/MIT-PSFC/disruption-py/pull/136),
          #[612](https://github.com/MIT-PSFC/disruption-py/pull/612)
        - issues: #[133](https://github.com/MIT-PSFC/disruption-py/issues/133),
          #[593](https://github.com/MIT-PSFC/disruption-py/issues/593)
        """
        pcstime = np.array(np.arange(-4, 12.383, 0.001))
        dpcstime = pcstime.copy()
        z_prog = np.full(pcstime.shape, np.nan)
        wire_errors = np.full(pcstime.shape, np.nan)
        z_prog_temp = z_prog.copy()
        z_wire_index = -1
        active_wire_segments = CmodPhysicsMethods._get_active_wire_segments(
            params=params
        )

        for node_path, start in active_wire_segments:
            for wire_index in range(1, 17):
                wire_node_name = params.get_data(
                    f"{node_path}:P_{wire_index:02d}:name", tree_name="pcs"
                )
                if wire_node_name == "ZCUR":
                    try:
                        pid_gains = params.get_data(
                            f"{node_path}:P_{wire_index:02d}:pid_gains",
                            tree_name="pcs",
                        )
                        if np.any(pid_gains):
                            signal, sigtime = params.get_data_with_dims(
                                f"{node_path}:P_{wire_index:02d}", tree_name="pcs"
                            )
                            end = sigtime[
                                np.argmin(np.abs(sigtime - pcstime[-1]) + 0.0001)
                            ]
                            z_prog_temp = interp1(
                                sigtime,
                                signal,
                                pcstime,
                                "linear",
                                False,
                                fill_value=signal[-1],
                            )
                            z_wire_index = wire_index
                            segment_indices = [
                                np.where((pcstime >= start) & (pcstime <= end))
                            ]
                            z_prog[segment_indices] = z_prog_temp[segment_indices]
                            break
                    except mdsExceptions.MdsException as e:
                        params.logger.warning(repr(e))
                        params.logger.opt(exception=True).debug(e)
                        continue  # TODO: Consider raising appropriate error
                else:
                    continue
                break
        # Read in A_OUT, which is a 16xN matrix of the errors for *all* 16 wires for
        # *all* of the segments. Note that DPCS time is usually taken at 10kHz.
        # If MDS fetch fails, execution continues with NaN placeholders.
        # Expected result of MDS fetch failure is that z_prog returns, while others are set to NaN
        try:
            wire_errors, dpcstime = params.get_data_with_dims(
                r"\top.hardware.dpcs.signals:a_out", tree_name="hybrid", dim_nums=[1]
            )
        except mdsExceptions.MdsException as e:
            params.logger.warning(repr(e))
            params.logger.opt(exception=True).debug(e)

        # Private methods do not receive params for logging, so
        # handle IndexError raised in private np.gradient call here.
        # At least two points are needed for np.gradient.
        if dpcstime.size < 2:
            params.logger.warning(
                "get_z_parameters: dpcstime.size < 2. Setting to array([np.nan, np.nan])"
            )
            dpcstime = np.full(2, np.nan, dtype=float)

        # Handle edge case of improper shape of A_OUT.
        # Example: Shot 1060621025 stores 1-D array instead of expected 2-D.
        # Also confirm that a ZCUR wire was read.
        z_error_without_ip = np.full(dpcstime.shape, np.nan)
        if wire_errors.ndim != 2:
            params.logger.warning(
                (
                    "get_z_parameters: "
                    f"DPCS A_OUT has unexpected dimension {wire_errors.ndim}; "
                    "Setting z_cur errors to np.nan."
                )
            )
        elif z_wire_index == -1:
            params.logger.warning(
                (
                    "get_z_parameters: Failed to read ZCUR wire. "
                    "Setting z_cur errors to np.nan."
                )
            )
        else:
            z_error_without_factor_and_ip = wire_errors[:, z_wire_index]
            # The value of Z_error we read is not in the units we want. It must be *divided*
            #  by a factor AND *divided* by the plasma current.
            # Also, it turns out that different segments have different factors. So we
            # search through the active segments (determined above), find the factors,
            # and *divide* by the factor only for the times in the active segment (as
            # determined from start_times and stop_times.
            for i, (_, start) in enumerate(active_wire_segments):
                if i == len(active_wire_segments) - 1:
                    end = pcstime[-1]
                else:
                    end = active_wire_segments[i + 1][1]
                # DPCS refers to PCS so we need to open the common ancestor tree, HYBRID
                z_factor = params.get_data(
                    rf"\dpcs::top.seg_{i + 1:02d}:p_{z_wire_index:02d}:predictor:factor",
                    tree_name="hybrid",
                )
                temp_indx = np.where((dpcstime >= start) & (dpcstime <= end))
                z_error_without_ip[temp_indx] = (
                    z_error_without_factor_and_ip[temp_indx] / z_factor
                )  # [A*m]
        # Next we grab ip, which comes from a_in:input_056. This also requires
        # *multiplication* by a factor.
        # NOTE that I can't get the following ip_without_factor to work for shots
        # before 2015.
        # TODO: Try to fix this
        if params.shot_id > 1150101000:
            # Preserve z_prog in case of failed MDSplus reads
            try:
                ip_without_factor = params.get_data(
                    r"\top.hardware.dpcs.signals.a_in:input_056", tree_name="hybrid"
                )
                ip_factor = params.get_data(
                    r"\top.dpcs_config.inputs:input_056:p_to_v_expr",
                    tree_name="hybrid",
                )
                ip = ip_without_factor * ip_factor  # [A]
            except mdsExceptions.MdsException as e:
                params.logger.warning(
                    f"get_z_parameters: {repr(e)}. Setting z_cur errors to NaN."
                )
                params.logger.opt(exception=True).debug(e)
                ip = np.full_like(z_error_without_ip, np.nan)
            # Ensure that z_error has same time base as ip
            if len(ip) != len(dpcstime):
                params.logger.warning(
                    "get_z_parameters: len(ip) != len(dpcstime). "
                    "Setting z_error, ip, and dpcstime to np.nan."
                )
                z_error_without_ip = np.full_like(dpcstime, np.nan)
                ip = np.full_like(dpcstime, np.nan)
        else:
            ip, ip_time = params.get_data_with_dims(
                r"\ip", tree_name="magnetics"
            )  # [A], [s]
            ip = interp1(ip_time, ip, dpcstime)
        return CmodPhysicsMethods._get_z_parameters(
            params.times, z_prog, pcstime, z_error_without_ip, ip, dpcstime
        )

    @staticmethod
    def _get_ohmic_parameters(
        times, v_loop, v_loop_time, li, efittime, dip_smoothed, ip, r0
    ):
        """
        Calculate the ohmic power from the loop voltage, inductive voltage, and
        plasma current.

        Parameters
        ----------
        times : array_like
            The times at which to calculate the ohmic power.
        v_loop : array_like
            The loop voltage.
        v_loop_time : array_like
            The times at which the loop voltage was measured.
        li : array_like
            The plasma's internal inductance from EFIT.
        efittime : array_like
            The EFIT time base.
        dip_smoothed : array_like
            The smoothed time derivative of the measured plasma current.
        ip : array_like
            The plasma current.
        r0 : array_like
            The major radius of the plasma's magnetic axis.

        Returns
        -------
        p_oh : array_like
            The ohmic power.
        v_loop : array_like
            The loop voltage.
        """
        inductance = 4.0 * np.pi * 1.0e-7 * r0 * li / 2.0
        v_loop = interp1(v_loop_time, v_loop, times)
        inductance = interp1(efittime, inductance, times)
        v_inductive = inductance * dip_smoothed
        v_resistive = v_loop - v_inductive
        p_ohm = ip * v_resistive
        # Set negative p_ohm values to 0
        (indices,) = np.where(p_ohm < 0)
        p_ohm[indices] = 0
        return {"p_oh": p_ohm, "v_loop": v_loop}

    @staticmethod
    @physics_method(
        columns=["p_oh", "v_loop"],
        tokamak=Tokamak.CMOD,
    )
    def get_ohmic_parameters(params: PhysicsMethodParams):
        """
        Calculate the ohmic heating power from the loop voltage, inductive voltage, and
        plasma current.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing the loop voltage (`v_loop`) and the ohmic
            heating power (`p_oh`).

        References
        -------
        - original source: [get_P_ohm.m](https://github.com/MIT-PSFC/disruption-py
        /blob/matlab/CMOD/matlab-core/get_P_ohm.m)
        - pull requests: #[367](https://github.com/MIT-PSFC/disruption-py/pull/367)
        """
        try:
            v_loop, v_loop_time = params.get_data_with_dims(
                r"\top.mflux:v0", tree_name="analysis"
            )  # [V], [s]
            # Apply 6-point boxcar smoothing to raw vloop signal.
            # This introduces a delay of around 0.5 ms
            v_loop = causal_boxcar_smooth(v_loop, 6)
        except mdsExceptions.TreeException:
            params.logger.verbose(
                r"v_loop: Failed to get \top.mflux:v0 data. Use \efit_aeqdsk:vloopt instead."
            )
            v_loop, v_loop_time = params.get_data_with_dims(
                r"\efit_aeqdsk:vloopt", tree_name="_efit_tree"
            )  # [V], [s]
        if len(v_loop_time) < 2:
            raise CalculationError(f"v_loop_time length: {len(v_loop_time)}")

        li, efittime = params.get_data_with_dims(
            r"\efit_aeqdsk:ali", tree_name="_efit_tree"
        )  # [dimensionless], [s]
        ip_parameters = CmodPhysicsMethods.get_ip_parameters(params=params)
        r0 = params.get_data(r"\efit_aeqdsk:rmagx/100", tree_name="_efit_tree")  # [m]

        return CmodPhysicsMethods._get_ohmic_parameters(
            params.times,
            v_loop,
            v_loop_time,
            li,
            efittime,
            ip_parameters["dip_smoothed"],
            ip_parameters["ip"],
            r0,
        )

    @staticmethod
    def _get_power(
        times, p_lh, t_lh, p_icrf, t_icrf, p_rad, t_rad, p_ohm, wmhd, efit_time
    ):
        """
        Calculate the input and radiated powers, then calculate the
        radiated fraction and radiation confinement time.

        NOTE: the timebase for the LH power signal does not extend over the full
            time span of the discharge. Therefore, when interpolating the LH power
            signal onto the "timebase" array, the LH signal has to be extrapolated
            with zero values. This is an option in the 'interp1' routine. If the
            extrapolation is not done, then the 'interp1' routine will assign NaN
            (Not-a-Number) values for times outside the LH timebase, and the NaN's
            will propagate into p_input and rad_fraction, which is not desirable.

        Parameters
        ----------
        times : np.ndarray
            The time array for which to calculate the power.
        p_lh : np.ndarray or None
            The power from lower hybrid heating.
        t_lh : np.ndarray or None
            The time array corresponding to lower hybrid heating power.
        p_icrf : np.ndarray or None
            The power from ICRF heating.
        t_icrf : np.ndarray or None
            The time array corresponding to ICRF heating power.
        p_rad : np.ndarray or None
            The radiated power.
        t_rad : np.ndarray or None
            The time array corresponding to radiated power.
        p_ohm : np.ndarray
            The ohmic heating power.
        wmhd : np.ndarray
            The total plasma energy.
        efit_time : np.ndarray
            The EFIT time base.

        Returns
        -------
        dict
            A dictionary containing the calculated power values, including
            "p_rad", "dprad_dt", "p_lh", "p_icrf", "p_input", "radiated_fraction", and "tau_rad".

        References
        ----------
        - pull requests [#367](https://github.com/MIT-PSFC/disruption-py/pull/367),
          [#610](https://github.com/MIT-PSFC/disruption-py/pull/610)

        """
        if p_lh is not None and isinstance(t_lh, np.ndarray) and t_lh.size > 1:
            p_lh = interp1(t_lh, p_lh * 1.0e3, times, fill_value=0)  # [kW] -> [W]
        else:
            p_lh = np.zeros(len(times))

        if p_icrf is not None and isinstance(t_icrf, np.ndarray) and t_icrf.size > 1:
            p_icrf = interp1(t_icrf, p_icrf * 1.0e6, times, fill_value=0)  # [MW] -> [W]
        else:
            p_icrf = np.zeros(len(times))

        if (
            t_rad is None
            or p_rad is None
            or not isinstance(t_rad, np.ndarray)
            or len(t_rad) <= 1
        ):
            p_rad = np.full(len(times), np.nan)
            dprad = p_rad.copy()
        else:
            p_rad = p_rad * 1.0e3  # [kW] -> [W]
            p_rad = p_rad * 4.5  # Factor of 4.5 comes from cross-calibration with
            # 2pi_foil during flattop times of non-disruptive
            # shots, excluding times for
            # which p_rad (uncalibrated) <= 1.e5 W
            dprad = np.gradient(p_rad, t_rad)
            p_rad = interp1(t_rad, p_rad, times, fill_value=0)
            dprad = interp1(t_rad, dprad, times)

        # Replace nans with zeros in p_ohm
        np.nan_to_num(p_ohm, copy=False, nan=0.0)

        # Negative energy and injected or radiated power values are nonphysical
        # Negative Ohmic power values are set to 0
        # See _get_ohmic_parameters and (https://github.com/MIT-PSFC/disruption-py/pull/416)
        p_lh[p_lh < 0] = np.nan
        p_icrf[p_icrf < 0] = np.nan
        p_rad[p_rad < 0] = np.nan
        wmhd[wmhd < 0] = np.nan

        # Calculate radiated fraction
        p_input = p_ohm + p_lh + p_icrf
        rad_fraction = p_rad / p_input
        rad_fraction[rad_fraction == np.inf] = np.nan

        # Calculate radiation confinement time
        wmhd = interp1(efit_time, wmhd, times)
        tau_rad = wmhd / np.where(p_rad != 0, p_rad, np.nan)
        return {
            "p_rad": p_rad,
            "dprad_dt": dprad,
            "p_lh": p_lh,
            "p_icrf": p_icrf,
            "p_input": p_input,
            "radiated_fraction": rad_fraction,
            "tau_rad": tau_rad,
        }

    @staticmethod
    @physics_method(
        columns=[
            "p_rad",
            "dprad_dt",
            "p_lh",
            "p_icrf",
            "p_input",
            "radiated_fraction",
            "tau_rad",
        ],
        tokamak=Tokamak.CMOD,
    )
    def get_power(params: PhysicsMethodParams):
        r"""
        Get the lower hybrid heating, ion cyclotron resonant heating,
        and the radiated powers, then calculate the total input power,
        radiated fraction, and radiation confinement time.

        The total input power, the radiated fractions, and the radiation
        confinement time are defined as:
        $$
        p_\text{input} = p_\text{ohmic} + p_\text{lh} + p_\text{icrf}
        $$
        $$
        f_\text{rad} = \frac{p_\text{rad}}{p_\text{input}}
        $$
        $$
        \tau_\text{rad} = \frac{W_\text{mhd}}{p_\text{rad}}
        $$

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing the calculated power values, including
            `p_rad`, `dprad_dt`, `p_lh`, `p_icrf`, `p_input`, `radiated_fraction`, and `tau_rad`.

        References
        -------
        - original source: [get_power.m](https://github.com/MIT-PSFC/disruption-py
        /blob/matlab/CMOD/matlab-core/get_power.m)
        - pull requests: #[62](https://github.com/MIT-PSFC/disruption-py/pull/62),
          #[367](https://github.com/MIT-PSFC/disruption-py/pull/367),
          #[612](https://github.com/MIT-PSFC/disruption-py/pull/612)
        - issues: #[593](https://github.com/MIT-PSFC/disruption-py/issues/593)
        """
        # Get LH power, ICRF power, radiated power, and respective time bases
        # Data source of LH, ICRF, and radiated power:
        # - p_lh: `\lh::top.results.netpow` [kW]
        # - p_icrf: `\rf::top.antenna.results.pwr_net_tot` [MW]
        # - p_rad: `\spectroscopy::top.bolometer.twopi_diode` [kW]
        values = ["lh", "icrf", "rad"]
        trees = ["lh", "rf", "spectroscopy"]
        nodes = [r"\top.results:netpow", r"\rf_power_net", r"\twopi_diode"]
        kwa = {}
        for val, tree, node in zip(values, trees, nodes):
            p = f"p_{val}"
            t = f"t_{val}"
            try:
                kwa[p], kwa[t] = params.get_data_with_dims(node, tree_name=tree)
                if kwa[p].shape != kwa[t].shape:
                    params.logger.warning(
                        f"get_power: {p} has different shape than {t}: "
                        f"{kwa[p].shape} vs. {kwa[t].shape}. "
                        f"Setting {p} and {t} to np.nan."
                    )
                    kwa[p] = np.full_like(params.times, np.nan)
                    kwa[t] = np.full_like(params.times, np.nan)
            except (mdsExceptions.TreeFOPENR, mdsExceptions.TreeNNF):
                kwa[p], kwa[t] = None, None
        # Ohmic power
        try:
            result = CmodPhysicsMethods.get_ohmic_parameters(params=params)
            kwa["p_ohm"] = result["p_oh"]  # [W]
        except mdsExceptions.TreeException:
            kwa["p_ohm"] = np.full(len(params.times), np.nan)
        # Plasma magnetic energy, and respective time base
        kwa["wmhd"], kwa["efit_time"] = params.get_data_with_dims(
            r"\efit_aeqdsk:wplasm", tree_name="_efit_tree"
        )  # [J], [s]
        return CmodPhysicsMethods._get_power(params.times, **kwa)

    @staticmethod
    def _get_kappa_area(times, aminor, area, a_times):
        """
        Calculate and interpolate kappa_area

        Parameters
        ----------
        times : np.ndarray
            The time array for which to calculate the kappa_area.
        aminor : np.ndarray
            The minor radius values.
        area : np.ndarray
            The area values.
        a_times : np.ndarray
            The time array corresponding to the area values.

        Returns
        -------
        dict
            A dictionary containing the kappa_area.
        """
        return {"kappa_area": interp1(a_times, area / (np.pi * aminor**2), times)}

    @staticmethod
    @physics_method(columns=["kappa_area"], tokamak=Tokamak.CMOD)
    def get_kappa_area(params: PhysicsMethodParams):
        r"""
        Retrieve and calculate the plasma's ellipticity (kappa, also known as
        the elongation) using its area and minor radius. It is defined as:

        $$
        \kappa_{area} = \frac{A}{\pi a^2}
        $$

        where $A$ is the plasma cross-sectional area and $a$ is the minor radius.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing the calculated `kappa_area`.

        References:
        -------
        - original source: [get_kappa_area.m](https://github.com/MIT-PSFC/disruption-py/
        blob/matlab/CMOD/matlab-core/get_kappa_area.m)
        """
        aminor = params.get_data(
            r"\efit_aeqdsk:aout/100", tree_name="_efit_tree"
        )  # [m]
        area = params.get_data(
            r"\efit_aeqdsk:areao/1e4", tree_name="_efit_tree"
        )  # [m^2]
        times = params.get_data(r"\efit_aeqdsk:time", tree_name="_efit_tree")  # [s]

        aminor[aminor <= 0] = 0.001  # make sure aminor is not 0 or less than 0
        # make sure area is not 0 or less than 0
        area[area <= 0] = 3.14 * 0.001**2
        return CmodPhysicsMethods._get_kappa_area(params.times, aminor, area, times)

    @staticmethod
    def _get_rotation_velocity(times, intensity, time, vel, hirextime):
        """
        Uses spectroscopy graphs of ionized (to hydrogen and helium levels) Argon
        to calculate velocity. Because of the heat profile of the plasma, suitable
        measurements are only found near the center.
        """
        v_0 = np.full(len(time), np.nan)
        # Check that the argon intensity pulse has a minimum count and duration
        # threshold
        valid_indices = np.where(intensity > 1000 & intensity < 10000)
        # Matlab code just multiplies by time delta but that doesn't work in the
        # case where we have different time deltas. Instead we sum the time deltas
        # for all valid indices to check the total duration
        if np.sum(time[valid_indices + 1] - time[valid_indices]) >= 0.2:
            v_0 = interp1(hirextime, vel, time)
            # TODO: Determine better threshold
            v_0[np.where(abs(v_0) > 200)] = np.nan
            v_0 *= 1000.0
        v_0 = interp1(time, v_0, times)
        return {"v_0": v_0}

    @staticmethod
    @physics_method(columns=["bt"], tokamak=Tokamak.CMOD)
    def get_btor(params: PhysicsMethodParams):
        """
        Get the toroidal magnetic field.

        The field is fetched from the magnetics tree, baseline-subtracted, and
        interpolated onto the requested timebase. Its sign is preserved.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the MDSplus connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing the toroidal magnetic field (`bt`) [T].

        References
        -------
        - original source: [get_n_equal_1_amplitude.m](https://github.com/MIT-PSFC/disruption-py/
        blob/matlab/CMOD/matlab-core/get_n_equal_1_amplitude.m)
        - pull requests: #[562](https://github.com/MIT-PSFC/disruption-py/pull/562)
        """
        btor, t_mag = params.get_data_with_dims(
            r"\btor", tree_name="magnetics"
        )  # [T], [s]
        # Toroidal power supply takes time to turn on, from ~ -1.8 and should be
        # on by t=-1. So pick the time before that to calculate baseline
        (baseline_indices,) = np.where(t_mag <= -1.8)
        btor = btor - np.mean(btor[baseline_indices])
        return {"bt": interp1(t_mag, btor, params.times)}

    @staticmethod
    @physics_method(
        columns=["n_equal_1_mode", "n_equal_1_normalized", "n_equal_1_phase"],
        tokamak=Tokamak.CMOD,
    )
    def get_n_equal_1_amplitude(params: PhysicsMethodParams):
        """
        Calculate *n*=1 amplitude and phase.

        This method uses the four BP13 Bp sensors near the midplane on the outboard
        vessel wall. The calculation is done by using a least squares fit to an
        expansion in terms of *n*=0 & 1 toroidal harmonics. The BP13 sensors are
        part of the set used for plasma control and equilibrium reconstruction,
        and their signals have been analog integrated (units: tesla), so they
        don't have to be numerically integrated. These four sensors were working
        well in 2014, 2015, and 2016. I looked at our locked mode MGI run on
        1150605, and the different applied A-coil phasings do indeed show up on
        the *n*=1 signal. The toroidal field is obtained from `get_btor`.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing the calculated n=1 mode amplitude (`n_equal_1_mode`)
            and phase (`n_equal_1_phase`), and the n=1 mode amplitude normalized to the
            toroidal field strength (`n_equal_1_normalized`).

        References
        -------
        - original source: [get_n_equal_1_amplitude.m](https://github.com/MIT-PSFC/disruption-py/
        blob/matlab/CMOD/matlab-core/get_n_equal_1_amplitude.m)
        - pull requests: #[460](https://github.com/MIT-PSFC/disruption-py/pull/460), #[562](https:
        //github.com/MIT-PSFC/disruption-py/pull/562)
        - issues: #[211](https://github.com/MIT-PSFC/disruption-py/issues/211)
        """
        # These sensors are placed toroidally around the machine. Letters refer to
        # the 2 ports the sensors were placed between.
        bp13_names = ["BP13_BC", "BP13_DE", "BP13_GH", "BP13_JK"]
        bp13_signals = []
        # Create the 'design' matrix ('A') for the linear system of equations:
        # Bp(phi) = A1 + A2*sin(phi) + A3*cos(phi)
        a = []

        path = r"\mag_bp_coils."
        bp_node_names = params.get_data(f"{path}nodename", tree_name="magnetics")
        phi = params.get_data(f"{path}phi", tree_name="magnetics")  # [degree]
        btor_pickup_coeffs = params.get_data(
            f"{path}btor_pickup", tree_name="magnetics"
        )  # [dimensionless]
        _, bp13_indices, _ = np.intersect1d(
            bp_node_names, bp13_names, return_indices=True
        )
        bp13_phi = phi[bp13_indices] + 360  # INFO
        bp13_btor_pickup_coeffs = btor_pickup_coeffs[bp13_indices]
        # Baseline-subtracted toroidal field on the requested timebase, (Before PR#562 it used to
        # remove the btor pickup from each sensor and to normalize the n=1 mode)
        bt = CmodPhysicsMethods.get_btor(params=params)["bt"]  # [T]
        path = r"\mag_bp_coils.signals."
        # For each sensor:
        # 1. Subtract baseline offset
        # 2. Interpolate bp onto shot timebase
        # 3. Subtract btor pickup

        for i, bp13_name in enumerate(bp13_names):
            try:
                signal, t_signal = params.get_data_with_dims(
                    path + bp13_name, tree_name="magnetics"
                )  # [T], [s]
            # Sensor not available, skip
            except mdsExceptions.MdsException:
                continue
            if len(signal) == 1:
                continue

            # Toroidal power supply takes time to turn on, from ~ -1.8 and should be
            # on by t=-1. So pick the time before that to calculate baseline
            (baseline_indices,) = np.where(t_signal <= -1.8)
            signal = signal - np.mean(signal[baseline_indices])
            signal = interp1(t_signal, signal, params.times)
            signal = signal - bp13_btor_pickup_coeffs[i] * bt
            # Check if the signal's magnitude is >1T; if so consider this sensor as broken
            if np.mean(abs(signal)) > 1:
                continue
            bp13_signals.append(signal)
            a_row = [
                1,
                np.sin(bp13_phi[i] * np.pi / 180),
                np.cos(bp13_phi[i] * np.pi / 180),
            ]
            a.append(a_row)

        # TODO: Examine edge case behavior of sign
        polarity = np.sign(np.nanmean(bt))
        btor_magnitude = bt * polarity

        n_sensors = len(bp13_signals)
        if n_sensors == 3:
            # Log warning if there are only 3 available sensors.
            params.logger.warning(
                "get_n_equal_1_amplitude: "
                "{n} of 4 BP13 sensors are available for calculating the n=1 mode.",
                n=n_sensors,
            )
        elif n_sensors < 3:
            # Can't calculate n=1 mode if there are less than 3 available sensors
            params.logger.warning(
                "get_n_equal_1_amplitude: "
                "Not enough sensors to calculate the n=1 mode ({n} of 4 available).",
                n=n_sensors,
            )
            return {
                "n_equal_1_mode": [np.nan],
                "n_equal_1_normalized": [np.nan],
                "n_equal_1_phase": [np.nan],
            }
        bp13_signals = np.array(bp13_signals)
        a = np.array(a)

        # Compute the least squares fit
        coeffs = np.matmul(np.linalg.pinv(a), bp13_signals)
        # The n=1 amplitude at each time is sqrt(A2^2 + A3^2)
        # The n=1 phase at each time is arctan(-A2/A3), using complex number
        # phasor formalism, exp(i(phi - delta))
        n_equal_1_amplitude = np.sqrt(coeffs[1, :] ** 2 + coeffs[2, :] ** 2)
        n_equal_1_phase = np.arctan2(-coeffs[1, :], coeffs[2, :])
        n_equal_1_normalized = n_equal_1_amplitude / btor_magnitude
        # INFO: Debugging purpose block of code at end of matlab file
        # INFO: n_equal_1_amplitude vs n_equal_1_mode
        return {
            "n_equal_1_mode": n_equal_1_amplitude,
            "n_equal_1_normalized": n_equal_1_normalized,
            "n_equal_1_phase": n_equal_1_phase,
        }

    @staticmethod
    def _get_densities(times, n_e, t_n, ip, t_ip, a_minor, t_a):
        """
        Calculate electron density, its time derivative, and the Greenwald fraction.

        Parameters
        ----------
        times : array_like
            Time points at which to interpolate the densities.
        n_e : array_like
            Electron density values.
        t_n : array_like
            Corresponding time values for electron density.
        ip : array_like
            Plasma current values.
        t_ip : array_like
            Corresponding time values for plasma current.
        a_minor : array_like
            Minor radius values.
        t_a : array_like
            Corresponding time values for minor radius.

        Returns
        -------
        dict
            A dictionary containing interpolated electron density (`n_e`),
            its time derivative (`dn_dt`), and the Greenwald fraction (`greenwald_fraction`).
        """
        if len(n_e) != len(t_n):
            raise MismatchCalculationError(
                f"len(n_e) = {len(n_e)} vs. len(t_n) = {len(t_n)}"
            )
        # get the gradient of n_E
        dn_dt = np.gradient(n_e, t_n)
        n_e = interp1(t_n, n_e, times)
        dn_dt = interp1(t_n, dn_dt, times)
        ip = -ip / 1e6  # Convert from A to MA and take positive value
        ip = interp1(t_ip, ip, times)
        a_minor = interp1(t_a, a_minor, times, bounds_error=False, fill_value=np.nan)
        # make sure aminor is not 0 or less than 0
        a_minor[a_minor <= 0] = 0.001
        n_g = abs(ip) / (np.pi * a_minor**2) * 1e20  # Greenwald density in m ^-3
        g_f = n_e / n_g
        return {"n_e": n_e, "dn_dt": dn_dt, "greenwald_fraction": g_f}

    @staticmethod
    @physics_method(
        columns=["n_e", "dn_dt", "greenwald_fraction"],
        tokamak=Tokamak.CMOD,
    )
    def get_densities(params: PhysicsMethodParams):
        r"""
        Calculate electron density, its time derivative, and the Greenwald fraction.

        The Greenwald fraction is the ratio of the measured electron density $n_e$ and
        the Greenwald density limit $n_G$ defined as [^1]:

        $$
        n_G = \frac{I_p}{\pi a^2}
        $$

        where $n_G$ is given in $10^{20} m^{-3}$ and $I_p$ is in MA.

        [^1]: https://wiki.fusion.ciemat.es/wiki/Greenwald_limit

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing electron density (`n_e`), its gradient (`dn_dt`),
            and the Greenwald fraction (`greenwald_fraction`).

        References
        -------
        - original source: [get_densities.m](https://github.com/MIT-PSFC/disruption-py/blob/
        matlab/CMOD/matlab-core/get_densities.m)
        """
        # Line-integrated density
        n_e, t_n = params.get_data_with_dims(
            r".tci.results:nl_04", tree_name="electrons"
        )  # [m^-3], [s]
        # Divide by chord length of ~0.6m to get line averaged density.
        # For future refernce, chord length is stored in
        # .01*\analysis::efit_aeqdsk:rco2v[3,*]
        n_e = np.squeeze(n_e) / 0.6
        ip, t_ip = params.get_data_with_dims(r"\ip", tree_name="magnetics")  # [A], [s]
        a_minor, t_a = params.get_data_with_dims(
            r"\efit_aeqdsk:aout/100", tree_name="_efit_tree"
        )  # [m], [s]

        return CmodPhysicsMethods._get_densities(
            params.times, n_e, t_n, ip, t_ip, a_minor, t_a
        )

    @staticmethod
    def _get_efc_current(times, iefc, t_iefc):
        """
        Interpolate EFC current values at specified times.

        Parameters
        ----------
        times : array_like
            Time points at which to interpolate the EFC current.
        iefc : array_like
            EFC current values.
        t_iefc : array_like
            Corresponding time values for EFC current.

        Returns
        -------
        dict
            A dictionary containing interpolated EFC current.
        """
        return {"i_efc": interp1(t_iefc, iefc, times, "linear")}

    @staticmethod
    @physics_method(columns=["i_efc"], tokamak=Tokamak.CMOD)
    def get_efc_current(params: PhysicsMethodParams):
        """
        Retrieve the error field correction (EFC) current for a given shot.

        Parameters
        ----------
        params : PhysicsMethodParams
            Parameters containing data connection and shot information.

        Returns
        -------
        dict
            A dictionary containing the EFC current (`i_efc`).

        References
        -------
        - original source: [get_efc_current.m](https://github.com/MIT-PSFC/disruption-py/
        blob/matlab/CMOD/matlab-core/get_efc_current.m)
        """
        iefc, t_iefc = params.get_data_with_dims(
            r"\efc:u_bus_r_cur", tree_name="engineering"
        )  # [A], [s]
        return CmodPhysicsMethods._get_efc_current(params.times, iefc, t_iefc)

    @staticmethod
    def _get_ts_parameters(times, ts_data, ts_time, ts_z, ts_error, z_sorted=False):
        """
        Calculate the Thomson scattering temperature width parameters.

        Parameters
        ----------
        times : array_like
            Time points at which to interpolate the temperature width.
        ts_data : array_like
            2D array of Thomson scattering temperature data.
        ts_time : array_like
            Corresponding time values for the temperature data.
        ts_z : array_like
            Vertical coordinate values corresponding to the temperature data.
        ts_error: array_like
            2D array of Thomson scattering temperature error data.
        z_sorted : bool, optional
            If True, assumes `ts_z` is already sorted. Default is False.

        Returns
        -------
        dict
            A dictionary containing the temperature width (`te_width`).
        """
        # sort z array
        if not z_sorted:
            idx = np.argsort(ts_z)
            ts_z = ts_z[idx]
            ts_data = ts_data[idx]
            ts_error = ts_error[idx]
        # init output
        te_hwm = np.full(len(ts_time), np.nan)
        # select valid times
        (valid_times,) = np.where(ts_time > 0)
        # zero out nan values
        ts_data = np.nan_to_num(ts_data, copy=False, nan=0)
        # for each valid time
        for idx in valid_times:
            # select non-zero indices
            y = ts_data[:, idx]
            y_error = ts_error[:, idx]
            (ok_indices,) = np.where(y != 0)
            # skip if not enough points
            if len(ok_indices) < 3:
                continue
            # working arrays
            y = y[ok_indices]
            z = ts_z[ok_indices]
            y_error = y_error[ok_indices]
            # initial guess
            i = y.argmax()
            guess = [y[i], z[i], (z.max() - z.min()) / 3]
            # actual fit
            try:
                _, pmean, psigma = gaussian_fit(
                    z, y, guess, sigma=y_error, absolute_sigma=True
                )
            except RuntimeError as exc:
                if str(exc).startswith("Optimal parameters not found"):
                    continue
                raise exc
            # reject points with unphysical mean
            if pmean < -0.35 or pmean > 0.35:
                continue
            # store output
            te_hwm[idx] = np.abs(psigma)
        # rescale from sigma to HWHM
        # https://en.wikipedia.org/wiki/Full_width_at_half_maximum
        te_hwm *= np.sqrt(2 * np.log(2))
        # reject points with unphysical HWHM
        (bad_indices,) = np.where(te_hwm > 0.35)
        te_hwm[bad_indices] = np.nan
        # time interpolation
        te_hwm = interp1(ts_time, te_hwm, times)
        return {"te_width": te_hwm}

    @staticmethod
    @physics_method(columns=["te_width"], tokamak=Tokamak.CMOD)
    def get_ts_parameters(params: PhysicsMethodParams):
        """
        Retrieve the electron temperature signals from the Thomson scattering (TS)
        diagnostics, then calculate the half-width at half-maximum of the Gaussian
        fit to the profile.

        Parameters
        ----------
        params : PhysicsMethodParams
            Parameters containing data connection and shot information.

        Returns
        -------
        dict
            A dictionary containing the electron temperature profile width (`te_width`).

        References
        -------
        - original source: [get_TS_data_cmod.m](https://github.com/MIT-PSFC/disruption-py/
        blob/matlab/CMOD/matlab-core/get_TS_data_cmod.m)
        - pull requests: #[107](https://github.com/MIT-PSFC/disruption-py/
        pull/107), #[402](https://github.com/MIT-PSFC/disruption-py/pull/402)
        - issues: #[383](https://github.com/MIT-PSFC/disruption-py/issues/383)
        """
        # TODO: Gaussian vs parabolic fit for te profile

        # Read in Thomson core temperature data, which is a 2-D array, with the
        # dependent dimensions being time and z (vertical coordinate)
        node_path = ".yag_new.results.profiles"

        ts_data, ts_time = params.get_data_with_dims(
            f"{node_path}:te_rz", tree_name="electrons"
        )  # [keV], [s]
        ts_z = params.get_data(f"{node_path}:z_sorted", tree_name="electrons")  # [m]
        ts_error = params.get_data(
            f"{node_path}:te_err", tree_name="electrons"
        )  # [keV]

        return CmodPhysicsMethods._get_ts_parameters(
            params.times, ts_data, ts_time, ts_z, ts_error
        )

    @staticmethod
    def _get_peaking_factors(times, ts_time, ts_te, ts_ne, ts_z, efit_time, bminor, z0):
        """
        Calculate Te, ne, and pressure peaking factors given Thomson Scattering
        Te and ne measurements.

        Because the TS chords have uneven spacings, measurements are first interpolated
        to an array of equally spaced vertical positions and then used to calculate
        the peaking factors.

        Parameters:
        ----------
        times : array_like
            Requested time basis
        ts_time : array_like
            Time basis of the Thomson Scattering diagnostic
        ts_te : array_like
            Core and edge Te measurements from TS
        ts_ne : array_like
            Core and edge ne measurements from TS
        ts_z : array_like
            Vertical position of the core and edge TS chords
        efit_time : array_like
            Time basis of '_efit_tree'
        bminor : array_like
            Vertical minor radius from EFIT
        z0 : array_like
            Vertical position of the magnetic axis from EFIT

        Returns:
        ----------
        DataFrame of ne_peaking, Te_peaking, and pressure_peaking

        References:
        ----------
        - https://github.com/MIT-PSFC/disruption-py/blob
          /matlab/CMOD/matlab-core/get_peaking_factor_cmod.m
        - https://github.com/MIT-PSFC/disruption-py/issues/210
        - https://github.com/MIT-PSFC/disruption-py/pull/216
        - https://github.com/MIT-PSFC/disruption-py/pull/268

        Last major update by: William Wei on 8/19/2024

        """
        # Calculate ts_pressure
        ts_pressure = ts_te * ts_ne * 1.38e-23
        # Interpolate EFIT signals to TS time basis
        bminor = interp1(efit_time, bminor, ts_time)
        z0 = interp1(efit_time, z0, ts_time)

        # Calculate Te, ne, & pressure peaking factors
        te_pf = np.full(len(ts_time), np.nan)
        ne_pf = np.full(len(ts_time), np.nan)
        pressure_pf = np.full(len(ts_time), np.nan)
        (itimes,) = np.where((ts_time > 0) & (ts_time < times[-1]))
        for itime in itimes:
            ts_te_arr = ts_te[:, itime]
            ts_ne_arr = ts_ne[:, itime]
            ts_pressure_arr = ts_pressure[:, itime]
            # This gives identical results using either ts_te_arr or ts_ne_arr
            (indx,) = np.where(ts_ne_arr > 0)
            if len(indx) < 10:
                continue
            ts_te_arr = ts_te_arr[indx]
            ts_ne_arr = ts_ne_arr[indx]
            ts_pressure_arr = ts_pressure_arr[indx]
            ts_z_arr = ts_z[indx]
            sorted_indx = np.argsort(ts_z_arr)
            ts_z_arr = ts_z_arr[sorted_indx]
            ts_te_arr = ts_te_arr[sorted_indx]
            ts_ne_arr = ts_ne_arr[sorted_indx]
            ts_pressure_arr = ts_pressure_arr[sorted_indx]
            # Create equal-spacing array of ts_z_arr and interpolate TS profile on it
            # Skip if there's no EFIT zmagx data
            if np.isnan(z0[itime]):
                continue
            z_arr_equal_spacing = np.linspace(z0[itime], ts_z_arr[-1], len(ts_z_arr))
            te_arr_equal_spacing = interp1(ts_z_arr, ts_te_arr, z_arr_equal_spacing)
            ne_arr_equal_spacing = interp1(ts_z_arr, ts_ne_arr, z_arr_equal_spacing)
            pressure_arr_equal_spacing = interp1(
                ts_z_arr, ts_pressure_arr, z_arr_equal_spacing
            )
            # Calculate peaking factors
            (core_index,) = np.where(
                np.array((z_arr_equal_spacing - z0[itime]) < 0.2 * abs(bminor[itime]))
            )
            if len(core_index) < 2:
                continue
            te_pf[itime] = np.mean(te_arr_equal_spacing[core_index]) / np.mean(
                te_arr_equal_spacing
            )
            ne_pf[itime] = np.mean(ne_arr_equal_spacing[core_index]) / np.mean(
                ne_arr_equal_spacing
            )
            pressure_pf[itime] = np.mean(
                pressure_arr_equal_spacing[core_index]
            ) / np.mean(pressure_arr_equal_spacing)

        # Interpolate peaking factors to the requested time basis
        ne_pf = interp1(ts_time, ne_pf, times, "linear")
        te_pf = interp1(ts_time, te_pf, times, "linear")
        pressure_pf = interp1(ts_time, pressure_pf, times, "linear")
        return {
            "ne_peaking": ne_pf,
            "te_peaking": te_pf,
            "pressure_peaking": pressure_pf,
        }

    @staticmethod
    @physics_method(
        columns=["ne_peaking", "te_peaking", "pressure_peaking"],
        tokamak=Tokamak.CMOD,
    )
    def get_peaking_factors(params: PhysicsMethodParams):
        """
        Calculate peaking factors for electron density, electron temperature, and
        pressure from Thomson Scattering measurements

        Because the TS chords have uneven spacings, measurements are first interpolated
        to an array of equally spaced vertical positions and then used to calculate
        the peaking factors.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing peaking factors for electron density (`ne_peaking`),
            temperature (`te_peaking`), and pressure (`pressure_peaking`).

        References
        -------
        - original source: [get_peaking_factor_cmod.m](https://github.com/MIT-PSFC/
        disruption-py/blob/matlab/CMOD/matlab-core/get_peaking_factor_cmod.m)
        - pull requests: #[216](https://github.com/MIT-PSFC/disruption-py/pull/216),
          #[225](https://github.com/MIT-PSFC/disruption-py/pull/225),
          #[268](https://github.com/MIT-PSFC/disruption-py/pull/268),
          #[612](https://github.com/MIT-PSFC/disruption-py/pull/612)
        - issues: #[210](https://github.com/MIT-PSFC/disruption-py/issues/210),
          #[593](https://github.com/MIT-PSFC/disruption-py/issues/593)
        """
        use_ts_tci_calibration = False
        # Ignore shots on the blacklist
        if CmodPhysicsMethods._is_on_ts_blacklist(params):
            raise CalculationError("Shot is on blacklist")
        # Fetch data
        # Get EFIT geometry data
        z0 = params.get_data(r"\efit_aeqdsk:zmagx/100", tree_name="_efit_tree")  # [m]
        kappa = params.get_data(
            r"\efit_aeqdsk:kappa", tree_name="_efit_tree"
        )  # [dimensionless]
        aminor, efit_time = params.get_data_with_dims(
            r"\efit_aeqdsk:aout/100", tree_name="_efit_tree"
        )  # [m], [s]
        bminor = aminor * kappa

        # Get Te data and TS time basis
        node_ext = ".yag_new.results.profiles"
        ts_te_core, ts_time = params.get_data_with_dims(
            f"{node_ext}:te_rz", tree_name="electrons"
        )  # [keV], [s]
        ts_te_core = ts_te_core * 1000  # [keV] -> [eV]
        ts_te_edge = params.get_data(r"\ts_te")  # [eV]
        ts_te = None
        ts_ne = None
        # Ensure equal number of edge and core time points before concatenation
        if len(ts_time) != ts_te_edge.shape[1]:
            params.logger.warning(
                f"get_peaking_factors: "
                f"len(ts_time) = {len(ts_time)} vs. ts_te_edge.shape[1] = {ts_te_edge.shape[1]}. "
                f"Setting ts_te to np.nan."
            )
            ts_te = np.full(
                (ts_te_core.shape[0] + ts_te_edge.shape[0], len(ts_time)), np.nan
            )
        else:
            ts_te = np.concatenate((ts_te_core, ts_te_edge)) * 11600  # [eV] -> [K]

        # Get ne data
        ts_ne_core = params.get_data(
            f"{node_ext}:ne_rz", tree_name="electrons"
        )  # [m^-3]
        ts_ne_edge = params.get_data(r"\ts_ne")  # [m^-3]
        # Ensure equal number of edge and core time points before concatenation
        if len(ts_time) != ts_ne_edge.shape[1] or len(ts_time) != ts_ne_core.shape[1]:
            params.logger.warning(
                (
                    "get_peaking_factors: "
                    f"len(ts_time) = {len(ts_time)}, "
                    f"ts_ne_edge.shape[1] = {ts_ne_edge.shape[1]}, "
                    f"ts_ne_core.shape[1] = {ts_ne_core.shape[1]}. "
                    "Setting ts_ne to np.nan."
                )
            )
            ts_ne = np.full(
                (ts_ne_core.shape[0] + ts_ne_edge.shape[0], len(ts_time)), np.nan
            )
        else:
            ts_ne = np.concatenate((ts_ne_core, ts_ne_edge))

        # Get TS chord positions
        ts_z_core = params.get_data(
            f"{node_ext}:z_sorted", tree_name="electrons"
        )  # [m]
        ts_z_edge = params.get_data(r"\fiber_z", tree_name="electrons")  # [m]
        ts_z = np.concatenate((ts_z_core, ts_z_edge))
        # Make sure that there are equal numbers of edge position and edge temperature points
        if len(ts_z_edge) != ts_te_edge.shape[0]:
            raise MismatchCalculationError(
                f"len(ts_z_edge) = {len(ts_z_edge)} vs. ts_te_edge.shape[0] = {ts_te_edge.shape[0]}"
            )

        # Calibrate ts_ne using TCI -- slow
        if use_ts_tci_calibration:
            # This shouldn't affect ne_PF (except if calib is not between 0.5 & 1.5)
            # because we're just multiplying ne by a constant
            nl_ts1, nl_ts2, nl_tci1, nl_tci2, _, _ = (
                CmodThomsonDensityMeasure.compare_ts_tci(params)
            )
            if np.mean(nl_ts1) != 1e32 and np.mean(nl_ts2) != 1e32:
                nl_tci = np.concatenate((nl_tci1, nl_tci2))
                nl_ts = np.concatenate((nl_ts1 + nl_ts2))
                calib = np.mean(nl_tci) / np.mean(nl_ts)
            elif np.mean(nl_ts1) != 1e32 and np.mean(nl_ts2) == 1e32:
                calib = np.mean(nl_tci1) / np.mean(nl_ts1)
            elif np.mean(nl_ts1) == 1e32 and np.mean(nl_ts2) != 1e32:
                calib = np.mean(nl_tci2) / np.mean(nl_ts2)
            else:
                calib = np.nan

            if 0.5 < calib < 1.5:
                ts_ne *= calib
            else:
                raise CalculationError(
                    "Density calibration error exceeds acceptable range"
                )

        return CmodPhysicsMethods._get_peaking_factors(
            params.times, ts_time, ts_te, ts_ne, ts_z, efit_time, bminor, z0
        )

    # PLOTTING CODE TO REMOVE: params as first argument
    @staticmethod
    def _get_te_profile_params_ece(
        params,
        times,
        te,
        te_time,
        ece_radii,
        ece_radii_time,
        te0,
        efit_time,
        r0,
        aminor,
        btor,
        t_mag,
        lh_power,
        lh_time,
        n_e,
    ):
        """
        Calculates Te PF and width from ECE data using the GPC2 diagnostic system.
        GPC2 looks at the mid-plane, and each channel detects a different
        emitted frequency associated with the second harmonic, which depends on B and
        therefore R.
        - te_width is the half-width at half-max of a Gaussian fit of the Te profile
        - te_core_vs_avg is defined as mean(core)/mean(all) where core bins are defined
          as those w/ |R - R0| < 0.2*a of the magnetic axis.
        - te_edge_vs_avg is defined as mean(edge)/mean(all) where edge bins are defined as
          those with 0.8*a < |R - R0| < a
        For core and edge vs. average calculations, different shots can have different
        radial sampling, and during a few experiments on C-Mod, Bt was changed during
        the shot, changing the radial sampling. Different radial samplings can have
        different proportions of core to edge sampling, which affects the mean Te over
        the whole profile, biasing the core vs average and edge vs average statistics.
        Therefore, we use a uniformly sampled radial basis from R0 to R0+a. We use many
        interpolated radial points to minimize artifacts caused by a point moving
        across the arbitrary core or edge boundary.

        ECE as a Te profile diagnostic can suffer from several artifacts:
        - Density cutoffs: High ne plasmas (typically H-modes) can have an ECE cutoff.
          According to Amanda Hubbard, "what you wil see is a section of profile which
          is much LOWER than Thomson Scattering, for some portion of the LFS profile
          (typically starting around r/a 0.8?). In this case ECE cannot be used." An
          example shot with ECE cutoffs is 1140226024 (Calibration of Thomson density
          using ECE cutoffs), 1160930034. Because the critical density is proportional
          to B^2, shots with B = 5.4 T on axis would need to have very high densities to
          experience a cutoff in the profile. Most cutoffs are caught shots
          by ignoring shots with B < 4.5 T. To identify cutoffs on higher field shots,
          we compare the line averaged density to the critical density for a cutoff
          at r = a/sqrt(3), which is where n(r) = <n> (line averaged) for parabolic
          profiles with moderate peaking. For B=5.4 T, n_crit = 4.2e20 m^-3.
        - Non-aligned grating: The gratings were usually aligned for radial coverage
          assuming Bt=5.4T. For low Bt shots (like 2.8T), sometimes the gratings were
          adjusted, sometimes not. Low Bt shots also tend to have low signal and often
          experience density cutoffs. Therefore, ECE should be avoided in automated
          calculations for low Bt shots.
        - Non-thermal emission. The calculation of Te vs. r assumes that the second
          harmonic emission can be modeled as black-body emission, which assumes the
          electrons are in thermal equilibrium. On C-Mod, non-thermal emission results
          in an apparent Te that goes UP towards the edge and in the SOL, which is
          actually downshifted non-thermal emission from deeper in the core.
          Significant runaway populations and LHCD lead to non-thermal artifacts.
          Occasionally low ne shots also had non-thermal artifacts.
        - Harmonic overlap: Certain channels can pick up emission from different
          harmonics from other regions of the plasma. Generally channels with R < 0.6 m
          suffer from overlap with 3rd harmonic emission from the core. This leads to
          an apparently higher Te for R < 0.6 m than in reality. The gratings were
          usually aligned to measure the profile from the core outwards for this
          reason.

        Parameters
        ----------
        times : array_like
            Requested time basis
        te: array_like
            Te measurements from GPC2 diagnostic
        te_time: array_like
            Time basis of GPC2 Te measurements
        ece_radii: array_like
            Radial positions corresponding to GPC2 channels
        ece_radii_time: array_like
            Time basis of GPC2 channel radial positions
        te0: array_like
            The central electron temperature inferred from the GPC2 system
        efit_time : array_like
            Time basis of '_efit_tree'
        r0 : array_like
            Radial position of the magnetic axis from EFIT
        aminor : array_like
            Horizontal minor radius from EFIT
        btor: array_like
            On-axis toroidal field from magnetics
        t_mag: array_like
            Time basis of magnetic diagnostic measurements
        lh_power: array_like
            Lower hybrid power
        lh_time: array_like
            Time basis of lower hybrid power
        n_e: array_like
            Line averaged density with view of plasma core and times as time basis

        Returns
        -------
        Dictionary of te_core_vs_avg_ece, te_edge_vs_avg_ece, and te_width_ece.

        Sources:
        - https://github.com/MIT-PSFC/disruption-py/blob/matlab/CMOD/matlab-core/
          get_ECE_data_cmod.m
        - K. Zhurovich, et. al. "Calibration of Thomson scattering systems using
          electron cyclotron emission cutoff data," Rev. Sci. Instrum., vol. 76, no. 5,
          p. 053506, 2005, doi: 10.1063/1.1899311.
        - https://github.com/MIT-PSFC/disruption-py/pull/260
        - https://github.com/MIT-PSFC/disruption-py/pull/466

        Last Major Update: Henry Wietfeldt (08/12/25), (PR: #466)
        """
        # PLOTTING CODE TO REMOVE
        import pandas as pd 
        from disruption_py.core.utils.math import gauss

        # Constants
        core_bound_factor = 0.2
        edge_bound_factor = 0.8
        min_okay_channels = 9
        min_te = 0.02  # [keV]
        min_btor = 4.5  # [T]
        max_lh_power = 1.0  # [kW]
        min_r_to_avoid_harmonic_overlap = 0.6  # [m]
        rising_tail_factor = 1.2
        max_te_over_te0 = 2.0
        cmod_maj_rad = 0.68  # [m]
        hmode_density_profile = False

        # PLOTTING CODE TO REMOVE
        # local_data_dir = '/home/henrycw/projects/disruption-py/scripts/local_data/'
        # time_slices = np.genfromtxt(f"{local_data_dir}time_slices.txt", dtype=float)
        # dfs_to_plot = []

        # Interpolate data onto Te timebase. The shape of the plasma (r0 and a)
        # radial positions of ECE channels (determined by Btor) should be approx. constant
        # between measurements (1 kHz for EFIT and 50 Hz for gpc2_rad)
        n_channels = te.shape[0]
        radii = np.full((n_channels, len(te_time)), np.nan)
        for i in range(n_channels):
            if len(ece_radii[i, :]) > 1:
                radii[i, :] = interp1(ece_radii_time, ece_radii[i, :], te_time)
        r0 = interp1(efit_time, r0, te_time)
        aminor = interp1(efit_time, aminor, te_time)
        n_e = interp1(times, n_e, te_time)
        btor = interp1(t_mag, btor, te_time)
        if lh_time.size > 1:
            lh_power = interp1(lh_time, lh_power, te_time)
        else:
            lh_power = np.zeros(len(te_time))

        # Extend the last radii measurement up until the last EFIT.
        # Radii depend on Bt, which should be stable until the current quench.
        indx_last_rad = np.argmax(te_time > ece_radii_time[-1]) - 1
        for i in range(len(radii)):
            radii[i, indx_last_rad + 1 :] = radii[i, indx_last_rad]

        # Remaining calculations loop over time then radii so transpose for efficient
        # caching
        te = te.T
        radii = radii.T
        for i in range(len(te_time)):
            sorted_index = np.argsort(radii[i, :])
            radii[i, :] = radii[i, sorted_index]
            te[i, :] = te[i, sorted_index]

        # Critical density for 2nd harmonic X-mod cutoffs due to right-hand cutoff frequency
        # Source: Zhurovich, et. al, Rev. Sci. Instrum., 2005, doi: 10.1063/1.1899311
        # For moderately peaked profiles, n(r) = n0(1 - nu*(r/a)^2), the line integrated
        # density is approximately equal to n(r=a/sqrt(3)), so calculate critical density
        # for cutoff (n > n_crit) at r = a/sqrt(3)
        # For H-mode: check edge density
        if hmode_density_profile:
            rad_loc_to_check = cmod_maj_rad + aminor
        else:
            rad_loc_to_check = cmod_maj_rad + aminor / np.sqrt(3)
        btor_midrad = btor * cmod_maj_rad / rad_loc_to_check
        n_crit = 2 * btor_midrad**2 * scipy.constants.epsilon_0 / scipy.constants.m_e

        # Time slices with low Btor are unreliable because gratings are often not
        # aligned to field, signal is low, and there are frequent density cutoffs.
        # Time slices with LH heating are unreliable because direct electron heating
        # leads to non-thermal emission
        lh_power = np.nan_to_num(lh_power, nan=0.0)
        (okay_time_indices,) = np.where(
            (np.abs(btor) > min_btor)
            & (lh_power < max_lh_power)
            & (n_e < n_crit)
            & (te_time > ece_radii_time[0])
        )

        # PLOTTING CODE TO REMOVE
        # idx_time_slices = []
        # for t in time_slices:
        #     idx_time_slices.append(np.argmin(np.abs(te_time - t)))

        # Main loop for calculations
        te_core_vs_avg = np.full(len(te_time), np.nan)
        te_edge_vs_avg = np.full(len(te_time), np.nan)
        te_hwhm = np.full(len(te_time), np.nan)
        for i in okay_time_indices:
            # Only consider radial channels that are likely to accurately measure Te
            calib_indices = (te[i, :] > min_te) & (radii[i, :] < r0[i] + aminor[i])
            harmonic_overlap_indices = radii[i, :] < min_r_to_avoid_harmonic_overlap
            outlier_indices = te[i, :] > max_te_over_te0 * te0[i]
            nonthermal_overlap_indices = np.full(len(radii[i, :]), False)
            # Identify rising tail (overlap with non-thermal emission). Finding the min
            # Te near the edge and checking outwards for a rising tail seems to do well
            calib_edge = calib_indices & (
                radii[i, :] > r0[i] + edge_bound_factor * aminor[i]
            )
            if np.sum(calib_edge) > 0:
                te_edge = np.min(te[i, calib_edge])
                indx_edge = np.argmin(np.abs(te[i, :] - te_edge))
                for j in range(len(te[i, :]) - 1 - indx_edge):
                    if te[i, indx_edge + j + 1] > rising_tail_factor * te[i, indx_edge]:
                        nonthermal_overlap_indices[indx_edge + j + 1] = True
            okay_indices = (
                calib_indices
                & (~harmonic_overlap_indices)
                & (~outlier_indices)
                & (~nonthermal_overlap_indices)
            )
            if np.sum(okay_indices) > min_okay_channels:
                r = radii[i, okay_indices]
                y = te[i, okay_indices]
                # Check that there are two raw points in the core and in the edge
                # so that profile is properly aligned to measure peaking factors
                # and ensure a reasonable Gaussian fit
                num_raw_core = np.sum(
                    (np.abs(r - r0[i]) < core_bound_factor * aminor[i]) & (~np.isnan(y))
                )
                num_raw_edge = np.sum(
                    (np.abs(r - r0[i]) > edge_bound_factor * aminor[i]) & (~np.isnan(y))
                )
                if num_raw_core < 2 or num_raw_edge < 2:
                    continue

                # Estimate Te width using Gaussian fit with center fixed on mag. axis.
                # Fixed center is necessary bc we usually only see a half profile
                guess = [y.max(), (r.max() - r.min()) / 3]
                try:
                    pmu = r0[i]
                    # PLOTTING CODE TO REMOVE: pa -> _
                    pa, psigma = gaussian_fit_with_fixed_mean(pmu, r, y, guess)
                except RuntimeError as exc:
                    if str(exc).startswith("Optimal parameters not found"):
                        continue
                    raise exc
                # PLOTTING CODE TO REMOVE
                # if i in idx_time_slices:
                #     params.logger.debug(guess)
                #     dfs_to_plot.append(pd.DataFrame(
                #                     {
                #                     'time': te_time[i].round(3),
                #                     'r': r,
                #                     'te': y,
                #                     'te_fit': gauss(r, pa, pmu, psigma),
                #                     'te_fit_pa': pa,
                #                     'te_fit_pmu': pmu,
                #                     'te_fit_psigma': psigma,
                #                     'te_guess': gauss(r, guess[0], pmu, guess[1]),
                #                     'te0': te0[i],
                #                     'r0': r0[i],
                #                     'a': aminor[i]
                #                     }
                #                     ))


                # rescale from sigma to HWHM
                # https://en.wikipedia.org/wiki/Full_width_at_half_maximum
                te_hwhm[i] = np.abs(psigma) * np.sqrt(2 * np.log(2))

                # Calculate core/edge vs. average using uniformly sampled radial basis
                r_equal_spaced = np.linspace(r0[i], r0[i] + aminor[i], 100)
                te_equal_spaced = interp1(
                    r, y, r_equal_spaced, fill_value=(y[0], y[-1])
                )
                core_indices = (
                    np.abs(r_equal_spaced - r0[i]) < core_bound_factor * aminor[i]
                ) & (~np.isnan(te_equal_spaced))
                edge_indices = (
                    np.abs(r_equal_spaced - r0[i]) > edge_bound_factor * aminor[i]
                ) & (~np.isnan(te_equal_spaced))
                if np.sum(core_indices) > 0:
                    te_core_vs_avg[i] = np.nanmean(
                        te_equal_spaced[core_indices]
                    ) / np.nanmean(te_equal_spaced)
                if np.sum(edge_indices) > 0:
                    te_edge_vs_avg[i] = np.nanmean(
                        te_equal_spaced[edge_indices]
                    ) / np.nanmean(te_equal_spaced)

        te_core_vs_avg = interp1(te_time, te_core_vs_avg, times)
        te_edge_vs_avg = interp1(te_time, te_edge_vs_avg, times)
        te_hwhm = interp1(te_time, te_hwhm, times)
        # PLOTTING CODE TO REMOVE: te0, ne_crit interpolation
        te0 = interp1(te_time, te0, times)
        n_crit = interp1(te_time, n_crit, times)
        # Sanity check: Te width should be positive and less than minor radius
        # Unphysical Te width indicates ECE profile may be bad so set peaking factors to NaN too
        aminor = interp1(te_time, aminor, times)
        unphysical_mask = (te_hwhm < 0) | (te_hwhm > aminor)
        te_hwhm[unphysical_mask] = np.nan
        te_core_vs_avg[unphysical_mask] = np.nan
        te_edge_vs_avg[unphysical_mask] = np.nan

        # PLOTTING CODE TO REMOVE
        # if len(dfs_to_plot) > 0:
        #     df_profiles = pd.concat(dfs_to_plot, ignore_index=True)
        #     df_profiles.to_csv(f'{local_data_dir}te_prof.csv')

        return {
            "te_core_vs_avg_ece": te_core_vs_avg,
            "te_edge_vs_avg_ece": te_edge_vs_avg,
            "te_width_ece": te_hwhm,
            # PLOTTING CODE TO REMOVE
            "te0": te0,  
            "n_crit": n_crit,
        }

    @staticmethod
    # PLOTTING CODE TO REMOVE: "te0", "n_crit"
    @physics_method(
        columns=["te_core_vs_avg_ece", "te_edge_vs_avg_ece", "te_width_ece", "te0", "n_crit"],
        tokamak=Tokamak.CMOD,
    )
    def get_te_profile_params_ece(params: PhysicsMethodParams):
        """
        Calculates $T_e$ peaking factor and width from the electron cyclotron emission (ECE)
        data using the two GPC diagnostic systems.

        GPC diagnostics look at the mid-plane, and each channel detects a different
        emitted frequency associated with the second harmonic, which depends on the toroidal
        magnetic field ($B_t$) and therefore the plasma major radius ($R$).

        - `te_width_ece` is the half-width at half-max of a Gaussian fit of the Te profile
        - `te_core_vs_avg_ece` is defined as mean(core)/mean(all) where core bins are defined
          as those with $|R - R_0| < 0.2 a$ of the magnetic axis.
        - `te_edge_vs_avg_ece` is defined as `mean(edge)/mean(all)` where edge bins are defined as
          those with $0.8 a < |R - R_0| < a$

        For core and edge vs. average calculations, different shots can have different
        radial sampling, and during a few experiments on C-Mod, $B_t$ was changed during
        the shot, changing the radial sampling. Different radial samplings can have
        different proportions of core to edge sampling, which affects the mean $T_e$ over
        the whole profile, biasing the core vs average and edge vs average statistics.
        Therefore, we use a uniformly sampled radial basis from $R_0$ to $R_0+a$. We use many
        interpolated radial points to minimize artifacts caused by a point moving
        across the arbitrary core or edge boundary.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        ----------
        dict
            A dictionary containing the $T_e$ width (`te_width_ece`), the core-vs-average
            (`te_core_vs_avg_ece`), and the edge-vs-average peak factors (`te_edge_vs_avg_ece`)
            from the ECE data.

        References
        -------
        - referenced sources: [get_ECE_data_cmod.m](https://github.com/MIT-PSFC/
        disruption-py/blob/matlab/CMOD/matlab-core/get_ECE_data_cmod.m)
        - pull requests: #[260](https://github.com/MIT-PSFC/disruption-py/pull/260),
          #[466](https://github.com/MIT-PSFC/disruption-py/pull/466),
          #[612](https://github.com/MIT-PSFC/disruption-py/pull/612)
        - issues: #[593](https://github.com/MIT-PSFC/disruption-py/issues/593)
        """

        # Get magnetic axis data from EFIT
        r0 = params.get_data(r"\efit_aeqdsk:rmagx/100", tree_name="_efit_tree")  # [m]
        aminor, efit_time = params.get_data_with_dims(
            r"\efit_aeqdsk:aout/100", tree_name="_efit_tree"
        )  # [m], [s]

        # Btor and LH Power used for filtering okay time slices
        btor, t_mag = params.get_data_with_dims(
            r"\btor", tree_name="magnetics"
        )  # [T], [s]
        try:
            lh_power, lh_time = params.get_data_with_dims(
                ".results:netpow", tree_name="lh"
            )  # [kW], [s]
        except mdsExceptions.MdsException:
            # When LH power is off, it's often not stored in tree or it's a single 0.
            lh_power = 0.0
        if not isinstance(lh_power, np.ndarray):
            lh_time = np.copy(efit_time)
            lh_power = np.zeros(len(efit_time))

        if lh_power.shape != lh_time.shape:
            raise MismatchCalculationError(
                "get_te_profile_params_ece: lh_power and lh_time have different shapes: "
                f"{lh_power.shape} vs. {lh_time.shape}. "
                "Returning np.nan for ECE profile parameters."
            )

        # Read in Te profile measurements from GPC2 (19 channels)
        node_path = ".gpc_2.results"
        gpc2_te_data, gpc2_te_time = params.get_data_with_dims(
            f"{node_path}:gpc2_te", tree_name="electrons"
        )  # [keV], [s]
        gpc2_rad_data, gpc2_rad_time = params.get_data_with_dims(
            f"{node_path}:radii", tree_name="electrons"
        )  # [m], [s]
        # Te0 from GPC2 useful to check for outliers in the GPC channels
        # which be caused by some artifact or systematic error
        gpc2_te0 = params.get_data(r"\gpc2_te0", tree_name="electrons")
        # Line average density [m^-3] to check for cutoffs
        densities = CmodPhysicsMethods.get_densities(params)
        n_e = densities["n_e"]
        return CmodPhysicsMethods._get_te_profile_params_ece(
            params,
            params.times,
            gpc2_te_data,
            gpc2_te_time,
            gpc2_rad_data,
            gpc2_rad_time,
            gpc2_te0,
            efit_time,
            r0,
            aminor,
            btor,
            t_mag,
            lh_power,
            lh_time,
            n_e,
        )

    @staticmethod
    @physics_method(columns=["prad_peaking"], tokamak=Tokamak.CMOD)
    def get_prad_peaking(params: PhysicsMethodParams):
        """
        Calculate the peaking factor for radiated power.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing the peaking factor for radiated power (`prad_peaking`).

        References
        -------
        - original source: [get_Prad_peaking.m](https://github.com/MIT-PSFC/disruption-py/
        blob/matlab/CMOD/matlab-core/get_Prad_peaking.m)
        - pull requests: #[200](https://github.com/MIT-PSFC/disruption-py/
        pull/200), #[227](https://github.com/MIT-PSFC/disruption-py/pull/227)
        - issues: #[92](https://github.com/MIT-PSFC/disruption-py/issues/
        92), #[192](https://github.com/MIT-PSFC/disruption-py/
        issues/192), #[206](https://github.com/MIT-PSFC/disruption-py/issues/206)

        """
        prad_peaking = np.full(len(params.times), np.nan)
        nan_output = {"prad_peaking": prad_peaking}
        r0 = params.get_data(r"\efit_aeqdsk:rmagx/100", tree_name="_efit_tree")  # [m]
        z0 = params.get_data(r"\efit_aeqdsk:zmagx/100", tree_name="_efit_tree")  # [m]
        aminor, efit_time = params.get_data_with_dims(
            r"\efit_aeqdsk:aout/100", tree_name="_efit_tree"
        )  # [m], [s]
        got_axa = False
        try:
            bright_axa, t_axa, r_axa = params.get_data_with_dims(
                r"\TOP.BOLOMETER.RESULTS.DIODE.AXA:BRIGHT",
                tree_name="spectroscopy",
                dim_nums=[1, 0],
            )  # [W/m^2], [s], [m]
            z_axa = params.get_data(
                r"\TOP.BOLOMETER.DIODE_CALIB.AXA:Z_O",
                tree_name="spectroscopy",
            )  # [m]
            good_axa = params.get_data(
                r"\TOP.BOLOMETER.DIODE_CALIB.AXA:GOOD",
                tree_name="spectroscopy",
            )  # [index]
            got_axa = True
        except mdsExceptions.MdsException:
            params.logger.debug("Failed to get AXA data")
        got_axj = False
        try:
            bright_axj, t_axj, r_axj = params.get_data_with_dims(
                r"\TOP.BOLOMETER.RESULTS.DIODE.AXJ:BRIGHT",
                tree_name="spectroscopy",
                dim_nums=[1, 0],
            )  # [W/m^2], [s], [m]
            z_axj = params.get_data(
                r"\TOP.BOLOMETER.DIODE_CALIB.AXJ:Z_O",
                tree_name="spectroscopy",
            )  # [m]
            good_axj = params.get_data(
                r"\TOP.BOLOMETER.DIODE_CALIB.AXJ:GOOD",
                tree_name="spectroscopy",
            )  # [index]
            got_axj = True
        except mdsExceptions.MdsException:
            params.logger.debug("Failed to get AXJ data")
        if not (got_axa or got_axj):
            return nan_output
        a_minor = interp1(efit_time, aminor, params.times)
        r0 = interp1(efit_time, r0, params.times)
        z0 = interp1(efit_time, z0, params.times)
        if got_axa:
            good_axa = np.where(good_axa > 0)[0]
            bright_axa = bright_axa[:, good_axa]
            axa_interp = np.full((bright_axa.shape[1], len(params.times)), np.nan)
            r_axa = r_axa[good_axa]
            for i in range(bright_axa.shape[1]):
                interped = interp1(t_axa.T, bright_axa[:, i], params.times.T)
                indx = np.where(interped < 0)
                interped[indx] = np.nan
                axa_interp[i, :] = interped
        if got_axj:
            good_axj = np.where(good_axj > 0)[0]
            bright_axj = bright_axj[:, good_axj]
            axj_interp = np.full((bright_axj.shape[1], len(params.times)), np.nan)
            r_axj = r_axj[good_axj]
            for i in range(bright_axj.shape[1]):
                interped = interp1(t_axj.T, bright_axj[:, i], params.times.T)
                indx = np.where(interped < 0)
                interped[indx] = np.nan
                axj_interp[i, :] = interped
        for i in range(len(params.times)):
            core_radiation = np.array([])
            all_radiation = np.array([])
            if got_axa:
                axa_dist = np.sqrt((r_axa - r0[i]) ** 2 + (z0[i] - z_axa) ** 2)
                axa_core_index = axa_dist < 0.2 * a_minor[i]
                core_radiation = np.append(
                    core_radiation, axa_interp[axa_core_index, i]
                )
                all_radiation = np.append(all_radiation, axa_interp[:, i])
            if got_axj:
                axj_dist = np.sqrt((r_axj - r0[i]) ** 2 + (z0[i] - z_axj) ** 2)
                axj_core_index = axj_dist < 0.2 * a_minor[i]
                core_radiation = np.append(
                    core_radiation, axj_interp[axj_core_index, i]
                )
                all_radiation = np.append(all_radiation, axj_interp[:, i])
            with warnings.catch_warnings():
                warnings.filterwarnings(action="ignore", message="Mean of empty slice")
                prad_peaking[i] = np.nanmean(core_radiation) / np.nanmean(all_radiation)
        return {"prad_peaking": prad_peaking}

    # TODO: get more accurate description of soft x-ray data
    @staticmethod
    @physics_method(columns=["sxr"], tokamak=Tokamak.CMOD)
    def get_sxr_data(params: PhysicsMethodParams):
        """
        Retrieve the central soft X-ray (SXR) signal (*array 1 chord 16*) for a given shot.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing the soft X-ray data (`sxr`).

        References
        -------
        - original source: [get_sxr_data.m](https://github.com/MIT-PSFC/disruption-py/
          blob/matlab/CMOD/matlab-core/get_sxr_data.m)
        - pull requests: #[612](https://github.com/MIT-PSFC/disruption-py/pull/612)
        - issues: #[593](https://github.com/MIT-PSFC/disruption-py/issues/593)


        """
        sxr, t_sxr = params.get_data_with_dims(
            r"\top.brightnesses.array_1:chord_16",
            tree_name="xtomo",
        )  # [W/m^2], [s]
        if sxr.size == t_sxr.size:
            sxr = interp1(t_sxr, sxr, params.times)
            sxr[sxr < 0] = np.nan
        else:
            params.logger.warning(
                (
                    "get_sxr_data: sxr has different size than t_sxr: "
                    f"{sxr.size} vs. {t_sxr.size}. "
                    "Setting sxr to np.nan."
                )
            )
            sxr = np.full(params.times.shape, np.nan)
        return {"sxr": sxr}

    @staticmethod
    @physics_method(columns=["beta_n"], tokamak=Tokamak.CMOD)
    def get_beta_normalized(params: PhysicsMethodParams):
        r"""
        Calculate the normalized beta, $\beta_N$, also known as the Troyon factor:
        $$
        \beta_N = \beta_\text{tot} \frac{a B_t}{I_p}
        $$

        Where $I_p$ is in MA, and the total plasma beta $\beta$ is defined as: [^1]
        $$
        \beta_\text{tot} = \frac{p}{B^2/2\mu_0}
        $$

        Since the total beta is dominated by the toroidal beta,
        $$
        \frac{1}{\beta_\text{tot}} = \frac{1}{\beta_\text{tor}} +
        \frac{1}{\beta_\text{pol}}
        $$

        we can approximate $\beta_N$ using $\beta_\text{tor}$. This definition
        is consistent with that of `EFIT_AEQDSK:BETAN` which isn't available for
        pre-2000 shots.

        To make the input data consistent with `EFIT_AEQDSK:BETAN`, we use
        `CPASMA` and `BTAXP` from `EFIT_AEQDSK` instead of `IP` and `BTOR` from
        `MAGNETICS` for $I_p$ and $B_t$.

        [^1]: http://wiki.fusenet.eu/fusionwiki/index.php/Beta

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing the `beta_n` data given in percentage.

        References
        ----------
        - pull requests: #[343](https://github.com/MIT-PSFC/disruption-py/pull/343)

        """
        # Get signals from EFIT tree
        beta_t, efittime = params.get_data_with_dims(
            r"\efit_aeqdsk:betat", tree_name="_efit_tree"
        )  # [%], [s]
        ip = params.get_data(r"\efit_aeqdsk:cpasma/1e6", tree_name="_efit_tree")  # [MA]
        aminor = params.get_data(
            r"\efit_aeqdsk:aout/100", tree_name="_efit_tree"
        )  # [m]
        btor = params.get_data(r"\efit_aeqdsk:btaxp", tree_name="_efit_tree")  # [T]

        # Calculate beta_n
        with np.errstate(divide="ignore", invalid="ignore"):
            ip_normalized = ip / (aminor * btor)
            beta_n = beta_t / ip_normalized

        # Interpolate beta_n to params.times
        beta_n = interp1(efittime, beta_n, params.times)
        beta_n[beta_n < 0] = np.nan

        return {"beta_n": beta_n}

    @staticmethod
    @physics_method(columns=["v_surf"], tokamak=Tokamak.CMOD)
    def get_surface_voltage(params: PhysicsMethodParams):
        r"""
        Calculate the plasma surface voltage defined as
        $$
        v_\text{surf} = -2 \pi \frac{d\phi}{dt}
        $$

        Note that there is a `VSURFA` node in the `EFIT` tree, however the stored
        data are all zeros for every shot.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the data connection, shot id and more.

        Returns
        -------
        dict
            A dictionary containing the surface voltage (`v_surf`) data.

        References
        -------
        - pull requests: #[23](https://github.com/MIT-PSFC/disruption-py/
        pull/23), #[344](https://github.com/MIT-PSFC/disruption-py/pull/344), #[345](https://
        github.com/MIT-PSFC/disruption-py/pull/345), #[356](https://github.com/MIT-PSFC/
        disruption-py/pull/356)
        - issues: #[25](https://github.com/MIT-PSFC/disruption-py/issues/25), #[29](https://
        github.com/MIT-PSFC/disruption-py/issues/29)

        Notes
        -------
        The CMOD EFIT tree does have a `VSURFA` node, but the stored values
        are zeros for every shot.
        """
        # Get signals from EFIT tree
        sibdry, efit_time = params.get_data_with_dims(
            r"\efit_aeqdsk:sibdry", tree_name="_efit_tree"
        )  # [V*s/rad], [s]

        # Compute v_surf and interpolate to params.times
        v_surf = -2 * np.pi * np.gradient(sibdry, efit_time)
        v_surf = interp1(efit_time, v_surf, params.times)

        return {"v_surf": v_surf}

    @staticmethod
    @physics_method(columns=["thermal_quench_time"], tokamak=Tokamak.CMOD)
    def get_thermal_quench_time(params: PhysicsMethodParams):
        """
        Labels the onset time of the thermal quench for a given shot (NaN for non-disruptive shots)
        using a vertical SXR array due to its off-axis views and robustness across shots,
        as opposed to ECE. The labeling method is non-causal (i.e. post-shot processing).
        The TQ is found by finding $\\min(d\\text{SXR}/dt)$ in a time window prior to the CQ
        and then searching backwards for the onset of the TQ.
        There is a tension between using longer windows to find the first TQ in a multi-stage TQ
        versus using a shorter window to avoid labeling sawtooth crashes.
        Thus, for shots with multi-stage thermal quenches, (see shots 1050830034 and 1120717002),
        this algorithm struggles to select the first thermal quench. Based on manual testing
        of 120 shots, about 5% of flattop disruptions on C-Mod feature multi-stage thermal quenches.
        For flattop disruptions, the automated labels are generally within 1 ms of the manually
        labeled thermal quench onset, though labels are occasionally 3-4 ms early or late.
        This algorithm has only been tested on flattop disruptions.

        Parameters
        ----------
        params: PhysicsMethodParams
            The parameters containing the data connection and shot info.

        Returns
        ----------
        thermal_quench_time : array_like
            time of thermal quench onset for the shot, identical values at each time-slice

        References
        ----------
        - pull requests: #[564](https://github.com/MIT-PSFC/disruption-py/pull/564),
          #[612](https://github.com/MIT-PSFC/disruption-py/pull/612)
        - issues: #[542](https://github.com/MIT-PSFC/disruption-py/issues/542)

        """

        cq_time = GenericPhysicsMethods.get_current_quench_time(params)[
            "current_quench_time"
        ][0]
        # Skip labeling the thermal quench time if the shot is non-disruptive
        if np.isnan(cq_time):
            raise CalculationError("shot is non-disruptive.")
        tq_params = config(params.tokamak).physics.thermal_quench_time_params
        # Get current data for obtaining start of current quench
        ip, magtime = params.get_data_with_dims(r"\ip", tree_name="magnetics")
        ip = np.abs(ip)

        # Get the first available time basis to determine slices of chords to read
        array_path = r"\top.brightnesses.array_1"
        t_sxr = None
        idx_first_chord = tq_params["idx_first_chord"]
        while t_sxr is None and idx_first_chord <= tq_params["idx_last_chord"]:
            try:
                tdi_expr = f"dim_of({array_path}:chord_{idx_first_chord+1:02})"
                t_sxr = params.get_data(tdi_expr, tree_name="xtomo")
            except mdsExceptions.MdsException:
                params.logger.debug(
                    "get_thermal_quench_time: "
                    "Failed to get SXR {} chord {} time base.",
                    array_path,
                    idx_first_chord + 1,
                )
                idx_first_chord += 1
        if t_sxr is None:
            raise FetchDataError("No available chords for SXR array 1")
        # Get relevant snippets of chord data to read
        j_bgrnd_start = np.argmin(np.abs(t_sxr - tq_params["t_bgrnd_start"]))
        j_t0 = np.maximum(1, np.argmin(np.abs(t_sxr)))
        j_chord_start = np.argmin(
            np.abs(t_sxr - (cq_time + tq_params["t_wndw_pre_cq"]))
        )
        j_chord_end = (
            np.argmin(np.abs(t_sxr - (cq_time + tq_params["t_wndw_post_cq"]))) + 1
        )
        t_sxr = t_sxr[j_chord_start:j_chord_end]
        if len(t_sxr) < 2:
            raise NanDataError(
                f"get_thermal_quench_time: No SXR data at CQ time = {cq_time:.3f} s."
            )

        n_chords = tq_params["idx_last_chord"] - idx_first_chord + 1
        sxr = np.zeros((n_chords, len(t_sxr)))
        valid_chords = np.ones(n_chords, dtype=bool)
        # Read snippets of other chords with background subtraction using a TDI expression
        # for fast reads (important for 2012-2016 shots with 250 kHz digitization)
        for i in range(n_chords):
            try:
                sig = f"{array_path}:CHORD_{idx_first_chord+i+1:02}"
                tdi_expr = (
                    f"_s=data({sig}), "
                    f"_s[{j_chord_start}:{j_chord_end-1}] - mean(_s[{j_bgrnd_start}:{j_t0-1}])"
                )
                chord = params.get_data(tdi_expr, tree_name="xtomo")
            except mdsExceptions.MdsException:
                params.logger.debug(
                    "get_thermal_quench_time: Failed to get SXR {} chord {} data.",
                    array_path,
                    idx_first_chord + i + 1,
                )
                valid_chords[i] = False
                continue
            if len(chord) != len(t_sxr):
                params.logger.debug(
                    "get_thermal_quench_time: "
                    "Skipping SXR {} chord {}: got {} samples, expected {}.",
                    array_path,
                    idx_first_chord + i + 1,
                    len(chord),
                    len(t_sxr),
                )
                valid_chords[i] = False
                continue
            sxr[i] = chord

        sample_time = t_sxr[1] - t_sxr[0]
        sample_freq = 1 / sample_time

        # Remove bad chords by checking each chord's autocorrelation.
        # Note that due to background subtraction but not subtraction of the mean,
        # this can be dominated by a DC pedestal of physical signal, and is effectively an SNR test
        # not an autocorrelation time. Intentional and helps to keep chords with flat, real signal
        # Bad chords often have significant white noise, meaning low autocorrelation (< 10 ms)
        # Good chords should have an autocorrelation of 100s of ms
        # See shot 1050311013 as an example with some bad chords
        if sample_freq > tq_params["autocorr_sample_freq"]:
            # 2012-2016 has 250 kHz sampling frequency. Downsample for speed-up in autocorr
            sxr_for_autocorr = scipy.signal.resample_poly(
                sxr,
                up=1,
                down=sample_freq // tq_params["autocorr_sample_freq"],
                axis=-1,
            )
            autocorr_sample_freq = tq_params["autocorr_sample_freq"]
        else:
            sxr_for_autocorr = sxr.copy()
            autocorr_sample_freq = sample_freq
        for i, chord in enumerate(sxr_for_autocorr):
            autocorr = np.correlate(chord, chord, mode="full")
            max_autocorr = np.max(autocorr)
            if max_autocorr > 0:
                autocorr = autocorr / max_autocorr
            else:
                params.logger.debug(
                    "get_thermal_quench_time: Removing bad SXR chord {}",
                    idx_first_chord + i + 1,
                )
                valid_chords[i] = False
                continue
            index_no_lag = np.argmax(autocorr)
            crosses_zero = autocorr[index_no_lag:] < 0
            # See shot 1120223007 for example of why this fallback is necessary
            index_decay = (
                np.argmax(crosses_zero) if np.any(crosses_zero) else len(crosses_zero)
            )
            autocorr_decay_time = index_decay / autocorr_sample_freq
            if autocorr_decay_time < tq_params["autocorr_noise_cutoff"]:
                params.logger.debug(
                    "get_thermal_quench_time: "
                    "Removing noisy SXR chord {}: autocorr decay time: {}",
                    idx_first_chord + i + 1,
                    autocorr_decay_time,
                )
                valid_chords[i] = False
        if not np.any(valid_chords):
            raise NanDataError(
                "get_thermal_quench_time: "
                "No valid SXR chords after removing noisy chords"
            )
        sxr = sxr[valid_chords]

        # Noncausal Butterworth low pass filter to smooth transient SXR spikes during TQ.
        # Cutoff of 1.0 kHz and order 2 seems to filter recombination SXR spikes
        # while maintaining decent resolution of TQ based on scan from 0.25 kHz - 2 kHz
        # Results were fairly insensitive within these windows on the 100 shots checked
        # See shot 1120913013 as example of large recombination spike
        normalized_cutoff = tq_params["bworth_cutoff"] / (0.5 * sample_freq)
        b, a = scipy.signal.butter(
            tq_params["bworth_order"], normalized_cutoff, btype="low", analog=False
        )
        core_sxr_raw = np.max(sxr, axis=0)
        sxr = scipy.signal.filtfilt(b, a, sxr, axis=1)
        core_sxr = np.max(sxr, axis=0)
        dcore_sxr_dt = np.diff(core_sxr, prepend=0) / sample_time

        # Search for the onset of the CQ so that we can search for the TQ in a small time window
        # to avoid labeling sawtooth crashes as the thermal quench
        # Some current quenches can be long (see shots 1050311013, 1050802017).
        # Set Ip prior to disruption as minimum in prior time window (not median for ramp-down)
        idx_start = np.argmin(
            np.abs(magtime - (cq_time + tq_params["ip_pre_cq_wndw_start"]))
        )
        idx_end = np.argmin(
            np.abs(magtime - (cq_time + tq_params["ip_pre_cq_wndw_end"]))
        )
        ip_prior = np.min(ip[idx_start:idx_end])
        # CQ onset is last moment Ip is above a pct threshold of Ip prior to disruption
        idx_cq_onset = np.where(ip > tq_params["cq_onset_frac"] * ip_prior)[0][-1]
        cq_onset_time = magtime[idx_cq_onset]

        # Search for TQ midpoint as min(dSXR/dt) in window of 5 ms prior to current quench onset
        idx_start = np.argmin(
            np.abs(t_sxr - (cq_onset_time - tq_params["cq_onset_wndw"]))
        )
        idx_end = np.argmin(np.abs(t_sxr - cq_onset_time))
        if idx_start == len(t_sxr) - 1:
            raise NanDataError(
                f"get_thermal_quench_time: No SXR data at CQ time = {cq_time:.3f} s."
            )
        t_max_sxr_drop = t_sxr[idx_start + np.argmin(dcore_sxr_dt[idx_start:idx_end])]

        # Find onset of thermal quench in 0.5 ms window prior to midpoint of TQ
        # Thermal quenches on C-Mod are almost always shorter than 1 ms, hence the 0.5 ms window
        # Find max of SXR signal on 0.5 ms window preceding max drop in SXR and label onset as
        # last timestep with SXR > 90% of that max value
        # Use raw signal bc smoothed signal has a longer crash time.
        # Note this sometimes picks up on recombination spikes
        idx_start = np.argmin(
            np.abs(t_sxr - (t_max_sxr_drop - tq_params["tq_onset_wndw"]))
        )
        idx_end = np.argmin(np.abs(t_sxr - t_max_sxr_drop))
        window = core_sxr_raw[idx_start:idx_end]
        peak = np.max(window)
        if peak < 0:
            raise DataError(
                "get_thermal_quench_time: "
                f"Negative SXR peak ({peak:.3g}) before max drop in SXR."
            )
        # Want last maximum in case the SXR has saturated and there are multiple maxima
        max_sxr_idx = np.nonzero(window >= tq_params["tq_onset_frac"] * peak)[0][-1]
        tq_time_scalar = t_sxr[idx_start + max_sxr_idx]

        return {"thermal_quench_time": np.full(len(params.times), tq_time_scalar)}

    @staticmethod
    def _is_on_ts_blacklist(params: PhysicsMethodParams) -> bool:
        """
        Returns whether the shot falls in the C-Mod Thomson Scattering blacklist,
        which was updated according to data provided by J Hughes.

        References
        ------------
        pull requests : [#619](https://github.com/MIT-PSFC/disruption-py/pull/619)
        """
        day = params.shot_id // 1000
        blacklist = config(params.tokamak).physics.thomson_scattering.blacklist
        return any(a <= day < b for a, b in blacklist)

    @staticmethod
    @physics_method(columns=["h_alpha"], tokamak=Tokamak.CMOD)
    def get_h_alpha(params: PhysicsMethodParams):
        """
        Get the H_alpha line emission intensity.

        The intensity of H-alpha radiance indicates presence of ELMs, and/or
        radiative events, and changes of confinement regimes.

        In case of using this signal for ELM detection, it is recommended to
        use the native time base of the signal to avoid losing ELMs.

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the MDSplus connection, shot id and more.

        Returns
        -------
        dict
            A dictionary with the H-alpha signal (`h_alpha`). In SI brightness units [W/(m^2*sr)].

        References
        -------
        - pull requests: #[562](https://github.com/MIT-PSFC/disruption-py/pull/562)
        """
        # Get signals from SPECTROSCOPY tree
        h_alpha, time_halpha = params.get_data_with_dims(
            r"\spectroscopy::ha_2_bright", tree_name="spectroscopy"
        )  # [mW/(cm^2*sr)], [s]
        # Interpolate Halpha to params.times
        h_alpha_interp = interp1(time_halpha, h_alpha, params.times)
        return {"h_alpha": 10 * h_alpha_interp}  # [W/(m^2*sr)]

    @staticmethod
    @physics_method(columns=["h98"], tokamak=Tokamak.CMOD)
    def get_h98(params: PhysicsMethodParams):
        """
        Compute H98 by getting tau_E

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the MDSplus connection, shot id and more.

        Returns
        -------
        dict
            A dictionary with the H98 confinement enhancement factor (`h98`), which is dimensionless

        References
        ----------
        - Scaling from eq. 20, [ITER Physics Basis Chapter 2][ITER_reference]
        - Data used to construct the scaling are described in
          [ITER H Mode Confinement Database Update][DB2]
        - pull requests: #[562](https://github.com/MIT-PSFC/disruption-py/pull/562)

        [ITER_reference]: https://doi.org/10.1088/0029-5515/39/12/302
        [DB2]: https://doi.org/10.1088/0029-5515/34/1/I10
        """

        # Get parameters for calculating confinement time
        powers_dict = CmodPhysicsMethods.get_power(params=params)
        efit_dict = CmodEfitMethods.get_efit_parameters(params=params)
        density_dict = CmodPhysicsMethods.get_densities(params=params)
        ip_dict = CmodPhysicsMethods.get_ip_parameters(params=params)

        # Get the magnitude of the toroidal field
        btor = np.abs(CmodPhysicsMethods.get_btor(params=params)["bt"])  # [T]

        # Get signals
        ip = np.abs(ip_dict.get("ip")) / 1.0e6  # [A] -> [MA]
        n_e = density_dict.get("n_e") / 1.0e19  # [m^-3] -> [10^19 m^-3]
        p_input = powers_dict.get("p_input") / 1.0e6  # [W] -> [MW]
        dwmhd_dt = efit_dict.get("dwmhd_dt") / 1.0e6  # [W] -> [MW]
        wmhd = efit_dict.get("wmhd") / 1.0e6  # [J] -> [MJ]
        r0 = efit_dict.get("rmagx")  # [m]
        a_minor = efit_dict.get("a_minor")  # [m]
        epsilon = a_minor / r0
        kappa = efit_dict.get("kappa")
        tau = wmhd / (p_input - dwmhd_dt)

        # Compute 1998 tau_E scaling, taking A (atomic mass) = 2.
        tau_98 = (
            0.0562
            * (np.sign(n_e) * np.abs(n_e) ** 0.41)
            * (2**0.19)
            * (np.sign(ip) * np.abs(ip) ** 0.93)
            * (np.sign(r0) * np.abs(r0) ** 1.97)
            * (np.sign(epsilon) * np.abs(epsilon) ** 0.58)
            * (np.sign(kappa) * np.abs(kappa) ** 0.78)
            * (np.sign(btor) * np.abs(btor) ** 0.15)
            * (np.sign((p_input - dwmhd_dt)) * np.abs((p_input - dwmhd_dt)) ** -0.69)
        )
        h98 = tau / tau_98
        h98[(h98 <= 0) | ((p_input - dwmhd_dt) <= 0)] = 0
        return {"h98": h98}

    @staticmethod
    @physics_method(columns=["lh_power_threshold"], tokamak=Tokamak.CMOD)
    def get_lh_power_threshold(params: PhysicsMethodParams):
        """
        Power threshold for L-H transition.

        Martin 2008 scaling P_thr = 0.0488 n_e^0.717 B_t^0.803 S^0.941 [MW], with n_e the
        line-averaged density [10^20 m^-3], B_t the toroidal field [T] and S the plasma
        surface area [m^2] from EFIT (`psurfa`).

        Parameters
        ----------
        params : PhysicsMethodParams
            The parameters containing the MDSplus connection, shot id and more.

        Returns
        -------
        dict
            A dictionary with the power threshold for L-H transition
            (`lh_power_threshold`), in Watts [W]

        References
        ----------
        - Scaling from Equation 2, Y. R. Martin _et al_ (2008) J. Phys.: Conf. Ser. **123** 012033
        [DOI 10.1088/1742-6596/123/1/012033][martin_reference]
        - pull requests: #[562](https://github.com/MIT-PSFC/disruption-py/pull/562)

        [martin_reference]: https://doi.org/10.1088/1742-6596/123/1/012033
        """

        density_dict = CmodPhysicsMethods.get_densities(params=params)
        # Plasma surface area from EFIT, interpolated to the time base. The node has
        # no units attribute in the tree, but its values are in m^2 (~7 m^2 on C-Mod).
        surface_area, t_aeqdsk = params.get_data_with_dims(
            r"\efit_aeqdsk:psurfa", tree_name="_efit_tree"
        )  # surface_area: [m^2], t_aeqdsk: [s]
        surface_area = interp1(t_aeqdsk, surface_area, params.times)

        # Get the magnitude of the toroidal field
        btor = np.abs(CmodPhysicsMethods.get_btor(params=params)["bt"])  # [T]
        n_e = density_dict.get("n_e") / 1.0e20  # [m^-3] -> [10^20 m^-3]

        # Estimate power threshold.
        lh_power_threshold = (
            0.0488
            * (np.sign(n_e) * np.abs(n_e) ** 0.717)
            * (np.sign(btor) * np.abs(btor) ** 0.803)
            * (np.sign(surface_area) * np.abs(surface_area) ** 0.941)
        )
        return {"lh_power_threshold": 1.0e6 * lh_power_threshold}
