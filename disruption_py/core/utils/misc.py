#!/usr/bin/env python3

"""
Module for utility functions related to class instantiation, data manipulation, and version control.
"""

import importlib.metadata
import os
import subprocess
import sys
from datetime import datetime
from functools import lru_cache
from pathlib import Path
from tempfile import mkdtemp
from typing import Dict, List, Tuple, Type

import numpy as np
from loguru import logger

from disruption_py.core.physics_method.errors import MismatchCalculationError


def without_duplicates(lst: List):
    """
    Get list without duplicates while maintaining order.

    Parameters
    ----------
    lst : List
        List to get without duplicates.

    Returns
    -------
    List
        The list lst with duplicates removed.
    """
    seen = set()
    return [x for x in lst if not (x in seen or seen.add(x))]


@lru_cache
def get_commit_hash() -> str:
    """
    Retrieve the current Git commit hash.

    Returns
    -------
    str
        The commit hash, if available.
    """
    try:
        commit_hash = (
            subprocess.check_output(
                ["git", "rev-parse", "HEAD"], stderr=subprocess.DEVNULL
            )
            .decode("ascii")
            .strip()
        )
    except subprocess.CalledProcessError:
        commit_hash = ""
    return commit_hash


@lru_cache
def get_metadata() -> Dict[str, str]:
    """
    Gather workflow metadata.

    Returns
    -------
    Dict[str, str]
        The workflow metadata.
    """

    package, *_ = __name__.split(".")
    version = importlib.metadata.version(package)
    tag = "v" + ".".join(version.split(".")[:2])
    repo = "https://github.com/MIT-PSFC/disruption-py"
    commit = get_commit_hash()
    if commit:
        source = f"{repo}/tree/{commit}"
    else:
        source = f"{repo}/releases/tag/{tag}"

    metadata = {
        "user": os.getenv("USER"),
        "host": os.uname().nodename,
        "time": datetime.now().isoformat(),
        "package": package,
        "version": version,
        "commit": commit,
        "source": source,
    }
    if not commit:
        metadata.pop("commit")
    return metadata


@lru_cache
def get_temporary_folder() -> str:
    """
    Create and return a temporary folder.
    The result is cached to return the same path for different invocations.

    Returns
    -------
    str
        Resulting temporary folder.
    """

    # create temporary top folder
    top = os.path.join(
        os.getenv("LOCALSCRATCH", "/tmp"),
        os.getenv("USER"),
        "disruption-py",
        ("." if "pytest" in sys.modules else "") + datetime.now().strftime("%Y-%m-%d"),
    )
    Path(top).mkdir(parents=True, exist_ok=True)

    # create temporary sub folder
    return mkdtemp(dir=top, prefix=datetime.now().strftime("%H.%M.%S-"))


def shot_msg(message: str) -> str:
    """
    Modify a message by prepending a shot format string.

    Parameters
    ----------
    message : str
        The message to modify.

    Returns
    -------
    str
        The modified message to be formatted downstream.
    """
    return "#{shot} | " + message


def shot_msg_patch(mylogger: Type[logger], shot: int):
    """
    Patch a logger by prepending the shot number to its message.

    Parameters
    ----------
    mylogger:
        The logger to modify.
    shot: int
        The shot id to prepend.
    """
    return mylogger.patch(
        lambda r: r.update(message=shot_msg(r["message"]).format(shot=shot))
    )


def get_elapsed_time(elapsed: float) -> str:
    """
    Convert elapsed seconds into human-readable format.

    Parameters
    ----------
    elapsed : float
        Elapsed number of seconds.

    Returns
    -------
    str
        Human-readable formatted message.
    """

    out = []
    d = elapsed // (24 * 3600)
    elapsed -= d * (24 * 3600)
    h = elapsed // 3600
    elapsed -= h * 3600
    m = elapsed // 60
    elapsed -= m * 60
    s = int(elapsed)
    ms = (elapsed - s) * 1000
    if d > 0:
        out += [f"{d:.0f}d"]
    if h > 0:
        out += [f"{h:.0f}h"]
    if m > 0:
        out += [f"{m:.0f}m"]
    if s > 0:
        out += [f"{s:.0f}s"]
    if not out:
        out += [f"{ms:.0f}ms"]
    return " ".join(out)


def to_tuple(
    data: Dict[str, np.ndarray], dim: str
) -> Dict[str, Tuple[str, np.ndarray]]:
    """
    Recreate a dictionary by making all values a 2-tuple with a given string.

    Parameters
    ----------
    data : Dict[str, np.ndarray]
        Dictionary of array data.
    dim : str
        String to be added as first element of the tuple.

    Returns
    -------
    Dict[str, Tuple[str, np.ndarray]]
    """
    return {k: (dim, v) for k, v in data.items()}


def assert_equal_length(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """
    Assert that two arrays have the same length, raising an error if they do not.

    Parameters
    ----------
    a : np.ndarray
        The first array to check.
    b : np.ndarray
        The second array to check.

    Returns
    -------
    np.ndarray
        The signal, unchanged.

    Raises
    ------
    MismatchCalculationError
        If the lengths of the two arrays do not match.
    """
    if a.shape[-1] != len(b):
        raise MismatchCalculationError(
            f"a has length {a.shape[-1]} but b has length {len(b)}"
        )
    return a


def mask_negative(values: np.ndarray, mask_zero: bool = False) -> np.ndarray:
    """
    Return a copy of `values` with negative entries replaced by NaN.

    Use for quantities that are physically non-negative, so that unphysical
    values from bad diagnostics or reconstructions are not reported as data.
    The input dtype must support `np.nan`; integer-valued arrays must be
    converted to a floating-point dtype before calling this function.

    Parameters
    ----------
    values : array_like
        Values to check. The input dtype must support `np.nan`. The input is
        not modified.
    mask_zero : bool, optional
        If True, replace zero entries with NaN in addition to negative entries.
        Defaults to False.

    Returns
    -------
    masked_values : np.ndarray
        An array with the same shape and dtype as `values`, where every
        negative entry is replaced by NaN. Zero entries are also replaced when
        `mask_zero` is True; existing NaN entries are unchanged.

    References
    ----------
    Pull requests : [#621](https://github.com/MIT-PSFC/disruption-py/pull/621)
    """
    masked_values = np.array(values)
    masked_values[masked_values < 0 if not mask_zero else masked_values <= 0] = np.nan
    return masked_values


def mask_over_threshold(
    params: Dict[str, np.ndarray], thresholds: Dict[str, float], log: Type[logger]
) -> Dict[str, np.ndarray]:
    """
    Mask dictionary values that exceed specified per-parameter thresholds.

    Parameters
    ----------
    params : Dict[str, np.ndarray]
        Dictionary containing parameter names as keys and their corresponding
        values as numpy arrays.
    thresholds : Dict[str, float]
        Dictionary containing parameter names as keys and their corresponding
        threshold values. If a parameter's value exceeds its threshold, it will
        be masked (set to NaN).
    log : Type[logger]
        Logger instance for logging debug and warning messages.

    Returns
    -------
    Dict[str, np.ndarray]
        A new dictionary with the same keys as `params`, where values exceeding
        their respective thresholds are replaced with NaN.
    """

    invalid = set()
    total = None

    for param, thresh in thresholds.items():
        param = param.lower()

        if param not in params:
            log.debug("Ignoring `{param}`: missing variable", param=param)
            continue

        if not thresh:
            log.warning(
                "Ignoring `{param}`: missing threshold",
                param=param,
            )
            continue

        if not total:
            total = len(params[param])
        else:
            assert_equal_length(params[param], np.arange(total))

        (indices,) = np.where(params[param] > thresh)
        invalid.update(indices)

        log.debug(
            "Filtering `{param}` > `{thresh}`: "
            "{indices:,} out of {total:,} time slices.",
            param=param,
            thresh=thresh,
            indices=len(indices),
            total=total,
        )

    if not invalid:
        return params

    logger.debug(
        "Filtering: {invalid:,} invalid out of {total:,} time slices, "
        "valid slices are {percent:.1f}%.",
        invalid=len(invalid),
        total=total,
        percent=100 * (total - len(invalid)) / total,
    )

    for param in params.values():
        param[list(invalid)] = np.nan

    return params


def filter_dict(i: Dict, s: str) -> Dict:
    """
    Filter a dictionary by removing all keys that contain a given substring.

    Parameters
    ----------
    i : Dict
        Input dictionary.
    s : str
        Substring to filter out.

    Returns
    -------
    Dict
        Output dictionary.
    """
    o = {}
    for k, v in i.items():
        if isinstance(k, str) and s in k:
            continue
        if isinstance(v, dict):
            o[k] = filter_dict(v, s)
        else:
            o[k] = v
    return o


def get_rss() -> Tuple[float, float]:
    """
    Get the current and peak RSS used by the process in MB.

    Returns
    -------
    float, float
        Current and peak RSS in MB, or (0., 0.) if not available.
    """

    rss = hwm = 0.0
    if not os.path.exists("/proc/self/status"):
        return rss, hwm
    with open("/proc/self/status", "r", encoding="utf8") as f:
        for line in f:
            if line.startswith("VmHWM:"):
                hwm = float(line.split()[1]) / 1024
            elif line.startswith("VmRSS:"):
                rss = float(line.split()[1]) / 1024
            if rss and hwm:
                break
    return rss, hwm
