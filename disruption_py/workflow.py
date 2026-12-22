#!/usr/bin/env python3

"""
main workflow
"""

import argparse
import json
import os
import sys
import time
from itertools import repeat
from multiprocessing import Pool
from typing import Any, Callable, Dict, Tuple

from loguru import logger
from tqdm.auto import tqdm

from disruption_py.config import config
from disruption_py.core.retrieval_manager import RetrievalManager
from disruption_py.core.utils.misc import (
    filter_dict,
    get_elapsed_time,
    get_metadata,
    get_rss,
    get_temporary_folder,
    without_duplicates,
)
from disruption_py.inout.base import ProcessConnection
from disruption_py.inout.mds import ProcessMDSConnection
from disruption_py.inout.sql import ShotDatabase
from disruption_py.inout.xr import ProcessXarrayConnection
from disruption_py.machine.tokamak import Tokamak, resolve_tokamak_from_environment
from disruption_py.settings import RetrievalSettings
from disruption_py.settings.log_settings import (
    LogSettings,
    LogSettingsType,
    resolve_log_settings,
)
from disruption_py.settings.nickname_setting import NicknameSettingType
from disruption_py.settings.output_setting import (
    OutputSetting,
    OutputSettingParams,
    OutputSettingType,
    resolve_output_setting,
)
from disruption_py.settings.shotlist_setting import (
    ShotlistSettingParams,
    ShotlistSettingType,
    shotlist_setting_runner,
)
from disruption_py.settings.time_setting import TimeSettingType


def _execute_retrieval(args):
    """
    Wrapper around getting shot data for a single shot to ensure the arguments
    are all multiprocessing compatible (e.g. no lambdas passed as args).

    Params
    ------
    args : List
        tokamak, database initializer, connection initializer, retrieval
        settings, and the shot id

    Returns
    -------
    tuple of shot id and the dataframe
    """
    tokamak, db_init, conn_init, retrieval_settings, shot_id = args
    process_database = _get_database_instance(tokamak, db_init)
    process_data_conn = _get_connection_instance(tokamak, conn_init)

    retrieval_manager = RetrievalManager(
        tokamak=tokamak,
        process_database=process_database,
        process_data_conn=process_data_conn,
    )
    return shot_id, retrieval_manager.get_shot_data(shot_id, retrieval_settings)


def get_shots_data(
    shotlist_setting: ShotlistSettingType,
    tokamak: Tokamak = None,
    database_initializer: Callable[..., ShotDatabase] = None,
    connection_initializer: Callable[..., ProcessConnection] = None,
    retrieval_settings: RetrievalSettings = None,
    output_setting: OutputSetting = "dataset",
    num_processes: int = 1,
    log_settings: LogSettings = None,
    artifacts: bool = False,
) -> Any | Tuple[Any, Dict]:
    """
    Get shot data for all shots specified by shotlist_setting.

    Parameters
    ----------
    shotlist_setting : ShotlistSettingType
        Data retrieved for all shotlist specified by the setting. See ShotlistSetting
        for more details.
    tokamak : Tokamak, optional
        The tokamak to retrieve data for. If None, detected from the environment.
    database_initializer : Callable[..., ShotDatabase], optional
        Factory for creating a database connection. If None, the default database
        for the tokamak is used.
    connection_initializer : Callable[..., ProcessConnection], optional
        Factory for creating a process-level data connection. If None, the default
        connection for the tokamak is used.
    retrieval_settings : RetrievalSettings, optional
        The settings that each shot uses when retrieving data. See RetrievalSettings
        for more details. If None, the default values of each setting in
        RetrievalSettings is used.
    output_setting : OutputSetting
        The output type setting to be used when outputting the retrieved data for
        each shot. Note that data is streamed to the output type setting object
        as it is retrieved. Can pass any OutputSettingType that resolves to an
        OutputSetting. See OutputSetting for more details. Defaults to "dataset".
    num_processes : int
        The number of processes to use for data retrieval. If 1, the data is retrieved
        in serial. If > 1, the data is retrieved in parallel.
    log_settings : LogSettings, optional
        Settings for logging.
    artifacts : bool, optional
        Whether to output salient artifacts in a dictionary. Defaults to False.

    Returns
    -------
    Any | Tuple[Any, Dict]
        The value of OutputSetting.get_results. See OutputSetting for more details.
        If `artifacts` is True, returns a tuple of the results and the artifacts dictionary.
    """

    log_settings = resolve_log_settings(log_settings)
    log_settings.setup_logging()

    tokamak = resolve_tokamak_from_environment(tokamak)
    logger.info("Resolved tokamak: {tokamak}", tokamak=tokamak.name)

    if "MDSplus" in sys.modules:
        logger.info("Imported MDSplus.")
    elif "mdsthin" in sys.modules:
        logger.warning("Imported mdsthin!")
    elif not config(tokamak).inout.get("mds"):
        logger.debug("Did not import MDSplus.")
    else:
        raise ModuleNotFoundError("Cannot import MDSplus.")

    # Clean-up parameters
    if retrieval_settings is None:
        retrieval_settings = RetrievalSettings()

    retrieval_settings.resolve()
    output_setting = resolve_output_setting(output_setting)

    # write the effective settings back into the configuration, so that the
    # dump below reflects the actual runtime values rather than the file defaults
    config(tokamak).update({"log": log_settings.to_config()})

    # dump configuration
    json_file_path = os.path.join(get_temporary_folder(), "config.json")
    config_dict = filter_dict(config(tokamak).to_dict(), "_pass")
    config_dict.get("PHYSICS", {}).pop("attributes", None)
    if "pytest" not in sys.modules:
        config_dict.pop("TESTS", None)
    with open(json_file_path, "w", encoding="utf8") as f:
        json.dump(config_dict, f, indent=3, sort_keys=True)
    logger.verbose("Dumped configuration: {path}", path=json_file_path)

    database = _get_database_instance(tokamak, database_initializer)

    # do not spawn unnecessary processes
    shotlist_setting_params = ShotlistSettingParams(database, tokamak)
    shotlist_list = without_duplicates(
        shotlist_setting_runner(shotlist_setting, shotlist_setting_params)
    )
    num_processes = min(num_processes, len(shotlist_list))
    if num_processes < 1:
        logger.critical("Nothing to do!")
        return None

    # log start
    logger.info(
        "Starting workflow: {n:,} shot{s} / {m} process{p}",
        n=len(shotlist_list),
        s="s" if len(shotlist_list) > 1 else "",
        m=num_processes,
        p="es" if num_processes > 1 else "",
    )
    logger.debug("Starting workflow: RSS = {:,.1f} MB, MaxRSS = {:,.1f} MB", *get_rss())
    took = -time.time()
    retrieval_settings.efit_nickname_setting.prefetch_db(database, tokamak)
    with Pool(
        processes=num_processes,
        initializer=log_settings.reset_handlers,
    ) as pool:
        args = zip(
            repeat(tokamak),
            repeat(database_initializer),
            repeat(connection_initializer),
            repeat(retrieval_settings),
            shotlist_list,
        )
        num_success = 0

        for shot_id, shot_data in tqdm(
            pool.imap(_execute_retrieval, args), total=len(shotlist_list), leave=False
        ):
            if shot_data is not None:
                num_success += 1
                # stamp workflow metadata in the main process, as under
                # spawn/forkserver each worker would resolve its own time
                shot_data.attrs.update(get_metadata())
                output_setting.output_shot(
                    OutputSettingParams(
                        shot_id=shot_id,
                        result=shot_data,
                        tokamak=tokamak,
                    )
                )
    took += time.time()

    # log stop
    total = len(shotlist_list)
    percent_success = num_success / total * 100
    logger.info(
        "Completed workflow: "
        "retrieved {num_success:,}/{total:,} shots ({percent_success:.2f}%) "
        "in {elapsed} ({each:.3f} s/shot)",
        num_success=num_success,
        total=total,
        percent_success=percent_success,
        elapsed=get_elapsed_time(took),
        each=took / total,
    )
    logger.debug(
        "Completed workflow: RSS = {:,.1f} MB, MaxRSS = {:,.1f} MB", *get_rss()
    )

    results = output_setting.get_results()
    logger.debug(
        "Obtained results: RSS = {:,.1f} MB, MaxRSS = {:,.1f} MB",
        *get_rss(),
    )

    output = output_setting.to_disk()

    if artifacts:
        return results, {
            "config": json_file_path,
            "folder": get_temporary_folder(),
            "log": log_settings.file_path,
            "output": output,
        }

    return results


def get_database(
    tokamak: Tokamak = None,
) -> ShotDatabase:
    """
    Get the shot database for the tokamak.
    """
    tokamak = resolve_tokamak_from_environment(tokamak)
    return ShotDatabase.from_config(tokamak=tokamak)


def get_process_connection(
    tokamak: Tokamak = None,
) -> ProcessConnection:
    """
    Get the process-level data connection for the tokamak.
    """
    tokamak = resolve_tokamak_from_environment(tokamak)

    inout_cfg = config(tokamak).inout
    if "mds" in inout_cfg:
        return ProcessMDSConnection.from_config(tokamak=tokamak)

    if "xarray" in inout_cfg:
        return ProcessXarrayConnection.from_config(tokamak=tokamak)

    raise ValueError("No valid MDSplus or xarray connection found.")


def _get_database_instance(tokamak, database_initializer):
    """
    Create database instance
    """
    if database_initializer:
        return database_initializer()
    return get_database(tokamak)


def _get_connection_instance(tokamak, connection_initializer):
    """
    Create process connection instance
    """
    if connection_initializer:
        return connection_initializer()
    return get_process_connection(tokamak)


def run(
    tokamak: Tokamak | None,
    methods: list[str] | None,
    columns: list[str] | None,
    shots: ShotlistSettingType | None,
    efit_tree: NicknameSettingType,
    time_base: TimeSettingType,
    output: OutputSettingType,
    processes: int,
    log_level: LogSettingsType,
    artifacts: bool,
) -> Any | Tuple[Any, Dict]:
    """
    Retrieve shot data using a simplified and flattened interface to `get_shots_data`.

    Parameters
    ----------
    tokamak : Tokamak | None
        Device to retrieve data for. If None or empty, infer it from the
        configuration or environment.
    methods : list[str] | None
        Names of physics methods to run. None or an empty list adds no method
        selection; if neither methods nor columns are specified, run all methods.
    columns : list[str] | None
        Names of columns to retrieve. A non-empty list selects the methods that
        produce those columns and limits the returned data to those columns.
    shots : ShotlistSettingType | None
        Shot selection. If None or empty, use the first configured test shot list
        for the tokamak.
    efit_tree : NicknameSettingType
        EFIT tree name, nickname, or setting used to select the tree for each shot.
    time_base : TimeSettingType
        Timebase to which the retrieved data is interpolated.
    output : OutputSettingType
        Output format, destination path, or output setting. A list requests
        multiple outputs.
    processes : int
        Maximum number of worker processes to use.
    log_level : LogSettingsType | dict[str, Any] | None
        Console log level or full logging settings. None uses the configured
        logging defaults.
    artifacts : bool
        Whether to include paths to the workflow artifacts in the return value.

    Returns
    -------
    results
        Results in the requested output format. If `artifacts` is True, return
        `(results, artifacts)` with a dictionary containing the `config`,
        `folder`, `log`, and `output` paths. Return None if there are no shots or
        no worker processes to run.
    """

    if not tokamak:
        tokamak = resolve_tokamak_from_environment()
    if not shots:
        shots, *_ = config(tokamak).tests.shots.values()
    methods = methods or None
    columns = columns or None

    sett = RetrievalSettings(
        efit_nickname_setting=efit_tree,
        time_setting=time_base,
        run_methods=methods,
        run_columns=columns,
        only_requested_columns=columns is not None,
    )

    return get_shots_data(
        tokamak=tokamak,
        shotlist_setting=shots,
        retrieval_settings=sett,
        num_processes=processes,
        log_settings=log_level,
        output_setting=output,
        artifacts=artifacts,
    )


def cli():
    """
    simple argument parser.
    """

    parser = argparse.ArgumentParser()

    parser.add_argument("shots", nargs="*")
    parser.add_argument("-t", "--tokamak", type=str)
    parser.add_argument("-m", "--methods", type=str, action="append")
    parser.add_argument("-c", "--columns", type=str, action="append")
    parser.add_argument("-e", "--efit-tree", type=str, default="disruption")
    parser.add_argument("-b", "--time-base", type=str, default="disruption_warning")
    parser.add_argument("-o", "--output", type=str, default="dataset")
    parser.add_argument("-p", "--processes", type=int, default=1)
    parser.add_argument(
        "-l", "--log-level", type=str, default=config().log.console_level
    )
    parser.add_argument("-a", "--artifacts", action="store_true")

    args = vars(parser.parse_args())
    out = run(**args)

    if out is None:
        return 2

    if args["artifacts"]:
        out, artifacts = out
        print(json.dumps(artifacts))
    else:
        print(out)

    return 2 if out is None else len(out) == 0


if __name__ == "__main__":
    sys.exit(cli())
