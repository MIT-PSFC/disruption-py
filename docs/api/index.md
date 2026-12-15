# API

This section documents the public Python interfaces used to configure and run
DisruptionPy workflows, retrieve data from supported backends, and implement
physics methods. The pages below are organized from the primary workflow entry
points through the supporting data-access, settings, and physics-method APIs.

Start with [Entry points](entry-points.md) to understand the main interfaces
for running retrieval workflows. Use the remaining sections when you need to
customize a workflow, connect to a particular data source, or extend the
available physics methods.

## API categories

- [Entry points](entry-points.md) describes the top-level functions and
	classes for creating and executing DisruptionPy workflows.
- **Data access** documents the common [Data Connection](data-access/data-connection.md) interface 
    and its implementations for
	[MDSplus](data-access/mds-connection.md),
	[SQL databases](data-access/sql-database.md), and
	[Xarray](data-access/xarray-connection.md).
- **Settings** covers the settings objects that control
	logging, shot selection, time ranges, output handling, nicknames, and data
	retrieval behavior. See [Log Settings](settings/log-settings.md),
	[Nickname Setting](settings/nickname-setting.md),
	[Output Setting](settings/output-setting.md),
	[Retrieval Settings](settings/retrieval-settings.md),
	[Shotlist Setting](settings/shotlist-setting.md), and
	[Time Setting](settings/time-setting.md).
- [Physics methods](physics-methods/overview.md) explains the physics-method
	framework, including [decorators](physics-methods/decorators.md), shared
	[generic methods](physics-methods/generic.md), and machine-specific methods
	for [C-Mod](physics-methods/cmod.md), [DIII-D](physics-methods/d3d.md),
	[EAST](physics-methods/east.md), [HBT-EP](physics-methods/hbtep.md), and
	[MAST](physics-methods/mast.md).
