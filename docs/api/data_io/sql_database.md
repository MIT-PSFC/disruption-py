DisruptionPy uses logbook sql databases for convenience when retrieving data from MDSplus. Users may also use DisruptionPy to directly retrieve data from the logbook database's `disruption_warning` tables.


## Retrieving data from the SQL database { .doc .doc-heading }
Here is an example retrieving data from `disruption_warning` or `disruptions` table
```python
--8<--
examples/sql.py
--8<--
```

## Database Class Reference { .doc .doc-heading }

::: disruption_py.inout.sql
    handler: python
	options:
	  heading_level: 3
	  show_root_heading: false
	  show_root_toc_entry: false
	  filters: ["!^_[^_]"]
        
