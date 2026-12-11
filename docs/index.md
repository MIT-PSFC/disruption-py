# DisruptionPy

_An open-source physics-based Scientific Framework for Disruption Analysis of Fusion Plasmas for AI/ML applications._

--8<-- "README.md:badges"

--8<-- "README.md:concept"

## Background

--8<-- "README.md:background"

## Workflow

--8<-- "README.md:workflow"

![Schematic flowchart of a typical DisruptionPy workflow (by: Y Wei)](workflow.png){ width="75%" }

_Figure: Schematic flowchart of a typical DisruptionPy workflow (by: Y Wei)._

## Installation
--8<-- "README.md:install"

## Getting Started

--8<-- "README.md:getting_started"

## Examples

The [`examples/`](https://github.com/MIT-PSFC/disruption-py/tree/main/examples) folder of the repository contains ready-to-run scripts.
The EFIT, MDSplus, and SQL examples are also run by the test suite.

<!-- TODO: add a short explanation of when to use each example. -->

=== "Default workflow"

    Usage of `get_shots_data` with all the default arguments explicitly assigned.

    ```python
    --8<-- "examples/defaults.py"
    ```

=== "EFIT"

    ```python
    --8<-- "examples/efit.py"
    ```

=== "MDSplus"

    ```python
    --8<-- "examples/mdsplus.py"
    ```

=== "SQL"

    ```python
    --8<-- "examples/sql.py"
    ```

## Contributing

--8<-- "README.md:contributing"

#### Testing

--8<-- "README.md:testing"

## Acknowledgments

--8<-- "README.md:acknowledgments"

### Development History

--8<-- "README.md:credits"

## Citation

--8<-- "docs/citation.md"