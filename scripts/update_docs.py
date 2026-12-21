#!/usr/bin/env python3

"""Generate per-machine data-product tables from machine ``config.toml`` files."""

import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MACHINE_DIR = ROOT / "disruption_py" / "machine"
OUTPUT_DIR = ROOT / "docs" / "devices"

# Optional display names per machine directory (default: dir name)
NAMES = {
    "cmod": "C-Mod",
    "d3d": "DIII-D",
    "east": "EAST",
    "generic": "Generic",
    "hbtep": "HBT-EP",
    "mast": "MAST",
}


def format_num(x) -> str:
    """
    Format a number compactly for display in the validity range column.

    Uses general format (``%g``) and then strips the zero padding and ``+`` sign
    that Python adds to exponents, so ``5e+06`` is rendered as ``5e6``.

    Parameters
    ----------
    x : float or int
        Number to format.

    Returns
    -------
    str
        Compact representation of `x`.

    Notes
    -----
    General format keeps six significant digits and only switches to exponent
    notation for exponents below -5 or at least 6, so ``300000.0`` stays
    ``300000`` while ``5000000.0`` becomes ``5e6``. Non-finite values are passed
    through as ``inf``, ``-inf`` and ``nan``.

    Examples
    --------
    >>> format_num(5000000.0)
    '5e6'
    >>> format_num(0.2e20)
    '2e19'
    >>> format_num(1e-5)
    '1e-5'
    >>> format_num(0.025)
    '0.025'
    >>> format_num(float("inf"))
    'inf'
    """
    mantissa, _, exponent = f"{x:g}".partition("e")
    return f"{mantissa}e{int(exponent)}" if exponent else mantissa


def make_section(title: str, attributes: dict) -> str:
    """
    Build a markdown section containing a table of parameters.

    Parameters
    ----------
    title : str
        Section title, written as a level-2 heading (``## title``).
    attributes : dict
        Mapping of parameter name to its metadata, as found under
        ``physics.attributes`` in a machine ``config.toml``. Each value is a
        mapping that may contain the keys ``description``, ``units``,
        ``validity``, ``latex``, and ``origin``; ``validity`` is a
        ``[min, max]`` list of numbers and ``origin`` is a list of strings.

    Returns
    -------
    str
        Markdown for the heading followed by a table with the columns Parameter,
        LaTeX, Description, Units, Validity Range, and Origin,
        terminated by a newline.

    Notes
    -----
    Rows are sorted by parameter name. A missing ``description``, ``units``,
    ``validity``, ``latex``, or ``origin`` is shown as ``-``. Origin
    lists are rendered as comma-separated strings. Pipe characters in text
    fields are escaped with a backslash so that they do not split the table
    cell. Validity bounds are formatted with `format_num`.
    """
    lines = [
        f"# {title} Data Variables",
        "",
        "<table>",
        " <thead>",
        "  <tr>",
        "   <th>Parameter</th>",
        "   <th>LaTeX</th>",
        "   <th>Units</th>",
        "   <th>Validity</th>",
        "  </tr>",
        " </thead>",
        " <tbody>",
    ]
    for name, attr in attributes.items():
        origin = attr.get("origin", [])
        if origin:
            origin = " &nbsp; &bull; &nbsp; ".join(origin)
        validity = attr.get("validity", [])
        validity = f"[{', '.join(map(format_num, validity))}]" if validity else "-"
        lines += [
            f" <tr id='{name}'>",
            f"  <td><code>{name}</code></td>",
            f"  <td>${attr.get("latex", "-")}$</td>",
            f"  <td>{attr.get("units", "-")}</td>",
            f"  <td>{validity}</td>",
            " </tr><tr>",
            "  <td colspan=4 style='padding-left: 5em'><strong>Description:</strong> "
            f"<i>{attr.get("description", "-")}</i></td>",
        ]
        if attr.get("imas"):
            lines += [
                " </tr><tr>",
                "  <td colspan=4 style='padding-left: 5em'><strong>IMAS:</strong> "
                f"<code>{attr.get('imas')}</code></td>",
            ]
        lines += [
            " </tr><tr>",
            "  <td colspan=4 style='padding-left: 5em'><strong>Origin:</strong> &nbsp; "
            f"{origin}</td>",
            "</tr>",
        ]
    lines += ["</tbody></table>"]
    return "\n".join(lines) + "\n"


def main():
    """
    Generate one data-products document per machine from ``config.toml`` files.

    Every subdirectory of ``disruption_py/machine`` that has a ``config.toml``
    is read. For each top-level table in the file that defines
    ``physics.attributes``, a data-products table is generated and written to
    ``docs/devices/data-products/<machine>-data-products.md``.

    Returns
    -------
    None

    Raises
    ------
    FileNotFoundError
        If the devices documentation directory does not exist.
    tomllib.TOMLDecodeError
        If a ``config.toml`` is not valid TOML.

    Notes
    -----
    Section titles have the form ``"<name> Data Products"``, where ``<name>``
    comes from `NAMES`. A machine directory missing from `NAMES` falls back to
    its directory name and a note is printed. Machines without a ``config.toml``
    or without ``physics.attributes`` are skipped.
    """
    for machine_dir in sorted(MACHINE_DIR.iterdir()):
        config_file = machine_dir / "config.toml"
        if not config_file.is_file():
            continue
        with open(config_file, "rb") as f:
            toml = tomllib.load(f)
        for cfg in toml.values():
            attributes = cfg.get("physics", {}).get("attributes")
            if not attributes:
                continue
            name = NAMES.get(machine_dir.name)
            if name is None:
                name = machine_dir.name
                print(f"Note: '{machine_dir.name}' not in NAMES, using '{name}'")
            output_file = OUTPUT_DIR / f"{machine_dir.name}.md"
            output_file.write_text(
                make_section(title=name, attributes=attributes),
                encoding="utf-8",
                newline="\n",
            )
            print(f"{machine_dir.name}: {len(attributes)} parameters -> {output_file}")


if __name__ == "__main__":
    main()
