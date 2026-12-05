"""Check one UTC day from all 19 mechanisms against the MEGAN speciation tables.

Run each mechanism with write_megan_group=.true. and both output formats. Supply
the directory containing MECHANISM/{NETCDF,IOAPI}/emis_bio_*.nc and the ISO date.
An optional --baseline has the same layout. For changed conversion tables, pass
the earlier src/INCLDIR with --baseline-tables and select the mechanisms to compare.
Requires NumPy and netCDF4.
"""
import argparse
import csv
from collections import defaultdict
from datetime import date
from pathlib import Path
import re
import sys

from netCDF4 import Dataset
import numpy as np


TABLES = Path(__file__).resolve().parents[1] / "src" / "INCLDIR"
MECHANISMS = (
    "CB05", "CB6", "CB6_ae7", "CB6r3ae7", "CB6X", "CB7", "CBMZ",
    "SAPRC07", "SAPRC07T", "SAPRC99", "SAPRC99Q", "SAPRC99X", "SAPRCII",
    "RACM", "RACM2", "RADM2", "CRACMM", "CRIv2", "SOAX",
)
LEGACY = {"CB05", "CB6", "CB6_ae7", "SAPRC07", "SAPRC07T", "RACM2", "CRACMM"}


def read_tables(path):
    """Read the indexed Fortran DATA statements, including continuation lines."""
    content = re.sub(r"!.*", "", path.read_text())
    content = re.sub(r"&\s*\n\s*&?", " ", content)
    tables = defaultdict(dict)
    for lhs, rhs in re.findall(r"^\s*DATA\s+([^/\n]+)\s*/([^/\n]+)/", content, re.M | re.I):
        field = lhs.split("(")[0].strip().upper()
        indices = {int(x) for x in re.findall(r"\(\s*(\d+)\s*\)", lhs)}
        assert len(indices) == 1, (path, lhs)
        index = indices.pop()
        assert index not in tables[field], (path, field, index)
        tables[field][index] = [item.strip().strip("'").strip() for item in rhs.split(",")]
    return tables


def rows(tables, field):
    (records,) = [v for k, v in tables.items() if k == field or k.startswith(field + "_")]
    return [records[i] for i in range(1, len(records) + 1)]


def group_speciation(directory=TABLES):
    data = read_tables(directory / "SPC_NOCONVER.EXT")
    groups = [name for name, in rows(data, "MGN_SPC")]
    compounds = [name for name, mw in rows(data, "SPCA_SPC")]
    shares = np.zeros((len(compounds), len(groups)))
    assignments = {}
    for name, compound_id, group, group_id, fraction in rows(data, "SPCA_NAM"):
        compound_id, group_id = int(compound_id), int(group_id)
        assert compounds[compound_id - 1] == name and groups[group_id - 1] == group
        # The native table repeats one identical assignment. Each compound has one share.
        allocation = (group_id, float(fraction))
        assert assignments.setdefault(compound_id, allocation) == allocation
        shares[compound_id - 1, group_id - 1] = float(fraction)
    return groups, compounds, shares


def mechanism_matrix(mechanism, compounds, shares, directory=TABLES, *, check_names=True):
    stem = "CB6_AE7" if mechanism == "CB6_ae7" else mechanism
    species = [name for name, mw in rows(read_tables(directory / f"SPC_{stem}.EXT"), "MECH_SPC")]
    assert len(set(species)) == len(species)
    data = read_tables(directory / f"MAP_CV2{stem}.EXT")
    sources = rows(data, "SPMH_NAM")
    targets = rows(data, "MECH_NAM")
    factors = rows(data, "CONV_FAC")
    assert len(sources) == len(targets) == len(factors)
    matrix = np.zeros((len(species), len(compounds)))
    for (source, source_id), (target, target_id), (factor,) in zip(sources, targets, factors):
        src, dst = int(source_id), int(target_id)
        if dst == 999:
            continue
        assert 1 <= src <= len(compounds) and 1 <= dst <= len(species)
        if check_names:
            assert source == compounds[src - 1] and target == species[dst - 1], (mechanism, source, target)
        matrix[dst - 1, src - 1] += float(factor)
    return species, matrix @ shares


def values(variable):
    array = variable[:]
    assert not np.ma.is_masked(array) and np.isfinite(array).all(), variable.name
    return np.asarray(array)


def identical_fields(actual, expected, label):
    assert actual.dtype == expected.dtype == np.float32, label
    np.testing.assert_array_equal(actual.view(np.uint32), expected.view(np.uint32), err_msg=label)


def read_fields(path, names, day, *, ioapi=False, groups=False):
    with Dataset(path) as nc:
        if ioapi:
            assert list(nc.variables) == ["TFLAG", *names], path
            assert nc.getncattr("VAR-LIST").split() == names and nc.NVARS == len(names)
            assert nc.SDATE == int(day.strftime("%Y%j")) and nc.STIME == 0 and nc.TSTEP == 10000
            flags = np.column_stack((np.full(24, nc.SDATE), np.arange(24) * 10000))
            expected_flags = np.broadcast_to(flags[:, None, :], (24, len(names), 2))
            np.testing.assert_array_equal(values(nc["TFLAG"]), expected_flags)
            dims, units = ("TSTEP", "LAY", "ROW", "COL"), "mol/s"
        else:
            assert list(nc.variables) == ["lat", "lon", "cell_area", "time", *names], path
            np.testing.assert_array_equal(values(nc["time"]), np.arange(24) * 3600)
            assert nc["time"].units == f"seconds since {day} 00:00:00 utc"
            dims = ("time", "south_north", "west_east")
            units = "nmole m-2 s-1" if groups else "mole s-1"
        fields = []
        for name in names:
            var = nc[name]
            assert var.dimensions == dims and var.units.strip() == units, (path, name)
            a = values(var)
            fields.append(a.squeeze(axis=1) if ioapi else a)
        return np.stack(fields)


def write_species_changes(mech, species, current, previous, changes):
    for name, after, before in zip(species, current, previous):
        difference = after.astype("f8") - before
        before_mol = before.sum(dtype="f8") * 3600
        after_mol = after.sum(dtype="f8") * 3600
        change_mol = difference.sum() * 3600
        changes.writerow((mech, name, f"{before_mol:.12g}", f"{after_mol:.12g}", f"{change_mol:.12g}",
                          f"{100 * change_mol / before_mol:.9g}" if before_mol else "",
                          np.count_nonzero(difference), f"{np.abs(difference).max():.9g}"))


def check_reference_grid_and_groups(path, current_group_file, group_name, groups, day, flux):
    with Dataset(current_group_file) as current, Dataset(path / "NETCDF" / group_name) as previous:
        for coord in ("lat", "lon", "cell_area"):
            identical_fields(values(current[coord]), values(previous[coord]), f"reference {coord}")
    for fmt in ("NETCDF", "IOAPI"):
        old_flux = read_fields(path / fmt / group_name, groups, day, groups=True)
        identical_fields(flux, old_flux, f"reference {fmt} groups")


def verify_day(root, baseline, day, mechanisms=MECHANISMS, baseline_tables=None, changes=None):
    groups, compounds, shares = group_speciation()
    if baseline_tables:
        old_groups, old_compounds, old_shares = group_speciation(baseline_tables)
        assert old_groups == groups, "Reference MEGAN emission groups differ"
    stem = f"emis_bio_{day}"
    group_name = f"{stem}_MEGAN_Group.nc"
    first = root / mechanisms[0] / "NETCDF" / group_name
    with Dataset(first) as nc:
        area = values(nc["cell_area"]).astype("f8")
        assert nc["cell_area"].units == "m2" and (area > 0).all()
    flux = read_fields(first, groups, day, groups=True)
    group_moles = flux.astype("f8") * area * 1e-9
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("mechanism", "species", "positive_species", "hours", "rows", "cols",
                     "max_abs_mol_s", "max_relative", "baseline_bitwise"))
    if changes is not None:
        changes.writerow(("mechanism", "species", "before_mol_day", "after_mol_day", "change_mol_day",
                          "change_percent", "changed_cell_hours", "max_abs_change_mol_s_cell"))
    for mech in mechanisms:
        species, coeff = mechanism_matrix(mech, compounds, shares)
        expected = np.einsum("sg,gtyx->styx", coeff, group_moles, optimize=True)
        paths = root / mech
        for fmt in ("NETCDF", "IOAPI"):
            current_groups = read_fields(paths / fmt / group_name, groups, day, groups=True)
            identical_fields(current_groups, flux, f"{mech} {fmt} groups")
        ordinary = f"{stem}_{mech}.nc"
        io_file = f"{stem}_{mech}_IOAPI.nc"
        native = read_fields(paths / "NETCDF" / ordinary, species, day)
        io = read_fields(paths / "IOAPI" / io_file, species, day, ioapi=True)
        identical_fields(native, io, f"{mech} output formats")
        np.testing.assert_allclose(native, expected, rtol=5e-6, atol=0, err_msg=mech)
        positive_species = np.any(native > 0, axis=(1, 2, 3)).sum()
        assert positive_species > 0, mech
        reference = "n/a"
        if baseline is not None and (baseline_tables or changes is not None or mech in LEGACY):
            old = baseline / mech
            previous = read_fields(old / "NETCDF" / ordinary, species, day)
            old_io = read_fields(old / "IOAPI" / io_file, species, day, ioapi=True)
            identical_fields(previous, old_io, f"{mech} reference output formats")
            if baseline_tables:
                # Archived drivers indexed the tables numerically, even where a label disagreed.
                old_species, old_coeff = mechanism_matrix(mech, old_compounds, old_shares, baseline_tables,
                                                          check_names=False)
                assert old_species == species, f"{mech} reference output species differ"
                check_reference_grid_and_groups(old, first, group_name, groups, day, flux)
                old_expected = np.einsum("sg,gtyx->styx", old_coeff, group_moles, optimize=True)
                np.testing.assert_allclose(previous, old_expected, rtol=5e-6, atol=0, err_msg=f"{mech} reference")
                unchanged = np.all(old_coeff == coeff, axis=1)
                identical_fields(native[unchanged], previous[unchanged], f"{mech} unaffected species")
            else:
                identical_fields(native, previous, f"{mech} baseline")
            reference = "yes" if np.array_equal(native.view("u4"), previous.view("u4")) else "no"
            if changes is not None:
                write_species_changes(mech, species, native, previous, changes)
        delta = np.abs(native - expected)
        nonzero = expected != 0
        relative = (delta[nonzero] / np.abs(expected[nonzero])).max()
        writer.writerow((mech, len(species), positive_species, *native.shape[1:],
                         f"{delta.max():.8g}", f"{relative:.8g}", reference))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("date", type=date.fromisoformat)
    parser.add_argument("--mechanisms", nargs="+", choices=MECHANISMS, default=MECHANISMS)
    parser.add_argument("--baseline", type=Path, help="reference output directory")
    parser.add_argument("--baseline-tables", type=Path, help="reference conversion tables for the selected mechanisms")
    parser.add_argument("--changes", type=Path, help="write daily domain totals and changes by species to a TSV file")
    args = parser.parse_args()
    if (args.baseline_tables or args.changes) and not args.baseline:
        parser.error("--baseline-tables and --changes require --baseline")
    if args.changes:
        with args.changes.open("w", newline="") as stream:
            verify_day(args.root, args.baseline, args.date, args.mechanisms, args.baseline_tables,
                       csv.writer(stream, delimiter="\t", lineterminator="\n"))
    else:
        verify_day(args.root, args.baseline, args.date, args.mechanisms, args.baseline_tables)
