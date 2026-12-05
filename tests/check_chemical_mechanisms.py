"""Check one UTC day from all 19 mechanisms against the MEGAN speciation tables.

Run each mechanism with write_megan_group=.true. and both output formats. Supply
the directory containing MECHANISM/{NETCDF,IOAPI}/emis_bio_*.nc and the ISO date.
An optional --baseline has the same layout for the original seven mechanisms.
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


def group_speciation():
    data = read_tables(TABLES / "SPC_NOCONVER.EXT")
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


def mechanism_matrix(mechanism, compounds, shares):
    stem = "CB6_AE7" if mechanism == "CB6_ae7" else mechanism
    species = [name for name, mw in rows(read_tables(TABLES / f"SPC_{stem}.EXT"), "MECH_SPC")]
    assert len(set(species)) == len(species)
    data = read_tables(TABLES / f"MAP_CV2{stem}.EXT")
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
        if mechanism not in LEGACY:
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


def verify_day(root, baseline, day):
    groups, compounds, shares = group_speciation()
    stem = f"emis_bio_{day}"
    group_name = f"{stem}_MEGAN_Group.nc"
    first = root / "CB05" / "NETCDF" / group_name
    with Dataset(first) as nc:
        area = values(nc["cell_area"]).astype("f8")
        assert nc["cell_area"].units == "m2" and (area > 0).all()
    flux = read_fields(first, groups, day, groups=True)
    group_moles = flux.astype("f8") * area * 1e-9
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("mechanism", "species", "positive_species", "hours", "rows", "cols",
                     "max_abs_mol_s", "max_relative", "baseline_bitwise"))
    for mech in MECHANISMS:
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
        if baseline is not None and mech in LEGACY:
            old = baseline / mech
            identical_fields(native, read_fields(old / "NETCDF" / ordinary, species, day), f"{mech} old NetCDF")
            identical_fields(io, read_fields(old / "IOAPI" / io_file, species, day, ioapi=True), f"{mech} old I/O API")
            reference = "yes"
        delta = np.abs(native - expected)
        nonzero = expected != 0
        relative = (delta[nonzero] / np.abs(expected[nonzero])).max()
        writer.writerow((mech, len(species), positive_species, *native.shape[1:],
                         f"{delta.max():.8g}", f"{relative:.8g}", reference))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("date", type=date.fromisoformat)
    parser.add_argument("--baseline", type=Path, help="reference output directory for the original seven")
    args = parser.parse_args()
    verify_day(args.root, args.baseline, args.date)
