"""Verify numerical species keys and light-dependent emission-potential mixing."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "db"))
from calc_GtEFbyET_new import EFS, LDFS, build_lookup


def main():
    species = pd.DataFrame([
        ["tree", *[8.]*19, 1., .8, .5, .2],
        ["tree", *[8.]*19, 1., .8, .5, .2],
        ["grass", *[0.]*19, 0., 0., 0., 0.],
    ], columns=["VegID", *EFS, *LDFS])
    composition = pd.DataFrame([
        ["Tree", 6999, "tree", .25], ["Tree", 6999, "grass", .75],
        ["Herb", 0, "grass", 1.], ["Crop", 2405, "tree", 1.], ["Crop", 2405, "tree", 1.],
    ], columns=["Gtyp", "EcotypeID", "VegID", "SpFrac"])
    table, _, _ = build_lookup(species, composition)
    table = table.set_index("Gtyp")
    np.testing.assert_allclose(table.loc["Tree", EFS], 2.)
    np.testing.assert_allclose(table.loc["Tree", LDFS], [1., .8, .5, .2])
    np.testing.assert_allclose(table.loc["Herb", LDFS], 0.)
    np.testing.assert_allclose(table.loc["Crop", EFS], 8.)
    species.loc[1, "EF1"] = 7.
    try:
        build_lookup(species, composition)
    except ValueError as exc:
        assert "tree" in str(exc)
    else:
        raise AssertionError("conflicting species parameters accepted")
    print("Species key, composition and emission-weighted LDF checks passed")


if __name__ == "__main__":
    main()
