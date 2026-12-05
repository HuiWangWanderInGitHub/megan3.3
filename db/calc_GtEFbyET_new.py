"""Build the four-growth-form MEGAN lookup from species factors and composition."""
import argparse
from pathlib import Path
import warnings

import pandas as pd


EFS = [f"EF{i}" for i in range(1, 20)]
LDFS = [f"LDF{i}" for i in range(3, 7)]
KEY = ["Gtyp", "EcotypeID"]


def build_lookup(species, composition):
    # Metadata can differ between records with the same numerical parameters.
    species = species.drop_duplicates(["VegID", *EFS, *LDFS])
    conflicts = species.loc[species.VegID.duplicated(keep=False), "VegID"].unique()
    if len(conflicts):
        raise ValueError("Conflicting EF/LDF records for VegID: " + ", ".join(map(str, conflicts)))
    # Two identical assignments of the entire growth form cannot both contribute.
    repeated = composition.duplicated([*KEY, "VegID", "SpFrac"]) & composition.SpFrac.eq(1)
    composition = composition.loc[~repeated].copy()
    missing = sorted(set(composition.VegID) - set(species.VegID))
    if missing:
        warnings.warn("No species EF for " + ", ".join(map(str, missing)) + "; these shares contribute zero.")

    columns = ["VegID", *(["EmissionType"] if "EmissionType" in species else []), *EFS, *LDFS]
    matched = species[columns].merge(composition, on="VegID", how="right", validate="one_to_many")
    values = matched[EFS].mul(matched.SpFrac, axis=0)
    for i, ldf in enumerate(LDFS, 3):
        values[ldf] = values[f"EF{i}"] * matched[ldf]
    totals = values.groupby([matched[k] for k in KEY]).sum()
    for i, ldf in enumerate(LDFS, 3):
        denominator = totals[f"EF{i}"]
        totals[ldf] = totals[ldf].div(denominator.where(denominator > 0)).fillna(0)
    return totals.reset_index(), composition, matched


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--composition-dir", type=Path, default=Path("EF_input_250205"))
    parser.add_argument("--species", type=Path, help="Species EF CSV (default EFv250925.csv in the composition directory)")
    parser.add_argument("--output", type=Path, default=Path("GtEFbyEcotype_growthform_250925.csv"))
    args = parser.parse_args()
    species = pd.read_csv(args.species or args.composition_dir / "EFv250925.csv")
    forms = []
    for name in ("Crop", "Herb", "Shrub", "Tree"):
        data = pd.read_csv(args.composition_dir / f"Speciation{name}241129.csv", usecols=[0, 1, 2])
        data.columns = ["EcotypeID", "VegID", "SpFrac"]
        forms.append(data.assign(Gtyp=name))
    lookup, composition, matched = build_lookup(species, pd.concat(forms, ignore_index=True))
    # Retain the original intermediate CSVs alongside the selected lookup.
    composition.to_csv(args.output.parent / "SpeciationAll.csv", index=False)
    matched.to_csv(args.output.parent / "Speci_EF.csv", index=False)
    lookup.round(3).to_csv(args.output, index=False, header=False, float_format="%.3f")


if __name__ == "__main__":
    main()
