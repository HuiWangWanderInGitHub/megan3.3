# Development log

Entry timestamps are Git commit times in Pacific Standard Time (UTC−08:00). Simulation dates are in UTC.

## 2026-12-04 21:49:43 PST — CB6_ae7 and SAPRC07T mapping corrections

The conversion uses numeric IDs for both the native MEGAN compound and the emitted mechanism species. The following records formerly had a name that disagreed with its ID. The source IDs were checked against the native compound table and the output IDs against each mechanism's species list. All eight corrected assignments use a molar conversion factor of 1. [Native compounds](../src/INCLDIR/SPC_NOCONVER.EXT) · [CB6_ae7 species](../src/INCLDIR/SPC_CB6_AE7.EXT) · [SAPRC07T species](../src/INCLDIR/SPC_SAPRC07T.EXT)

| Mechanism | Map record | Previous effective assignment | Corrected assignment (source ID → target ID) |
|---|---:|---|---|
| `CB6_ae7` | 131 | α-Terpinyl acetate → `ISPD` | α-Terpinyl acetate → `TERP` (197 → 2) |
| `SAPRC07T` | 104 | Linalool → `ALK1` | Linalool → `OLE2` (150 → 9) |
| `SAPRC07T` | 152 | Xylene → `TOLU` | Toluene → `TOLU` (164 → 53) |
| `SAPRC07T` | 153 | Xylene → `CRES` | Phenol → `CRES` (160 → 30) |
| `SAPRC07T` | 154 | Xylene → `CRES` | Eugenol → `CRES` (139 → 30) |
| `SAPRC07T` | 160 | Methyl jasmonate → `OLE1` | trans-Linalool oxide → `OLE1` (152 → 8) |
| `SAPRC07T` | 163 | Pentanal → `MXYL` | trans-2-Octenal → `RCHO` (112 → 18) |
| `SAPRC07T` | 170 | Carbon disulfide → `OCS` | Carbonyl sulfide → `OCS` (172 → 52) |

Three further SAPRC07T records had spelling errors only. Rows 140, 141 and 161 now use the native names `hexenal_c3`, `hexenal_t2` and `1_pentanol`. Their IDs (143, 144 and 115) already selected the intended compounds. [CB6_ae7 conversion table](../src/INCLDIR/MAP_CV2CB6_AE7.EXT) · [SAPRC07T conversion table](../src/INCLDIR/MAP_CV2SAPRC07T.EXT)

The CB6_ae7 row for α-terpinyl acetate names the same `TERP` surrogate used for linalool and 1,8-cineole in that table. In SAPRC07T, the linalool row names the reactive alkene group `OLE2`, and trans-2-octenal names the higher aldehyde group `RCHO`. Xylene has its own three isomer assignments in rows 148–150. [EPA CMAQ CB6_ae7 mapping](https://github.com/USEPA/CMAQ/blob/13c473c8e834ca6ee5fcff468e16b015362e83be/CCTM/src/biog/megan3/MAP_CV2CB6_AE7.EXT) · [EPA CMAQ SAPRC species definitions](https://github.com/USEPA/CMAQ/blob/13c473c8e834ca6ee5fcff468e16b015362e83be/CCTM/src/MECHS/mechanism_information/saprc07tic_ae7i_aq/saprc07tic_ae7i_aq_species_table.md)

For the sulfur entry, the native table assigns 76.14 g/mol to carbon disulfide (171) and 60.08 g/mol to carbonyl sulfide (172). The explicit `OCS` field represents carbonyl sulfide. SAPRC07T also includes this compound in the aggregate `TRS` field. [EPA CMAQ native MEGAN compounds](https://github.com/USEPA/CMAQ/blob/13c473c8e834ca6ee5fcff468e16b015362e83be/CCTM/src/biog/megan3/SPC_NOCONVER.EXT) · [NIST carbonyl sulfide](https://webbook.nist.gov/cgi/cbook.cgi?ID=C463581)

### RECAP validation on Casper

Casper reran `CB6_ae7` and `SAPRC07T` with the previous and corrected tables for June 10, 2021 UTC on the southern California RECAP grid (32 × 18 cells at 4 km). Both versions used the same MCIP inputs and 240 hours of preceding meteorology. Each daily total sums the grid-cell rates in mol/s across the domain and multiplies each of the 24 hourly rates by 3,600 s. Two of 37 CB6_ae7 fields and eight of 56 SAPRC07T fields changed. The other 83 fields, including isoprene in both mechanisms, matched bit for bit. NetCDF and I/O API gave bit-identical species fields for both runs.

| Mechanism | Species | Before (mol/day) | After (mol/day) | Change (mol/day) | Change (%) |
|---|---|---:|---:|---:|---:|
| `CB6_ae7` | `TERP` | 84,146.41 | 84,230.10 | +83.69 | +0.10 |
| `CB6_ae7` | `ISPD` | 9,658.44 | 9,574.74 | -83.69 | -0.87 |
| `SAPRC07T` | `ALK1` | 23,678.61 | 20,471.03 | -3,207.58 | -13.55 |
| `SAPRC07T` | `OLE1` | 3,648.86 | 3,578.75 | -70.11 | -1.92 |
| `SAPRC07T` | `OLE2` | 20,719.95 | 23,927.53 | +3,207.58 | +15.48 |
| `SAPRC07T` | `RCHO` | 3,537.51 | 3,594.38 | +56.86 | +1.61 |
| `SAPRC07T` | `CRES` | 1,402.23 | 1,542.45 | +140.22 | +10.00 |
| `SAPRC07T` | `MXYL` | 80.28 | 23.42 | -56.86 | -70.83 |
| `SAPRC07T` | `OCS` | 48.40 | 145.20 | +96.80 | +200.00 |
| `SAPRC07T` | `TOLU` | 70.11 | 140.22 | +70.11 | +100.00 |

Reconstructing the signed change in every cell and hour from the native group fluxes and the corrected compound shares gave a maximum absolute residual of 1.63 × 10⁻⁹ mol/s per cell. The 19 native group diagnostics matched bit for bit before and after the fixes. [Commit `2d04076`](https://github.com/HuiWangWanderInGitHub/megan3.3/commit/2d040768fe0f4729d383c219cd0da06334193d8f)

## 2026-12-04 21:39:07 PST — Namelist selection for 19 chemical mechanisms

`SOAX` maps sesquiterpenes to `SQT`. In `SAPRC99Q` and `SAPRC99X`, pentanal maps to `RCHO` and heptanone to `OLE2`. These assignments follow the target names in the bundled conversion tables.

The common MEGAN speciation table supplies no emission fraction for delta-selinene (`selinene_d`, ID 67). [Common speciation table](../src/INCLDIR/SPC_NOCONVER.EXT)

All 19 mechanisms ran on NCAR Casper for June 10, 2021 UTC, on the southern California RECAP grid (32 × 18 cells at 4 km), using MCIP and the preceding 240 hours of meteorology. Every hourly species field agreed bit for bit between NetCDF and I/O API. Recomputing emissions from the group diagnostic, grid-cell area and speciation tables gave a maximum relative difference of 2.06 × 10⁻⁶. For the original seven mechanisms, the species fields in both formats were bit-for-bit identical to outputs from the previous driver. [Commit `ceab54d`](https://github.com/HuiWangWanderInGitHub/megan3.3/commit/ceab54dae531bee1b2b3284c4a8315a4cf201ff6)
