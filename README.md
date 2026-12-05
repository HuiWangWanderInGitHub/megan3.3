# MEGAN v3.3 Fortran

A Fortran implementation of **MEGAN v3.3** for calculating gridded biogenic VOC emissions driven by WRF or MCIP meteorology.

## Main Features

- Hourly vegetation VOC emission calculations
- WRF and I/O API-format MCIP meteorological forcing
- PREP-MEGAN preprocessing for vegetation, LAI, ecotype, and emission factors
- Canopy light- and temperature-response calculations
- Optional flower and litter emission adjustments
- Mapping of MEGAN emission groups to chemical mechanisms
- NetCDF or CMAQ/IOAPI output

Supported chemical mechanisms:

`CB05`, `CB6`, `CB6_ae7`, `RACM2`, `SAPRC07`, `SAPRC07T`, and `CRACMM`.

> **Soil VOC and soil NOx emissions are under development.**  
> Use `run_bdsnp = .false.` for the current standard vegetation-VOC calculation. Setting `run_bdsnp = .true.` activates the soil-data interface, but soil emissions are not yet added to the model output.

## Workflow

```text
User vegetation / LAI data
          |
      PREP-MEGAN
          |
          +--> prep_mgn_static.nc
          +--> prep_mgn_dynamic.nc
          |
WRF or MCIP meteorology
          |
      MEGAN VOC
          |
Chemical mechanism mapping
          |
    NetCDF / IOAPI
```

If either PREP file is missing, or `prep_megan_flag = .true.`, the first run creates the static and dynamic files and exits. To calculate emissions, run the same namelist again with `prep_megan_flag = .false.`.

## Build and run

Build from source to enable MCIP input. The executable bundled in `exe/` predates this feature. The Makefile defaults to Intel `ifx` and requires compatible NetCDF-C, NetCDF-Fortran, HDF5, and CMAQ I/O API libraries. Check `NETCDF` and `IOAPI_DIR` in `src/Makefile` against your environment. Edit the namelist for your inputs, then build and run from the repository root.

```sh
make -C src
cd work
../exe/megan_v3.3.exe < namelist_megan
```

Input and output paths are relative to the run directory unless specified as absolute paths. [Example namelist](work/namelist_megan)

## Namelist

The first two groups are `&megan_nl` and `&prep_megan_nl`. The input grid determines how to specify the window.

| Run | Meteorology | Window selection |
|---|---|---|
| WRF (default) | `met_files` points to WRF output. PREP uses `wrf_static_file`. | Supply `&windowdefs` with indices on the WRF grid, as in existing WRF namelists. |
| MCIP full domain | Set `met_format='MCIP'` and supply GRIDCRO2D, METCRO2D, and METCRO3D. | Omit the entire `&windowdefs` group. MEGAN starts at `(1,1)` and reads `COL` and `ROW` from GRIDCRO2D. |
| MCIP subdomain | Use the same three MCIP inputs. | Append `&windowdefs` with all four values relative to GRIDCRO2D. |

### `&megan_nl`

Main runtime options:

| Option | Description |
|---|---|
| `start_date` | First simulation hour, `YYYY-MM-DD HH:MM:SS` |
| `end_date` | End boundary of the simulation |
| `met_format` | `WRF` (default) or `MCIP` |
| `met_files` | WRF or MCIP METCRO2D file or filename template |
| `wrf_static_file` | WRF grid file used by PREP in WRF mode |
| `mcip_grid_file` | MCIP GRIDCRO2D file containing the cross-point coordinates |
| `mcip_met3d_files` | MCIP METCRO3D file or filename template |
| `mcip_temp_var` | Near-surface temperature variable in METCRO2D, default `TEMP2` |
| `mechanism` | Chemical mechanism used for species mapping |
| `static_file` | PREP-MEGAN static file |
| `dynamic_file` | PREP-MEGAN dynamic file |
| `prep_megan_flag` | Force PREP-MEGAN preprocessing when `.true.` |
| `run_flower` | Enable flower emission adjustment (Under development) |
| `run_litter` | Enable litter emission adjustment (Under development) |
| `run_bdsnp` | Enable the soil-emission development interface |
| `output_format` | `NETCDF` or `IOAPI` |
| `output_dir` | Output directory |
| `griddesc_file` | CMAQ `GRIDDESC` file for IOAPI output |
| `ioapi_gridname` | Grid name in `GRIDDESC` |
| `write_megan_group` | Write optional MEGAN-group diagnostic output |

Example:

```fortran
run_bdsnp = .false.
output_format = 'IOAPI'
```

There is **no LSM option** in the namelist.

### MCIP meteorology

This full-domain example runs one day using existing PREP files with 12 LAI records. Adjust the paths, dates, and `nlai` for your input data.

```fortran
&megan_nl
  start_date       = '2021-05-28 00:00:00',
  end_date         = '2021-05-29 00:00:00',
  met_format       = 'MCIP',
  met_files        = 'mcip/METCRO2D_<YYYYMMDD>.nc',
  mcip_met3d_files = 'mcip/METCRO3D_<YYYYMMDD>.nc',
  mcip_grid_file   = 'mcip/GRIDCRO2D.nc',
  static_file      = 'prep_mgn_static.nc',
  dynamic_file     = 'prep_mgn_dynamic.nc',
  output_format    = 'NETCDF',
/
&prep_megan_nl
  nlai = '12',
/
```

Both meteorology templates accept `<date>` (YYYY-MM-DD), `<YYYYMMDD>`, and `<time>` (HH:00:00). A literal filename can hold multiple days. The driver looks up the requested UTC hour in each file's I/O API `TFLAG` independently, including at midnight. Supply the file for the calendar date of each requested hour when using a daily template.

For both WRF and MCIP, the VOC driver uses the preceding 24 hours of surface air temperature, PPFD and wind and an independent 240-hour mean air temperature. Before the first emission hour it reads up to ten days of consecutive surface records available through `met_files`. The log reports the number found. When coverage is shorter, each average uses its available hours. The first hour uses its current forcing if there is no history. Provide ten preceding days to reproduce the history of a continuous run. MCIP needs only METCRO2D for these preceding hours.

| Model input | MCIP field | Units |
|---|---|---|
| Latitude and longitude | GRIDCRO2D `LAT`, `LON` | degrees |
| Near-surface temperature | METCRO2D `TEMP2`, or set `mcip_temp_var='TEMP1P5'` for older 1.5 m data | K |
| 10 m wind speed | METCRO2D `WSPD10` | m s⁻¹ |
| Downward shortwave radiation | METCRO2D `RGRND` | W m⁻² |
| Air pressure | METCRO3D `PRES`, layer 1 | Pa |
| Water vapor mixing ratio | METCRO3D `QV`, layer 1 | kg kg⁻¹ |

These field choices follow MEGAN 3.21 `MET2MGN/readmcip.f`. Both inputs use the 3.3 shortwave-to-PPFD conversion (0.5 × 4.5). MCIP pressure and humidity refer to the lowest model layer. WRF uses surface pressure and the 2 m mixing ratio. These heights can lead to different emissions for meteorology from the same WRF simulation. [CMAQ meteorological input definitions](https://github.com/USEPA/CMAQ/blob/main/DOCS/Users_Guide/CMAQ_UG_ch04_model_inputs.md#47-meteorological-inputs-processed-for-the-cmaq-system-using-mcip)

METCRO2D and METCRO3D must share the horizontal grid of GRIDCRO2D. Both PREP files must match the selected window in dimensions and cell centers. If MCIP already covers exactly the domain previously cropped from WRF, those PREP files can be reused with the full-domain configuration. For IOAPI output choose the GRIDDESC entry for that same window.

PREP can generate the static and dynamic files directly from GRIDCRO2D and the usual vegetation inputs on square Lambert conformal, polar stereographic, and equatorial Mercator grids (I/O API GDTYP 2, 6, and 7). After PREP finishes, set `prep_megan_flag=.false.` and run the same namelist again. To reuse an existing matching pair, point `static_file` and `dynamic_file` at those files.

### `&prep_megan_nl`

Vegetation and LAI inputs:

| Option | Description |
|---|---|
| `nlai` | Number of annual LAI records. Determines the calendar and the leaf-age interval. Must match the LAI dimension in the PREP dynamic file. |
| `lai_scale_factor` | Scale factor applied to LAI |
| `eco_glb` | Ecotype dataset |
| `ctf_glb` | Annual ESA CCI NetCDF file with six canopy covers, e.g. `ESACCI_GF_1km_2020.nc` |
| `lai_glb` | User-prepared LAI dataset |
| `GtEcoEF` | Emission-factor lookup table |

Set `ctf_glb` to the canopy file for the desired year and remove `grf_glb` from older namelists. Each field contains unpacked percentages of the whole grid cell on `(lat, lon)`. PREP accepts either latitude order and gives declared missing pixels zero cover in the area-weighted sum. Partly vegetated cells retain their uncovered area.

PREP opens the canopy file once and reads each field over the source window covered by the model grid. The static file stores six fractions in MEGAN order, `NEEDTR`, `TROPBE`, `BROADTR`, `SHRUB`, `GRASS`, and `CROP`. Layer 7 stores total tree cover, the sum of layers 1–3. PREP weights ecotypes by their projected overlap area. Growth-form shares on vegetated ground weight the emission factors. For each of the four monoterpene groups the mixed light-dependent fraction is Σ(share × EF × LDF) / Σ(share × EF) at each aggregation level, with zero assigned when the group EF is zero. Bare cells have zero integrated factors. The `CTF` variable records the canopy input path in its `source_file` attribute.

For `nlai='36'` each calendar month has three records covering days 1–10, 11–20 and 21 through month end. June 10 uses record 16 and June 20 uses record 17. The final February period has eight or nine days. The leaf-age calculation uses the selected period's length. The driver wraps the previous LAI record across January 1.

| Other `nlai` values | LAI periods |
|---|---|
| 1, 2, 3, 4, 6, 12 | One or more whole calendar months per record |
| 24 | Days 1–15 and 16 through month end |
| 23 or 46 | 16-day or 8-day blocks from January 1, with a shorter final block |
| 365 or 366 | Daily climatology. A 365-record file repeats February 28 on leap day. A 366-record file skips its leap-day record in ordinary years. |
| Other counts from 1 through 366 | Consecutive blocks distributed evenly over the actual year |

The source LAI variables are named `lai01`, `lai02`, …, `lai100`, etc. PREP applies `lai_scale_factor` once.

The example namelist uses the updated four-growth-form lookup in `db/GtEFbyEcotype_growthform_250925.csv`. For another release, rebuild its lookup from its own species and composition files. The builder collapses numerical duplicates for the same species ID and reports conflicting records. Run this example from `db/` with an existing output directory.

```sh
python calc_GtEFbyET_new.py --species EF_input_250205/EFv250523.csv \
  --composition-dir EF_input_250205 --output /path/to/run/GtEFbyEcotype_growthform_250523_corrected.csv
```

Set `GtEcoEF` to the new table and regenerate the PREP static file to use the revised ecotype and LDF weights. Previously prepared static files contain the weights used when they were created.

When switching canopy files, select new `static_file` and `dynamic_file` output names and run PREP once. PREP writes both files. Set `prep_megan_flag=.false.` for the subsequent emissions run. LAI comes from `lai_glb`.

The following datasets are used only when `run_bdsnp = .true.` and are reserved for future soil VOC and soil NOx development:

- `clim_glb` — arid-soil information
- `land_glb` — soil/land-type information
- `ndep_glb` — nitrogen deposition
- `fert_glb` — fertilizer input

When `run_bdsnp = .true.`, PREP-MEGAN also prepares `arid`, `landtype`, `NDEP`, and `NFERT`.

### `&windowdefs`

Defines the window on the selected meteorological grid.

| Option | Description |
|---|---|
| `x0` | Starting west-east index |
| `y0` | Starting south-north index |
| `ncolsin` | Number of west-east grid cells |
| `nrowsin` | Number of south-north grid cells |

`x0` and `y0` are **1-based**. For example, to select columns 3–12 and rows 2–6 on the input grid, append this group.

```fortran
&windowdefs
  x0 = 3, y0 = 2, ncolsin = 10, nrowsin = 5,
/
```

## Simulation period

```fortran
start_date = '2021-05-28 00:00:00'
end_date   = '2021-05-31 00:00:00'
```

This produces daily emissions for May 28, May 29, and May 30.

## Output

For standard NetCDF output:

```fortran
output_format = 'NETCDF'
```

For CMAQ/IOAPI output:

```fortran
output_format  = 'IOAPI'
griddesc_file  = 'GRIDDESC_Kai'
ioapi_gridname = 'M_04_08CA'
```

IOAPI files are written directly by the Fortran program; an external shell script is not required to define the grid during execution.

## Test the meteorological inputs

With NumPy and SciPy available, run the regression from the repository root after building the executable.

```sh
python tests/compare_met_inputs.py exe/megan_v3.3.exe
```

The test generates two days of synthetic meteorology spanning a leap day. It compares hourly emissions for equivalent WRF and MCIP subdomains, compares automatic and explicit MCIP full-domain runs, and checks errors for inconsistent grids, invalid windows, missing records, and incompatible units.

To check canopy preprocessing with NumPy and netCDF4, run `python tests/check_canopy_input.py exe/megan_v3.3.exe`. The test checks all seven static CTF layers, ecotype overlap areas, zero emitters and EF-weighted LDFs. Run `python tests/check_ef_lookup.py` to exercise the species lookup builder (pandas and NumPy). After building the model, run `make -C src check-response` to check the LAI calendar, rolling windows and VOC response.

## Development Status

The current model calculates **vegetation VOC emissions**. The soil interface is retained for future development of:

- Soil VOC emissions
- Soil NOx emissions

These soil emissions are currently disabled and are not included in model output.
