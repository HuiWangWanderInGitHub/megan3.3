"""Run a two-day WRF/MCIP regression with a compiled MEGAN executable (NumPy/SciPy)."""
import argparse
from datetime import datetime, timedelta
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.io import netcdf_file


START = datetime(2020, 2, 28)
ROWS, COLS = 3, 4
Y, X = np.indices((ROWS, COLS))
LAT, LON = 34 + Y * .04, -119 + X * .04
WINDOW = np.s_[1:, 1:3]
SUBDOMAIN = '&windowdefs\nx0=2, y0=2, ncolsin=2, nrowsin=2\n/\n'
GEOMETRY = dict(GDTYP=2, XCELL=4000., YCELL=4000., XORIG=-8000., YORIG=-6000.,
                XCENT=-119., YCENT=34., P_ALP=30., P_BET=60., P_GAM=-119.)


def variable(nc, name, dims, values, units=None, dtype='f'):
    var = nc.createVariable(name, dtype, dims.split())
    if units:
        var.units = units
    var[:] = values
    return var


def mcip_file(path, hours, layers, fields):
    with netcdf_file(path, 'w') as nc:
        for name, size in [('TSTEP', len(hours)), ('DATE-TIME', 2), ('VAR', len(fields)),
                           ('LAY', layers), ('ROW', ROWS), ('COL', COLS)]:
            nc.createDimension(name, size)
        for key, value in GEOMETRY.items():
            setattr(nc, key, value)
        stamps = [START + timedelta(hours=h) for h in hours]
        flags = [[int(t.strftime('%Y%j')), t.hour * 10000] for t in stamps]
        variable(nc, 'TFLAG', 'TSTEP VAR DATE-TIME', np.array(flags)[:, None, :], dtype='i')
        for name, (values, units) in fields.items():
            data = np.broadcast_to(values, (len(hours), layers, ROWS, COLS)).astype("f4")
            if layers > 1:
                data[:, 1:] *= 0.5  # catch accidentally reading an upper layer
            variable(nc, name, 'TSTEP LAY ROW COL', data, units)


def met_fields(hours):
    h = np.array(hours)[:, None, None]
    return dict(T2=291 + h * .2 + Y + X * .3,
                SWDOWN=40 + (h % 24) * 12 + 4 * X + Y,
                PSFC=99500 + h + Y * 20 + X * 7,
                Q2=.008 + h * .00001 + X * .0003 + Y * .00005,
                U10=3 * (1. + X + h % 3) + Y * 0., V10=4 * (1. + X + h % 3) + Y * 0.)


def wrf_file(path, hours):
    with netcdf_file(path, 'w') as nc:
        for k, v in dict(Time=len(hours), DateStrLen=19, bottom_top=2,
                         south_north=ROWS, west_east=COLS).items():
            nc.createDimension(k, v)
        nc.DX, nc.DY = 4000., 4000.
        dates = [(START + timedelta(hours=h)).strftime('%Y-%m-%d_%H:%M:%S') for h in hours]
        variable(nc, 'Times', 'Time DateStrLen', np.array([list(d) for d in dates]), dtype='c')
        for name, val in dict(XLAT=LAT, XLONG=LON, **met_fields(hours)).items():
            variable(nc, name, 'Time south_north west_east', val)


def prep_files(root, window):
    xy = 'south_north west_east'
    rows, cols = LAT[window].shape
    for name in ('static', 'dynamic'):
        with netcdf_file(root / f'{name}.nc', 'w') as nc:
            nc.createDimension('west_east', cols)
            nc.createDimension('south_north', rows)
            variable(nc, 'lat', xy, LAT[window])
            variable(nc, 'lon', xy, LON[window])
            if name == 'static':
                for dim, size in [('canopy', 6), ('ef', 19), ('ldf', 4)]:
                    nc.createDimension(dim, size)
                variable(nc, 'cell_area', xy, 4000.**2)
                variable(nc, 'CTF', 'canopy ' + xy, 1 / 6)
                variable(nc, 'EFS', 'ef ' + xy, 1 + np.arange(19)[:, None, None] * .1)
                variable(nc, 'LDF', 'ldf ' + xy, .5)
            else:
                nc.createDimension('time', 12)
                variable(nc, 'LAI', 'time ' + xy, 3.)


def run(exe, root, mode, expected_error=None, options='', window_group=SUBDOMAIN, output_dir=None,
        start='2020-02-28 00:00:00', nlai=12):
    output_dir = output_dir or mode
    (root / output_dir).mkdir(exist_ok=True)
    config = """met_files='wrf_<date>'""" if mode == 'wrf' else """
met_format='MCIP', met_files='METCRO2D_<YYYYMMDD>', mcip_met3d_files='METCRO3D',
mcip_grid_file='GRIDCRO2D'"""
    namelist = f"""&megan_nl
start_date='{start}', end_date='2020-03-01 00:00:00',
{config}, static_file='static.nc', dynamic_file='dynamic.nc', mechanism='CB05',
output_format='NETCDF', output_dir='{output_dir}', {options}
/
&prep_megan_nl
nlai='{nlai}'
/
{window_group}"""
    result = subprocess.run([exe], cwd=root, input=namelist, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if expected_error:
        assert result.returncode and expected_error in result.stdout, result.stdout[-2000:]
    else:
        assert result.returncode == 0, result.stdout[-2000:]
    return result.stdout


def compare_outputs(left, right, window, dates=('2020-02-28', '2020-02-29')):
    for date in dates:
        for group in ('CB05', 'MEGAN_Group'):
            name = f'emis_bio_{date}_{group}.nc'
            with netcdf_file(left / name, mmap=False) as ref, netcdf_file(right / name, mmap=False) as result:
                np.testing.assert_allclose(result.variables['lat'][:], LAT[window])
                np.testing.assert_allclose(result.variables['lon'][:], LON[window])
                assert ref.variables.keys() == result.variables.keys()
                peaks = []
                for key, var in ref.variables.items():
                    expected = var[:]
                    assert np.isfinite(expected).all(), key
                    np.testing.assert_array_equal(result.variables[key][:], expected, err_msg=key)
                    if expected.ndim == 3:
                        peaks.append(float(expected.max()))
                assert max(peaks) > 0, name


def exercise(exe, root):
    mcip_file(root / 'GRIDCRO2D', [0], 1, {'LAT': (LAT, 'degrees_north'), 'LON': (LON, 'degrees_east')})
    for offset in (0, 24):
        # Both surface files include the next midnight. Day 2 is shorter.
        hours = list(range(offset, min(offset + 25, 48)))
        date = START + timedelta(hours=offset)
        wrf_file(root / date.strftime('wrf_%Y-%m-%d'), hours)
        fields = met_fields(hours)
        surface = {'TEMP2': (fields['T2'][:, None], 'K'),
                   'TEMP1P5': (fields['T2'][:, None], 'K'),
                   'WSPD10': (np.hypot(fields['U10'], fields['V10'])[:, None], 'M/S'),
                   'RGRND': (fields['SWDOWN'][:, None], 'WATTS/M**2')}
        mcip_file(root / date.strftime('METCRO2D_%Y%m%d'), hours, 1, surface)
    hours = list(range(-1, 48))  # METCRO3D indices differ from both METCRO2D files
    fields = met_fields(hours)
    mcip_file(root / 'METCRO3D', hours, 2,
              {'PRES': (fields['PSFC'][:, None], 'Pa'), 'QV': (fields['Q2'][:, None], 'KG/KG')})
    full = np.s_[:, :]
    prep_files(root, full)
    run(exe, root, 'mcip', window_group='\n  ! Use the entire GRIDCRO2D\n', output_dir='default_grid')
    run(exe, root, 'mcip', window_group=f'&windowdefs x0=1, y0=1, ncolsin={COLS}, nrowsin={ROWS} /\n')
    compare_outputs(root / 'mcip', root / 'default_grid', full)
    run(exe, root, 'wrf', 'WRF requires &windowdefs', window_group='')
    run(exe, root, 'mcip', 'requires positive', window_group='&windowdefs x0=2, y0=2 /\n')
    run(exe, root, 'mcip', 'Failed to read &windowdefs', window_group='&windowdefs x0=2\n')
    run(exe, root, 'mcip', 'Window outside', window_group='&windowdefs x0=4, y0=2, ncolsin=2, nrowsin=2 /\n')

    prep_files(root, WINDOW)
    run(exe, root, 'wrf')
    run(exe, root, 'mcip')
    compare_outputs(root / 'wrf', root / 'mcip', WINDOW)
    for mode in ('wrf', 'mcip'):
        log = run(exe, root, mode, start='2020-02-29 00:00:00', output_dir=mode+'_restart')
        assert 'Meteorological history: 24 consecutive hours' in log
        compare_outputs(root / mode, root / (mode+'_restart'), WINDOW, dates=('2020-02-29',))
    run(exe, root, 'mcip', 'nlai differs from the LAI record count', nlai=36)
    # An older file exposes the same temperature under its 1.5 m name.
    run(exe, root, 'mcip', options="mcip_temp_var='TEMP1P5'")
    with netcdf_file(root / 'METCRO3D', 'a') as nc:
        nc.variables['PRES'].units = 'hPa'
    run(exe, root, 'mcip', 'incompatible units')
    with netcdf_file(root / 'METCRO3D', 'a') as nc:
        nc.variables['PRES'].units = 'Pa'
        nc.variables['QV'].missing_value = np.float32(-999)
        nc.variables['QV'][1, 0, 1, 1] = -999
    run(exe, root, 'mcip', 'missing data')
    with netcdf_file(root / 'METCRO3D', 'a') as nc:
        nc.variables['QV'][1, 0, 1, 1] = fields['Q2'][1, 1, 1]
    with netcdf_file(root / 'METCRO3D', 'a') as nc:
        nc.variables['TFLAG'][3, :, 1] = 230100
    run(exe, root, 'mcip', 'expected one TFLAG')
    with netcdf_file(root / 'METCRO3D', 'a') as nc:
        nc.XORIG += 4000
    run(exe, root, 'mcip', 'horizontal grid differs')
    with netcdf_file(root / 'dynamic.nc', 'a') as nc:
        nc.variables['lat'][0, 0] += .04
    run(exe, root, 'mcip', 'latitude differs')
    print('Matched both daily mechanism and group outputs. MCIP field, time and grid checks passed.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    with tempfile.TemporaryDirectory() as tmp:
        exercise(parser.parse_args().executable.resolve(), Path(tmp))
