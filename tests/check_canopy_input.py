"""Run PREP on a small ESA CCI canopy grid using a compiled MEGAN executable."""

import argparse
from pathlib import Path
import re
import subprocess
import tempfile

from netCDF4 import Dataset
import numpy as np


NAMES = ('NEEDTR', 'TROPBE', 'BROADTR', 'SHRUB', 'GRASS', 'CROP')
FILL = -127
LON0 = -20.
STEP = .125
LON = LON0 + (np.arange(-10, 11) + .21) * STEP
LAT = (np.arange(-9, 10) + .33) * STEP


def coordinates(nc, lon, lat):
    for name, values, units in [('lon', lon, 'degrees_east'), ('lat', lat, 'degrees_north')]:
        nc.createDimension(name, len(values))
        var = nc.createVariable(name, 'f8', (name,))
        var.units = units
        var[:] = values


def write_inputs(root, descending, ecotype_id):
    with Dataset(str(root / 'wrf.nc'), 'w') as nc:
        nc.createDimension('west_east', 3)
        nc.createDimension('south_north', 3)
        nc.MAP_PROJ = 3  # equatorial Mercator
        nc.CEN_LAT = nc.TRUELAT1 = nc.TRUELAT2 = 0.
        nc.CEN_LON = nc.STAND_LON = LON0
        nc.DX = 6370000. * np.deg2rad(.5)

    x, y = np.meshgrid(LON - LON0, LAT)
    fields = np.empty((6, len(LAT), len(LON)), dtype='i1')
    fields[:] = np.array([20, 10, 30, 5, 15, 10])[:, None, None]
    fields[:, x > .08] = np.array([5, 15, 0, 20, 0, 45])[:, None]
    fields[:, (x < -.12) & (y > .13)] = FILL
    fields[:, (x > .12) & (y > .13)] = 0
    fields[:, (abs(x) < .12) & (abs(y) < .12)] = FILL
    order = slice(None, None, -1 if descending else 1)
    with Dataset(str(root / 'cover.nc'), 'w') as nc:
        coordinates(nc, LON, LAT[order])
        for k in reversed(range(len(NAMES))):  # file order differs from CTF order
            var = nc.createVariable(NAMES[k], 'i1', ('lat', 'lon'), fill_value=FILL, zlib=True)
            var.units = '%'
            var[:] = fields[k, order, :]
    with Dataset(str(root / 'ancillary.nc'), 'w') as nc:
        coordinates(nc, LON, LAT[order])
        ecotypes = np.where(x > .08, 0, ecotype_id)
        for name, value in [('ecotype', ecotypes[order]), ('lai01', 30)]:
            var = nc.createVariable(name, 'i2', ('lat', 'lon'))
            var.missing_value = np.int16(-999)
            var[:] = value
    with (root / 'ef.csv').open('w') as out:
        for i, growth_form in enumerate(('Crop', 'Herb', 'Shrub', 'Tree'), 1):
            for code, ef, ldf in ((ecotype_id, i, i/10), (0, 2*i, .8)):
                rates = [ef] * 19
                rates[5] = 0  # zero emission for group 6 throughout the domain
                row = [growth_form, code, *rates, ldf, ldf, ldf, ldf]
                out.write(','.join(map(str, row)) + '\n')
    return fields


def expected_ctf(fields):
    # Intersections of lat/lon rectangles in the model's Mercator coordinates.
    x_edges = (np.r_[LON - STEP / 2, LON[-1] + STEP / 2] - LON0) / .5
    lat_edges = np.r_[LAT - STEP / 2, LAT[-1] + STEP / 2]
    y_edges = np.arcsinh(np.tan(np.deg2rad(lat_edges))) / np.deg2rad(.5)

    def overlaps(edges):
        centers = np.arange(-1, 2)[:, None]
        return np.maximum(0., np.minimum(centers + .5, edges[1:]) -
                          np.maximum(centers - .5, edges[:-1]))

    valid = np.where(fields == FILL, 0., fields)
    cover = np.einsum('ri,kij,cj->krc', overlaps(y_edges), valid, overlaps(x_edges)) / 100
    return np.concatenate([cover, cover[:3].sum(axis=0, keepdims=True)])


def run_prep(exe, root, error=None):
    namelist = """&megan_nl
wrf_static_file='wrf.nc', static_file='static.nc', dynamic_file='dynamic.nc',
prep_megan_flag=.true., output_format='NETCDF'
/
&prep_megan_nl
ctf_glb='cover.nc', eco_glb='ancillary.nc', lai_glb='ancillary.nc', GtEcoEF='ef.csv', nlai='1'
/
&windowdefs
x0=1, y0=1, ncolsin=3, nrowsin=3
/
"""
    result = subprocess.run([str(exe)], cwd=root, input=namelist, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if error:
        assert result.returncode != 0 and error in result.stdout, result.stdout
    else:
        assert result.returncode == 0 and 'Completed successfully' in result.stdout, result.stdout
    return result.stdout


def exercise(exe, root):
    for descending, ecotype_id in ((True, 6999), (False, 1)):
        expected = expected_ctf(write_inputs(root, descending, ecotype_id))
        run_prep(exe, root)
        with Dataset(str(root / 'static.nc')) as nc:
            nc.set_auto_mask(False)
            assert nc['CTF'].source_file == 'cover.nc'
            ctf = nc['CTF'][:]
            np.testing.assert_allclose(ctf, expected, atol=4e-5, rtol=0)
            np.testing.assert_array_equal(ctf[6], ctf[:3].sum(axis=0))
            vegetation = expected[:6].sum(axis=0)
            weighted = 4 * expected[6] + 3 * expected[3] + 2 * expected[4] + expected[5]
            factor = np.divide(weighted, vegetation, out=np.zeros_like(weighted), where=vegetation > 0.)
            mask = np.broadcast_to(LON-LON0 > .08, (6,len(LAT),len(LON)))
            eco = expected_ctf(100*mask)[0]
            ef = factor * (1+eco)
            rates = np.broadcast_to(ef, nc['EFS'].shape).copy()
            rates[5] = 0
            np.testing.assert_allclose(nc['EFS'][:], rates, atol=3e-4, rtol=0)
            numerator = sum(cover*i*((1-eco)*i/10+2*eco*.8)
                            for i, cover in enumerate([expected[5],expected[4],expected[3],expected[6]], 1))
            mixed = np.divide(numerator, weighted*(1+eco), out=np.zeros_like(weighted), where=weighted > 0)
            expected_ldf = np.broadcast_to(mixed, nc['LDF'].shape).copy()
            expected_ldf[3] = 0
            np.testing.assert_allclose(nc['LDF'][:], expected_ldf, atol=2e-4, rtol=0)
        with Dataset(str(root / 'dynamic.nc')) as nc:
            nc.set_auto_mask(False)
            np.testing.assert_allclose(nc['LAI'][:], 3., atol=2e-4, rtol=0)

    # The 30-arcsecond source has the full CCI dimensions. Only a small block
    # around the model domain is written, so this regression stays small on disk.
    lon = -180 + (np.arange(43200) + .5) / 120
    lat = 90 - (np.arange(21600) + .5) / 120
    with Dataset(str(root / 'cover.nc'), 'w') as nc:
        coordinates(nc, lon, lat)
        for name, percent in zip(NAMES, [20, 10, 30, 5, 15, 10]):
            var = nc.createVariable(name, 'i1', ('lat', 'lon'), fill_value=FILL,
                                    zlib=True, chunksizes=(32, 32))
            var.units = '%'
            var[abs(lat) < .8, abs(lon - LON0) < .8] = np.int8(percent)
    log = run_prep(exe, root)
    window = re.search(r'Canopy source window: (\d+) x (\d+) of 43200 x 21600', log)
    assert window and all(179 <= int(n) <= 182 for n in window.groups()), log
    with Dataset(str(root / 'static.nc')) as nc:
        nc.set_auto_mask(False)
        expected = np.array([.2, .1, .3, .05, .15, .1, .6])[:, None, None]
        np.testing.assert_allclose(nc['CTF'][:], np.broadcast_to(expected, (7, 3, 3)), atol=8e-5, rtol=0)

    with Dataset(str(root / 'cover.nc'), 'a') as nc:
        nc.renameVariable('NEEDTR', 'other')
    run_prep(exe, root, error='ctf_glb: NEEDTR')
    print('Passed six canopy layers, total tree cover, EF/LDF weights, missing and bare cells, '
          f'ecotype IDs 1 and 6999, both latitude orders, and a {window[1]} x {window[2]} window of the full-size CCI grid.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    with tempfile.TemporaryDirectory() as tmp:
        exercise(parser.parse_args().executable.resolve(), Path(tmp))
