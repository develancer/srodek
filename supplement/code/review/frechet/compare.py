"""Reproduce the two centre definitions on matching GRS80 boundaries."""
import csv
from hashlib import sha256
import json
from math import cos, radians, sin, sqrt
from pathlib import Path
import subprocess
import sys

from pyproj import Geod

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROGRAM = ROOT / 'upstream' / 'srodek'
EARTH = Geod(ellps='GRS80')
INPUTS = {
    'Poland 2018': 'audit/data/Państwo.shp',
    'Antarctica all': 'review/antarctica/work/all.shp',
    'Russia 2026': 'review/russia/work/2026.shp',
    'Poland 2024': 'review/sources/2024/A00_Granice_panstwa.shp',
    'Poland 2025': 'review/sources/2025/A00_Granice_panstwa.shp',
    'Antarctica land': 'review/antarctica/work/land.shp',
    'Russia 2020': 'review/russia/work/2020.shp',
}


def run(name, straight=False, refine=False, program=PROGRAM):
    path = ROOT / INPUTS[name]
    options = ['--straight'] if straight else []
    refinement = ['--refine'] if refine else []
    output = subprocess.run([program, '--frechet', '--stats', *options, *refinement, path],
                            text=True, capture_output=True, check=True)
    stats = json.loads(output.stderr)
    _, area, lat, lon, height, *_ = output.stdout.split()
    assert float(height) == 0
    original = subprocess.check_output([program, *options, path], text=True)
    _, area0, lat0, lon0, depth, *_ = original.split()
    assert area0 == area and abs(float(lat0)-stats['initial_lat']) < 6e-11
    assert abs(float(lon0)-stats['initial_lon']) < 6e-11
    az, _, shift = EARTH.inv(float(lon0), float(lat0), float(lon), float(lat))
    assert abs(shift - stats['shift_m']) < 2e-5
    initial, final = stats['initial_mse_m2'], stats['mse_m2']
    assert initial > final > 0 and stats['residual_m'] < 1e-6
    reduction = initial - final
    return dict(name=name, edges='straight' if straight else 'geodesic',
                area_km2=area, mass_lat=lat0, mass_lon=lon0, mass_h_m=depth,
                frechet_lat=lat, frechet_lon=lon, shift_m=stats['shift_m'],
                east_m=round(shift*sin(radians(az)), 6),
                north_m=round(shift*cos(radians(az)), 6),
                initial_mse_m2=initial, final_mse_m2=final, reduction_m2=reduction,
                reduction_percent=100*reduction/initial,
                rms_before_m=sqrt(initial), rms_after_m=sqrt(final),
                rms_reduction_m=reduction/(sqrt(initial)+sqrt(final)),
                residual_m=stats['residual_m'], iterations=stats['iterations'],
                area_error_m2=stats['area_error_m2'], max_radius_m=stats['radius_m'],
                filename=INPUTS[name], sha256=sha256(path.read_bytes()).hexdigest())


def main():
    straight = '--straight' in sys.argv
    refine = '--refine' in sys.argv
    assert not (straight and refine)
    names = list(INPUTS)[:3] if straight or refine else list(INPUTS)
    filename = 'straight.csv' if straight else 'refined.csv' if refine else 'results.csv'
    with (HERE / filename).open('w', newline='') as stream:
        for i, name in enumerate(names):
            result = run(name, straight, refine)
            if i == 0:
                writer = csv.DictWriter(stream, fieldnames=list(result), lineterminator='\n')
                writer.writeheader()
            writer.writerow(result)
            print(name, result['frechet_lat'], result['frechet_lon'], result['shift_m'],
                  'm, RMS gain', result['rms_reduction_m'], 'm', flush=True)
            stream.flush()


if __name__ == '__main__':
    main()
