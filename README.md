# mirrordisk

`mirrordisk` extracts non-axisymmetric residual structure from ALMA spectral-line cubes by comparing each channel with its mirrored counterpart across the disk minor axis.

For detailed usage, see [docs/main.pdf](docs/main.pdf).

## Install

```bash
pip install .
```
for users.  

```bash
pip install -e .
```
for developers. 

Main dependencies are listed in `setup.py` and `requirements.txt`.

## Run

The current runnable workflow is `tests/main.py`.

Run all steps:

```bash
python tests/main.py \
  --targets-csv tests/targets.csv \
  --output-root /path/to/output
```

Run one step:

```bash
python tests/main.py \
  --targets-csv tests/targets.csv \
  --output-root /path/to/output \
  mirror
```

Run one dataset only:

```bash
python tests/main.py \
  --targets-csv tests/targets.csv \
  --output-root /path/to/output \
  --dataset J1615
```

Available steps:

- `mirror`
- `channel_maps`
- `html`
- `residuals`

## Input

`--targets-csv` must include:

- `source_fits_path` (relative paths are resolved relative to the CSV's folder)
- `pa_deg_initial`
- `x_cen_initial`
- `vsys_initial` (blank: estimated from the cube)

Optional columns (a blank cell or missing column falls back to
`MIRROR_DEFAULT_PARAMS` in `tests/config.py`):

- `source_name`: default is the FITS file name without `.fits` / `.image`
- `r_interp`: radius [arcsec] of the circular fit region (= `inp_max`; a column
  named `inp_max` is also accepted)
- `n_points`: grid points across the diameter of the fit region
- `vec_offsets`: velocity offsets [km/s] from `vsys_initial` used in the fit,
  written as `start:stop:step` (stop included, e.g. `-1.4:-0.2:0.2`) or as a
  `;`-separated list (e.g. `-2.0;-1.8;-1.0;-0.8`)

Lines starting with `#` are ignored (e.g. to disable a target). Rows that cannot
be parsed are skipped with a warning.

Example:

```csv
source_name,source_fits_path,pa_deg_initial,x_cen_initial,vsys_initial,r_interp,n_points,vec_offsets
J1615,/path/to/J1615_cube.fits,146,0,4.7,,,
TWHya,/path/to/TWHya_cube.fits,152.0,0,2.84,6.0,240,-1.4:-0.2:0.2
#HD97048,/path/to/HD97048_cube.fits,2.84,0,4.55,,,
```

## Config

Shared defaults live in `tests/config.py`; per-target values in the CSV
(see above) override `MIRROR_DEFAULT_PARAMS`.

- `MIRROR_DEFAULT_PARAMS`
- `CHANNEL_MAP_PARAMS`
- `HTML_PARAMS`
- `RESIDUAL_ANALYSIS_PARAMS`

Set `MIRROR_DEFAULT_PARAMS["run_optimization"] = False` to skip fitting and use
`pa_deg_initial`, `x_cen_initial`, and `vsys_initial` as-is when generating the
mirror and residual products.

The mirror fit compares points inside a circle of radius
`min(inp_max, image half-width - edge_margin)` (arcsec; `edge_margin` defaults to
0.3) so that mirrored points never leave the image, and the cube is not
extrapolated. Pixels whose mirror falls outside the cube are NaN in
`_mirror.fits` / `_res.fits`. The fitted parameters, cost, and convergence flag
are printed for each target. See the PDF manual for details.

## Output

Given `--output-root /path/to/output`, the pipeline writes:

- `/path/to/output/result/mirror/`
- `/path/to/output/result/channel_maps/<source_name>/`
- `/path/to/output/html/`
- `/path/to/output/moms/`

## Data

Link to ALMA Large program datasets: 
- `exoALMA`: <https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/CFHWNH>
- `DSHARP`: <https://almascience.eso.org/almadata/lp/DSHARP/>
- `MAPS`: <https://alma-maps.info/data.html>
