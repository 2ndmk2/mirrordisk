Pipeline Config
================

The ``tests2/main.py`` entry point reads target-specific parameters from a CSV file
and combines them with common plotting and fitting defaults defined in
``tests2/config.py``.

Running the pipeline
--------------------

Use ``--targets-csv`` to specify the target table and ``--output-root`` to choose
where generated files are written.

.. code:: bash

   PYTHONPATH=src python tests2/main.py \
     --targets-csv "/path/to/targets.csv" \
     --output-root "/path/to/output" \
     --dataset J1615 \
     mirror

If ``--dataset`` is omitted, every row in the CSV is processed in order.

Target table
------------

The target CSV has the following columns (``source_name``, ``r_interp``,
``n_points``, and ``vec_offsets`` are optional):

.. list-table::
   :header-rows: 1

   * - Column
     - Meaning
   * - ``source_name``
     - Target identifier used for dataset selection and output subdirectories.
       Optional; default is the FITS file name without ``.fits`` / ``.image``.
   * - ``source_fits_path``
     - Path to the input FITS cube (relative paths are resolved relative to
       the CSV's folder).
   * - ``pa_deg_initial``
     - Initial position angle in degrees for the mirror fitting.
   * - ``x_cen_initial``
     - Initial center offset in arcsec along the fitted symmetry-axis intercept.
   * - ``vsys_initial``
     - Initial systemic velocity in km/s. Leave blank to estimate it from the cube.
   * - ``r_interp``
     - Optional. Radius in arcsec of the circular fit region (overrides
       ``inp_max``; a column named ``inp_max`` is also accepted).
   * - ``n_points``
     - Optional. Grid points across the diameter of the fit region.
   * - ``vec_offsets``
     - Optional. Velocity offsets in km/s from ``vsys_initial``, written as
       ``start:stop:step`` (stop included, e.g. ``-1.4:-0.2:0.2``) or as a
       ``;``-separated list (e.g. ``-2.0;-1.8;-1.0;-0.8``).

A blank optional cell, or a missing column, falls back to
``MIRROR_DEFAULT_PARAMS`` in the config, so the config values act as defaults
and the CSV values as per-target overrides. Lines starting with ``#`` are
ignored (e.g. to disable a target). Rows that cannot be parsed are skipped
with a warning; if the same ``source_name`` appears twice, the later row wins.

Example:

.. code:: text

   source_name,source_fits_path,pa_deg_initial,x_cen_initial,vsys_initial,r_interp,n_points,vec_offsets
   J1615,/Volumes/T7 Shield/exoalma_for_code/J1615_12CO_high-res.image.fits,142.0,0.0,,,,
   TWHya,/path/to/TWHya_cube.fits,152.0,0.0,2.84,6.0,240,-1.4:-0.2:0.2
   #HD97048,/path/to/HD97048_cube.fits,2.84,0.0,4.55,,,

Common parameters in ``tests2/config.py``
-----------------------------------------

``MIRROR_DEFAULT_PARAMS``
   Shared defaults for the mirror fitting stage. ``inp_max``, ``n_points``,
   and ``vec_offsets`` can be overridden per target in the CSV
   (``r_interp``, ``n_points``, ``vec_offsets``).

``inp_max``
   This parameter determines the spatial extent used in the mirror fitting.
   The asymmetry is evaluated on grid points inside a circle of radius
   ``r_eval = min(inp_max, image half-width - edge_margin)`` in arcsec.
   A reflection across a line through the center preserves the distance
   from the center, so the mirrored points stay inside the image (the
   corners of a square region would be mirrored outside a small field).
   If ``inp_max`` is clipped, ``r_eval`` is printed.

``n_points``
   This parameter determines the spatial sampling of the fitting grid.
   It is the number of interpolation samples across the diameter
   ``2 * r_eval``, so the grid spacing is ``2 * r_eval / (n_points - 1)``.
   Larger values produce a finer grid; keep the spacing below the beam.

``edge_margin``
   Margin in arcsec (default ``0.3``) between the evaluation circle and
   the image edge. It leaves room for the offset of the mirror axis from
   the image center (up to ``edge_margin / 2``).

``vec_offsets``
   This parameter determines the velocities used in the mirror fitting.
   These velocity offsets are measured relative to ``vsys_initial``, and
   the fitting velocities are computed as ``v = vsys_initial + vec_offsets``.
   Avoid channels contaminated by, e.g., foreground cloud absorption.
   Negative offsets alone are sufficient: each channel ``v`` is compared with
   the mirrored channel ``2 vsys - v``, so both sides of ``vsys`` are used.
   Positive offsets only re-count the same channel pairs, and the config
   warns if any are given.

Fitting details
   The cost is the sum over the fitting velocities of
   ``|I(v) - I_mirror(2 vsys - v)|^2 / std(I(v))^2`` on the evaluation
   circle. The cube is not extrapolated: outside it the interpolator
   returns NaN, the cost becomes ``inf``, and such parameters are
   rejected. The cost is minimized with Nelder-Mead in three stages
   (``vsys``; ``x_cen``; all jointly) with initial simplex steps of
   0.1 km/s, 0.05 arcsec, and 3 deg. The fitted parameters, the cost
   before and after, ``success``, and ``nit`` are printed per target.
   Pixels whose mirror falls outside the cube are NaN in the
   ``_mirror.fits`` and ``_res.fits`` outputs.

.. figure:: ../_static/_images/mirror_fit_geometry.png
   :width: 100%

   Geometry of the mirror fit for J1615 (exoALMA 12CO fiducial cube; fitted
   ``vsys`` = 4.748 km/s, PA = 325.4 deg, ``x_cen`` = +0.052"). Blue circle:
   fit region ``r <= r_eval``. Green line: mirror axis (disk minor axis).
   Plus sign: origin. (a) Channel ``v = vsys - 0.60`` km/s with a point P and
   its mirror P'. (b) Channel ``2 vsys - v`` (interpolated), where P' is
   evaluated. (c) Schematic for a small field of half-width 6.39" (black
   square) with the same PA: the old square region (dashed) and its mirror
   image (shaded); a corner is mapped outside the field, whereas the circle is
   mapped onto itself.

The cost compares the intensity at each point P in channel ``v`` with that at
the mirrored point P' in channel ``2 vsys - v`` (panels a and b); with the
correct parameters, the pattern in (a) reflected across the green line
coincides with (b). The mirrored channel usually falls between observed
channels and is linearly interpolated, as in the fit. A square region aligned
with RA/Dec is rotated by the reflection, so its corners leave a small field
(panel c); before the fix these points were extrapolated from the edge noise,
which could bias PA by several degrees. (The J1615 cube itself has a wide
field of +-12.8", so panel c uses a smaller field.) A circle around the origin
is mapped onto itself for any PA.

The origin (center of the circle and reference of ``x_cen``) is the geometric
center of the image array, not the FITS reference pixel ``CRPIX`` (they differ
by half a pixel for CASA images). If the star is far from the array center,
re-center the cube on the star first: ``x_cen`` only absorbs the offset
perpendicular to the mirror axis. The figure is made with
``docs/make_fit_geometry_figure.py --for-doc``.

``CHANNEL_MAP_PARAMS``
   Parameters for PDF channel map generation.

``dv``
   This parameter determines the velocity sampling of the channel-map
   output. Channel maps are requested at intervals of ``dv`` in km/s
   around the fitted systemic velocity.

``vlim``
   This parameter determines the total velocity range shown in the
   channel maps. The code samples channels over approximately
   ``-vlim <= v - vsys <= vlim``.

``plot_lim``
   This parameter determines the spatial field of view shown in each
   channel-map panel. The displayed axes are limited to
   ``+-plot_lim`` arcsec.

``font_size`` and ``axes_labelsize``
   These parameters determine the annotation size in the PDF figures,
   including titles and axis labels.

``HTML_PARAMS``
   Parameters for the 3D residual HTML output.

``skip1``
   This parameter determines the spatial downsampling applied before
   building the 3D residual cube. The code keeps every ``skip1``-th
   spatial pixel along both sky axes.

``skip2``
   This parameter determines the spectral downsampling applied before
   meshing. The code keeps every ``skip2``-th velocity channel.

``vlim``
   This parameter determines the velocity range retained for the 3D
   residual view. Only channels satisfying
   ``|v - vsys| < vlim`` are used.

``plot_lim``
   This parameter determines the spatial region retained for the 3D
   residual view. Only pixels satisfying
   ``|x| < plot_lim`` and ``|y| < plot_lim`` are used.

``contour_sigma``
   This parameter determines the isosurface threshold. The plotted
   contour level is computed from the measured noise as
   ``contour_sigma * sigma``.

``RESIDUAL_ANALYSIS_PARAMS``
   Parameters for residual moment-map analysis.

``skip1``
   This parameter determines the spatial downsampling used before
   residual moment analysis. The code keeps every ``skip1``-th spatial
   pixel.

``skip2``
   This parameter determines the spectral downsampling used before
   residual moment analysis. The code keeps every ``skip2``-th
   velocity channel.

``vlim``
   This parameter determines the velocity range included in the
   residual analysis. Only channels satisfying
   ``|v - vsys| < vlim`` are analyzed.

``plot_lim``
   This parameter determines the spatial region included in the
   residual analysis. Only pixels satisfying
   ``|x| < plot_lim`` and ``|y| < plot_lim`` are analyzed.

``min_npix``
   This parameter determines the minimum connected structure size
   retained by the dendrogram mask. Smaller connected residual
   features are discarded.

``nsigma``
   This parameter determines the significance threshold for the
   dendrogram mask. Residual emission must exceed approximately
   ``nsigma * sigma`` to be included.
