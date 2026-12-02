import os
import time
import numpy as np
import psutil
from astropy.io import fits
from mirrordisk import mirrordisk_make, mirrordisk_optimize

def process_fits_file(original_fits, folder_to_mirror,  param_path, vsys_init =None, pa_init=0, x_cen_init =0,  inp_max = 6.0, n_points = 120, vec_offsets = np.array([-1.4, -1.2, -1.0, -0.8, -0.6, -0.4, -0.2]), dsharp =True, only_fitting = False, run_optimization = True, edge_margin = 0.3, simplex_steps = mirrordisk_optimize.DEFAULT_SIMPLEX_STEPS):
    """
    Fit [vsys, x_cen, pa_rad] and write the mirror / residual cubes.

    The asymmetry is evaluated on grid points inside a circle of radius
    r_eval = min(inp_max, image half-width - edge_margin) [arcsec], so that the mirrored
    points stay inside the image (edge_margin leaves room for the mirror line's offset
    from the image center; |offset| up to edge_margin / 2). n_points is the number of grid
    points across the diameter 2 * r_eval.
    """

    basename = os.path.splitext(os.path.basename(original_fits))[0]


    # --- 1) Load data & estimate systemic velocity (vsys) ---
    if dsharp:
        data, x_arc, y_arc, vel_axis = mirrordisk_make.load_image_coordinate_velocity_from_fits(original_fits)
    else:
        data, x_arc, y_arc, vel_axis = mirrordisk_make.load_image_coordinate_velocity_from_dsharp_fits(original_fits)

    # If vsys_init is not provided, estimate it (e.g., using estimate_std or your preferred method)
    if vsys_init is None:
        vsys_init = mirrordisk_make.estimate_vsys_from_data(data, vel_axis)

    # --- 2) Prepare interpolator for optimization ---
    half_width = min(np.abs(x_arc).max(), np.abs(y_arc).max())
    r_eval = min(inp_max, half_width - edge_margin)
    if r_eval < inp_max:
        print(f"[{basename}] inp_max={inp_max}\" exceeds image half-width {half_width:.2f}\" - margin {edge_margin}\"; "
              f"using r_eval={r_eval:.2f}\"")
    xx_inp, yy_inp = mirrordisk_make.make_circular_coordinate_for_interpolation(r_eval, n_points)
    cube_interp = mirrordisk_make.make_interpolator_for_v_x_y_channel(vel_axis, x_arc, data)
    vec_val_arr = vec_offsets + vsys_init

    # Initial guess: [vsys, x_center, position_angle (rad)]
    initial_guess = [vsys_init, x_cen_init, pa_init]

    cost_init = mirrordisk_optimize.compute_res_asym(initial_guess, xx_inp, yy_inp, cube_interp, vec_val_arr)
    if not np.isfinite(cost_init):
        raise ValueError(
            f"[{basename}] asymmetry at the initial guess is not finite: the data contain NaN inside "
            f"r_eval={r_eval:.2f}\", or mirrored points / velocities 2*vsys - v fall outside the cube. "
            "Check vsys_init, vec_offsets, inp_max."
        )

    t0 = time.time()
    # --- 3) Run optimization or use the provided parameters directly ---
    if run_optimization:
        result = mirrordisk_optimize.optimize_each_and_all(
            initial_guess, xx_inp, yy_inp, cube_interp, vec_val_arr, simplex_steps
        )
        params = result.x
        print(f"[{basename}] fit: vsys={params[0]:.4f} x_cen={params[1]:+.4f} PA={np.rad2deg(params[2]) % 360:.2f} deg; "
              f"cost {cost_init:.4g} -> {result.fun:.4g} (success={result.success}, nit={result.nit})")
    else:
        params = np.asarray(initial_guess, dtype=float)

    np.save(param_path, params)
    if only_fitting:
        return 0

    # --- 4) Generate mirror FITS file ---
    mirror_fits = os.path.join(folder_to_mirror, basename + "_mirror.fits")
    mirrordisk_make.make_mirrors_fits(
        original_fits, mirror_fits, params, xx_inp, yy_inp, cube_interp
    )

    # --- 5) Generate residual FITS file ---
    data_mirror, *_ = mirrordisk_make.load_image_coordinate_velocity_from_fits(mirror_fits)
    hdul = fits.open(original_fits)
    hdul[0].data = data - data_mirror
    res_fits = os.path.join(folder_to_mirror, basename + "_res.fits")
    hdul.writeto(res_fits, overwrite=True)
    hdul.close()

    elapsed = time.time() - t0
    mem_mb = psutil.virtual_memory().used / (1024 ** 2)
    print(f"[{basename}] done in {elapsed:.1f}s, mem {mem_mb:.1f} MB")

    return {
        "params": param_path,
        "mirror_fits": mirror_fits,
        "residual_fits": res_fits,
    }
