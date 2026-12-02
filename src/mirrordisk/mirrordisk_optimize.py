from astropy.io import fits
import numpy as np
import astropy.constants as const
from scipy.optimize import minimize
from . import mirrordisk_make

scipy_opt_method = "nelder-mead"

# Initial Nelder-Mead simplex step for [vsys (km/s), x_cen (arcsec), pa (rad)].
# scipy's default (5% of each initial value, 0.00025 for zeros) gives a step of 0.00025"
# for x_cen=0 and ~0.1 deg for a PA near 0, so those parameters were barely explored.
DEFAULT_SIMPLEX_STEPS = np.array([0.1, 0.05, np.deg2rad(3.0)])


def _nm_options(x0, steps):
    """Nelder-Mead options with an explicit initial simplex x0, x0 + steps[i] * e_i."""
    x0 = np.atleast_1d(np.asarray(x0, dtype=float))
    steps = np.atleast_1d(np.asarray(steps, dtype=float))
    simplex = np.tile(x0, (len(x0) + 1, 1))
    simplex[1:] += np.diag(steps)
    return {"initial_simplex": simplex}


def _asym_cost(vsys, x_cen, pa_rad, xx_inp, yy_inp, interpolator, vec_val_arr):
    """
    Sum over channels of |I(v) - mirrored I(2 vsys - v)|^2 / std(I(v))^2.

    Returns inf if any compared point falls outside the cube (interpolator gives NaN),
    so the optimizer treats such parameters as invalid instead of using extrapolated values.
    """
    res_now = 0.0
    for vec_val in vec_val_arr:
        image_vec_val, image_vec_sym = mirrordisk_make.make_line_sym_image(
            interpolator, xx_inp, yy_inp, vec_val, vsys, x_cen, pa_rad
        )
        diff = image_vec_val - image_vec_sym
        if not np.all(np.isfinite(diff)):
            return np.inf
        res_now += np.sum(diff ** 2) / (np.std(image_vec_val) ** 2)
    return res_now

def compute_res_asym_vsys_pa_fixed(params, vsys, pa_rad, xx_inp, yy_inp, interpolator, vec_val_arr):
    """
    Compute the residual asymmetry with fixed vsys and position angle.

    Parameters
    ----------
    params : list of float
        List of parameters [vsys, x_cen].
    pa_rad : float
        Position angle in radians.
    xx_inp : numpy.ndarray
        2D array of x-coordinates.
    yy_inp : numpy.ndarray
        2D array of y-coordinates.
    interpolator : scipy.interpolate.RegularGridInterpolator
        Interpolator for the data.
    vec_val_arr : numpy.ndarray
        Array of velocity values.

    Returns
    -------
    res_now : float
        Residual asymmetry value.
    """
    x_cen = params[0]
    res_now = _asym_cost(vsys, x_cen, pa_rad, xx_inp, yy_inp, interpolator, vec_val_arr)
    return np.sqrt(res_now)

def compute_res_asym_x_cen_pa_fixed(params, x_cen, pa_rad, xx_inp, yy_inp, interpolator, vec_val_arr):
    """
    Compute the residual asymmetry with fixed xcen and position angle.

    Parameters
    ----------
    params : list of float
        List of parameters [vsys, x_cen].
    pa_rad : float
        Position angle in radians.
    xx_inp : numpy.ndarray
        2D array of x-coordinates.
    yy_inp : numpy.ndarray
        2D array of y-coordinates.
    interpolator : scipy.interpolate.RegularGridInterpolator
        Interpolator for the data.
    vec_val_arr : numpy.ndarray
        Array of velocity values.

    Returns
    -------
    res_now : float
        Residual asymmetry value.
    """
    vsys = params[0]
    res_now = _asym_cost(vsys, x_cen, pa_rad, xx_inp, yy_inp, interpolator, vec_val_arr)
    return np.sqrt(res_now)

def compute_res_asym_pa_fixed(params, pa_rad, xx_inp, yy_inp, interpolator, vec_val_arr):
    """
    Compute the residual asymmetry with fixed position angle.

    Parameters
    ----------
    params : list of float
        List of parameters [vsys, x_cen].
    pa_rad : float
        Position angle in radians.
    xx_inp : numpy.ndarray
        2D array of x-coordinates.
    yy_inp : numpy.ndarray
        2D array of y-coordinates.
    interpolator : scipy.interpolate.RegularGridInterpolator
        Interpolator for the data.
    vec_val_arr : numpy.ndarray
        Array of velocity values.

    Returns
    -------
    res_now : float
        Residual asymmetry value.
    """
    vsys = params[0]
    x_cen = params[1]
    res_now = _asym_cost(vsys, x_cen, pa_rad, xx_inp, yy_inp, interpolator, vec_val_arr)
    return res_now

def compute_res_asym(params, xx_inp, yy_inp, interpolator, vec_val_arr):
    """
    Compute the residual asymmetry for the given parameters.

    Parameters
    ----------
    params : list of float
        List of parameters [vsys, x_cen, pa_rad].
    xx_inp : numpy.ndarray
        2D array of x-coordinates.
    yy_inp : numpy.ndarray
        2D array of y-coordinates.
    interpolator : scipy.interpolate.RegularGridInterpolator
        Interpolator for the data.
    vec_val_arr : numpy.ndarray
        Array of velocity values.

    Returns
    -------
    res_now : float
        Residual asymmetry value.
    """
    vsys = params[0]
    x_cen = params[1]
    pa_rad = params[2]
    res_now = _asym_cost(vsys, x_cen, pa_rad, xx_inp, yy_inp, interpolator, vec_val_arr)
    return res_now

def optimize_xcen(initial_guess, xx_inp, yy_inp, interpolator, vec_val_arr, steps=DEFAULT_SIMPLEX_STEPS):
    """
    Optimize the xcen with fixed other parameters.

    Parameters
    ----------
    initial_guess : list of float
        Initial guess for [vsys, x_cen, pa_rad].
    xx_inp : numpy.ndarray
        2D array of x-coordinates.
    yy_inp : numpy.ndarray
        2D array of y-coordinates.
    interpolator : scipy.interpolate.RegularGridInterpolator
        Interpolator for the data.
    vec_val_arr : numpy.ndarray
        Array of velocity values.

    Returns
    -------
    result : scipy.optimize.OptimizeResult
        Result of the optimization.
    """
    vsys = initial_guess[0]
    pa_rad = initial_guess[2]
    result = minimize(compute_res_asym_vsys_pa_fixed, [initial_guess[1]], args=(vsys, pa_rad, xx_inp, yy_inp, interpolator, vec_val_arr), method=scipy_opt_method, options=_nm_options([initial_guess[1]], steps[1:2]))
    return result

def optimize_vsys(initial_guess, xx_inp, yy_inp, interpolator, vec_val_arr, steps=DEFAULT_SIMPLEX_STEPS):
    """
    Optimize the systemic velocity with fixed other parameters.

    Parameters
    ----------
    initial_guess : list of float
        Initial guess for [vsys, x_cen, pa_rad].
    xx_inp : numpy.ndarray
        2D array of x-coordinates.
    yy_inp : numpy.ndarray
        2D array of y-coordinates.
    interpolator : scipy.interpolate.RegularGridInterpolator
        Interpolator for the data.
    vec_val_arr : numpy.ndarray
        Array of velocity values.

    Returns
    -------
    result : scipy.optimize.OptimizeResult
        Result of the optimization.
    """
    x_cen = initial_guess[1]
    pa_rad = initial_guess[2]
    result = minimize(compute_res_asym_x_cen_pa_fixed, initial_guess[:1], args=(x_cen, pa_rad, xx_inp, yy_inp, interpolator, vec_val_arr), method=scipy_opt_method, options=_nm_options(initial_guess[:1], steps[:1]))
    return result

def optimize_vsys_xcen(initial_guess, xx_inp, yy_inp, interpolator, vec_val_arr, steps=DEFAULT_SIMPLEX_STEPS):
    """
    Optimize the systemic velocity and center x-coordinate with fixed position angle.

    Parameters
    ----------
    initial_guess : list of float
        Initial guess for [vsys, x_cen, pa_rad].
    xx_inp : numpy.ndarray
        2D array of x-coordinates.
    yy_inp : numpy.ndarray
        2D array of y-coordinates.
    interpolator : scipy.interpolate.RegularGridInterpolator
        Interpolator for the data.
    vec_val_arr : numpy.ndarray
        Array of velocity values.

    Returns
    -------
    result : scipy.optimize.OptimizeResult
        Result of the optimization.
    """
    pa_rad = initial_guess[2]
    result = minimize(compute_res_asym_pa_fixed, initial_guess[:2], args=(pa_rad, xx_inp, yy_inp, interpolator, vec_val_arr), method=scipy_opt_method, options=_nm_options(initial_guess[:2], steps[:2]))
    return result

def optimize_vsys_xcen_pa(initial_guess, xx_inp, yy_inp, interpolator, vec_val_arr, steps=DEFAULT_SIMPLEX_STEPS):
    """
    Optimize the systemic velocity, center x-coordinate, and position angle.

    Parameters
    ----------
    initial_guess : list of float
        Initial guess for [vsys, x_cen, pa_rad].
    xx_inp : numpy.ndarray
        2D array of x-coordinates.
    yy_inp : numpy.ndarray
        2D array of y-coordinates.
    interpolator : scipy.interpolate.RegularGridInterpolator
        Interpolator for the data.
    vec_val_arr : numpy.ndarray
        Array of velocity values.

    Returns
    -------
    result : scipy.optimize.OptimizeResult
        Result of the optimization.
    """
    result = minimize(compute_res_asym, initial_guess, args=(xx_inp, yy_inp, interpolator, vec_val_arr), method=scipy_opt_method, options=_nm_options(initial_guess, steps))
    return result

def optimize_each_and_all(initial_guess, xx_inp, yy_inp, interpolator, vec_val_arr, steps=DEFAULT_SIMPLEX_STEPS):
    """
    Parameters optimzation for systemic velocity, center x-coordinate, and position angle in consecutive manners. 
    (1) Optimize only systematic velocity with other parmaeters being fixed
    (2) Optimize only x_cen with other parmaeters being fixed (vsys is obtained by (1))
    (3) Joint optimization of all parameters ((vsys, x_cen) are obtained by (1) and (2)) 

    Parameters
    ----------
    initial_guess : list of float
        Initial guess for [vsys, x_cen, pa_rad].
    xx_inp : numpy.ndarray
        2D array of x-coordinates.
    yy_inp : numpy.ndarray
        2D array of y-coordinates.
    interpolator : scipy.interpolate.RegularGridInterpolator
        Interpolator for the data.
    vec_val_arr : numpy.ndarray
        Array of velocity values.

    Returns
    -------
    result : scipy.optimize.OptimizeResult
        Result of the optimization.
    """

    result_xcen_pa_fixed = optimize_vsys( initial_guess, xx_inp, yy_inp,  interpolator, vec_val_arr, steps)
    initial_guess_update = np.array(initial_guess, dtype=float)
    initial_guess_update [0] = result_xcen_pa_fixed.x[0]
    result_vsys_pa_fixed = optimize_xcen( initial_guess_update, xx_inp, yy_inp,  interpolator, vec_val_arr, steps)
    initial_guess_update [1] = result_vsys_pa_fixed.x[0]
    result_all_fit_update = optimize_vsys_xcen_pa( initial_guess_update, xx_inp, yy_inp,  interpolator, vec_val_arr, steps)

    return result_all_fit_update
