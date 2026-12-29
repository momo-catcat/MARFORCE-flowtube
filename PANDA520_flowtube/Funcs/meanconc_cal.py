import numpy as np
from scipy import interpolate
import pandas as pd

# Outlet cross-section average.
#
# Radial grid: Rgrid rows across the diameter with spacing dr = 2R/(Rgrid-1);
# row 0 is the wall (r = R) and the rows in one half sit at
# r = (j + 0.5) dr, j = 0 .. Rgrid/2 - 1 (axis -> wall). The earlier version
# placed them at (j + 1) dr, half a cell too far out, which biased every
# average high by roughly dr/R (about +4 % on a 60-point grid).
#
# Two averages are available, chosen with modelparams.final_output_method
# ('mean' / 'weighted', as in v2.0) or modelparams.outlet_average ('area' / 'flux'):
#   'mean' = 'area' (default): plain cross-section mean, (2/R^2) * int c r dr
#   'weighted' = 'flux': flow-weighted (mixing-cup) mean for the parabolic profile,
#           (4/R^2) * int c (1 - r^2/R^2) r dr. This is what an instrument
#           sampling the whole flow receives.


def _half_profile_positions(Rgrid, R):
    dr = 2.0 * R / (Rgrid - 1)
    return (np.arange(Rgrid // 2) + 0.5) * dr        # axis -> wall (last one = R)


_trapz = getattr(np, 'trapezoid', None) or np.trapz   # numpy >= 2 renamed trapz


def _average(profile_axis_to_wall, x, R, mode):
    """profile_axis_to_wall: values at positions x (axis -> wall)."""
    spl = interpolate.splrep(x, profile_axis_to_wall)
    r = np.linspace(0.0, R, 2001)
    cr = interpolate.splev(r, spl)
    if mode == 'flux':
        w = (1.0 - (r / R) ** 2) * r
    else:
        w = r
    return _trapz(cr * w, r) / _trapz(w, r)


def _mode(modelparams):
    """'area' or 'flux'. outlet_average takes precedence; otherwise final_output_method
    ('mean' -> 'area', 'weighted' -> 'flux') as used by the Start_SetParam_* scripts."""
    mode = getattr(modelparams, 'outlet_average', None)
    if mode is None:
        mode = {'mean': 'area', 'weighted': 'flux'}.get(getattr(modelparams, 'final_output_method', 'mean'), 'area')
    if mode not in ('area', 'flux'):
        raise ValueError(f"unknown outlet average {mode!r} (use 'mean'/'weighted' or 'area'/'flux')")
    return mode


_W_CACHE = {}


def _weights(Rgrid, R, mode):
    """The spline average is linear in the node values, so it equals a fixed
    weight vector applied to the half profile (axis -> wall). Built once per
    grid and reused, so all species are averaged in one matrix product."""
    key = (int(Rgrid), float(R), mode)
    if key not in _W_CACHE:
        x = _half_profile_positions(Rgrid, R)
        n = len(x)
        _W_CACHE[key] = np.array([_average(np.eye(n)[j], x, R, mode) for j in range(n)])
    return _W_CACHE[key]


def meanconc_cal(c, modelparams, R=None):
    if R is None:
        R = modelparams.R2
    Rgrid = c.shape[0]
    sp = Rgrid // 2
    x = _half_profile_positions(Rgrid, R)
    mode = _mode(modelparams)

    # average the two mirrored halves (identical by construction), axis -> wall
    prof = 0.5 * (np.flip(c[:sp, -1, :], axis=0) + c[Rgrid - sp:, -1, :])
    meanConc = list(_weights(Rgrid, R, mode) @ prof)



    return meanConc


def meanconc_cal_one_sepcies(c, name, modelparams, R=None):
    if R is None:
        R = modelparams.R2
    Rgrid = c.shape[0]
    sp = Rgrid // 2
    x = _half_profile_positions(Rgrid, R)
    meanConc = None
    for i in name:
        k = modelparams.comp_namelist.index(i)
        prof = 0.5 * (np.flip(c[:sp, -1, k]) + c[Rgrid - sp:, -1, k])
        meanConc = _average(prof, x, R, _mode(modelparams))
    return meanConc


def meanconc_cal_sim(c, R1, modelparams):
    Rgrid = c.shape[0]
    sp = Rgrid // 2
    x = _half_profile_positions(Rgrid, R1)
    meanConc = []
    for i in modelparams.comp_namelist:
        k = modelparams.comp_namelist.index(i)
        meanConc.append(_average(np.flip(c[0:sp, -1, k]), x, R1, _mode(modelparams)))
    return meanConc
