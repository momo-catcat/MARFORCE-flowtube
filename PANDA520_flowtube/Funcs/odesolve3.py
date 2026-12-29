# %import packages
import numpy as np
from numba import njit
from Funcs.wall_uptake import wall_factor, has_quartz


@njit(cache=True)
def _odesolve_inner(timesteps, Zgrid, Rgrid, dt, D, Rtot, dr, dx,
                    Qtot, c, u, sp, wfac):
    """Numba-accelerated diffusion + convection in a cylindrical tube.

    Grid: rows 0..Rgrid-1 span the diameter; row 0 (and Rgrid-1) is the wall
    at r = R and is never updated (boundary value). Rows 0..sp-1 are computed
    and mirrored to sp..Rgrid-1. dx[.., iz, ..] is the spacing between axial
    nodes iz-1 and iz; column 0 is the inlet and is never updated.

    Radial diffusion uses the conservative (finite-volume) form
        (1/r) d/dr (r dc/dr) = c'' + (1/r) c'
    with a centred first derivative (second-order; the earlier one-sided
    version was first-order and less stable next to the axis).

    Species are independent in transport, so each one is advanced on its own
    and, when D is so large that dt exceeds the explicit stability limit
    (e.g. the H atom, D ~ 1.3 cm2/s, on fine radial grids), it is sub-stepped.
    Species within the limit are advanced exactly as before.

    Wall: wfac[iz, k] (per axial node, so the quartz lamp section can differ from the steel tube)
    < 0 keeps the wall row at its held value (0: perfect sink,
    gamma = 1). wfac[iz, k] >= 0 applies the partial-uptake condition
    -D dc/dr = gamma_eff cbar/4 c_wall after every step, with a second-order
    one-sided derivative: c_wall = (4 c1 - c2) / (3 + wfac), wfac = gamma_eff cbar dr/(2D)
    (Funcs/wall_uptake.py). wfac = 0 is a zero-flux (reflecting) wall.
    """
    dr2 = dr * dr
    conv = (2.0 * Qtot) / (np.pi * Rtot ** 4)
    num_u = len(u)

    # Radial positions (absolute distance from the axis)
    r1d = np.empty(Rgrid, dtype=np.float64)
    for ir in range(Rgrid):
        r1d[ir] = abs((ir - Rgrid / 2.0 + 0.5) * dr)
    u_max = conv * Rtot * Rtot

    old = np.empty((Rgrid, Zgrid), dtype=np.float64)

    for ku in range(num_u):
        k = u[ku]

        # ---- explicit stability: number of sub-steps for this species ----
        d_max = 0.0
        dx_min = 1e30
        for ir in range(Rgrid):
            for iz in range(1, Zgrid):
                if D[ir, iz, k] > d_max:
                    d_max = D[ir, iz, k]
                if dx[ir, iz, k] < dx_min:
                    dx_min = dx[ir, iz, k]
        lam = dt * (d_max * (2.0 / dr2 + 2.0 / (dx_min * dx_min)) + u_max / dx_min)
        nsub = 1
        if lam > 0.9:
            nsub = int(np.ceil(lam / 0.9))
        dts = dt / nsub

        for m in range(timesteps * nsub):
            for ir in range(Rgrid):
                for iz in range(Zgrid):
                    old[ir, iz] = c[ir, iz, k]

            for ir in range(1, sp):
                rv = r1d[ir]
                flow_fac = conv * (Rtot * Rtot - rv * rv)
                # row ir-1 is further from the axis, row ir+1 closer
                # (for ir = sp-1, row sp is the mirror of sp-1)
                for iz in range(1, Zgrid):
                    c0 = old[ir, iz]
                    c_out = old[ir - 1, iz]
                    c_in = old[ir + 1, iz]
                    pb = (c_out - 2.0 * c0 + c_in) / dr2
                    pa = (c_out - c_in) / (2.0 * dr * rv)
                    h_m = dx[ir, iz, k]
                    c_m = old[ir, iz - 1]
                    if iz < Zgrid - 1:
                        h_p = dx[ir, iz + 1, k]
                        pc = 2.0 * ((old[ir, iz + 1] - c0) / h_p
                                    - (c0 - c_m) / h_m) / (h_p + h_m)
                    else:
                        # zero-gradient outlet
                        pc = -(c0 - c_m) / (h_m * h_m)
                    diff = D[ir, iz, k] * (pa + pb + pc)
                    adv = flow_fac * (c0 - c_m) / h_m
                    c[ir, iz, k] = c0 + dts * (diff - adv)

            # Wall row (r = R) for partially sticky species (per axial node)
            for iz in range(1, Zgrid):
                if wfac[iz, k] >= 0.0:
                    cw = (4.0 * c[1, iz, k] - c[2, iz, k]) / (3.0 + wfac[iz, k])
                    c[0, iz, k] = cw if cw > 0.0 else 0.0

            # Symmetry: mirror the computed half
            for ir in range(sp, Rgrid):
                mirror = Rgrid - 1 - ir
                for iz in range(Zgrid):
                    c[ir, iz, k] = c[mirror, iz, k]

    return c


def odesolve(timesteps, Zgrid, Rgrid, dt, D, Rtot, dr, dx, Qtot, c, u, rrc, modelparams, OHsource,
             lit_nodes=0):
    """PDE solver for diffusion + convection in cylindrical tube.

    lit_nodes: the first lit_nodes axial nodes are the quartz lamp section; they use
    modelparams.wall_uptake['quartz'] for the wall when that is given (tube 1 only).

    For model_mode='flowtube2', chemistry is handled externally by ode_solv_batch,
    so only diffusion and convection are computed here.
    For model_mode='flowtube1', chemistry term3 is computed in pure Python (fallback).
    """
    num = len(modelparams.comp_namelist)
    sp = int(Rgrid) // 2
    is_flowtube1 = (modelparams.model_mode == 'flowtube1')

    if not is_flowtube1:
        # flowtube2 / kinetic: pure diffusion + convection (no inline chemistry)
        # Ensure arrays are float64 contiguous for Numba
        c_f  = np.ascontiguousarray(c, dtype=np.float64)
        D_f  = np.ascontiguousarray(D, dtype=np.float64)
        dx_f = np.ascontiguousarray(dx, dtype=np.float64)
        u_a  = np.asarray(u, dtype=np.int64)
        w_steel = wall_factor(modelparams, D_f, float(dr))
        wfac = np.repeat(np.asarray(w_steel, dtype=np.float64)[np.newaxis, :], int(Zgrid), axis=0)
        if lit_nodes > 0 and has_quartz(modelparams):
            wfac[:int(lit_nodes), :] = wall_factor(modelparams, D_f, float(dr), region='quartz')
        wfac = np.ascontiguousarray(wfac)

        c_f = _odesolve_inner(int(timesteps), int(Zgrid), int(Rgrid),
                              float(dt), D_f, float(Rtot), float(dr), dx_f,
                              float(Qtot), c_f, u_a, sp, wfac)
        return c_f
    else:
        # flowtube1 mode: fall back to original vectorized Python with inline chemistry
        initc = c  # alias, same as original
        _r1d = np.abs((np.arange(int(Rgrid), dtype=np.float64) - int(Rgrid) / 2 + 0.5) * float(dr))
        r = np.broadcast_to(_r1d[:, np.newaxis, np.newaxis], (int(Rgrid), int(Zgrid), num)).copy()

        term1 = np.zeros([int(Rgrid), int(Zgrid), num])
        term2 = np.zeros([int(Rgrid), int(Zgrid), num])
        term3 = np.zeros([int(Rgrid), int(Zgrid), num])

        dr2 = float(dr) ** 2

        for m in range(timesteps):
            # centred 1/r term (conservative form), see _odesolve_inner
            p_a = (initc[0:sp - 1, 1:-1, u] - initc[2:sp + 1, 1:-1, u]) / (2. * float(dr) * r[1:sp, 1:-1, u])
            p_b = (initc[2:sp + 1, 1:-1, u] - 2. * initc[1:sp, 1:-1, u] + initc[0:sp - 1, 1:-1, u]) / dr2
            h_m = dx[1:sp, 1:-1, u]   # spacing iz-1 -> iz
            h_p = dx[1:sp, 2:, u]     # spacing iz -> iz+1
            p_c = 2.0 * ((initc[1:sp, 2:, u] - initc[1:sp, 1:-1, u]) / h_p
                         - (initc[1:sp, 1:-1, u] - initc[1:sp, 0:-2, u]) / h_m) / (h_p + h_m)
            term1[1:sp, 1:-1, u] = D[1:sp, 1:-1, u] * (p_a + p_b + p_c)

            conv_fac = (2. * Qtot) / (np.pi * Rtot ** 4) * (Rtot ** 2 - r[1:sp, 1:-1, u] ** 2)
            term2[1:sp, 1:-1, u] = conv_fac * (initc[1:sp, 1:-1, u] - initc[1:sp, 0:-2, u]) / dx[1:sp, 1:-1, u]

            p_a_end = (initc[0:sp - 1, -1, u] - initc[2:sp + 1, -1, u]) / (2. * float(dr) * r[1:sp, -1, u])
            p_b_end = (initc[2:sp + 1, -1, u] - 2. * initc[1:sp, -1, u] + initc[0:sp - 1, -1, u]) / dr2
            p_c_end = -(initc[1:sp, -1, u] - initc[1:sp, -2, u]) / dx[1:sp, -1, u] ** 2   # zero-gradient outlet
            term1[1:sp, -1, u] = D[1:sp, -1, u] * (p_a_end + p_b_end + p_c_end)

            conv_fac_end = (2. * Qtot) / (np.pi * Rtot ** 4) * (Rtot ** 2 - r[1:sp, -1, u] ** 2)
            term2[1:sp, -1, u] = conv_fac_end * (initc[1:sp, -1, u] - initc[1:sp, -2, u]) / dx[1:sp, -1, u]

            # Chemistry term for flowtube1 mode
            term3 = np.zeros([int(Rgrid), int(Zgrid), num])
            const_comp_set = set(modelparams.const_comp)
            for comp_na in modelparams.comp_namelist:
                if comp_na not in const_comp_set:
                    key_name = str(comp_na) + '_comp_indx'
                    compi = modelparams.dydt_vst[key_name]
                    key_name = str(comp_na) + '_res'
                    dydt_rec = modelparams.dydt_vst[key_name]
                    key_name = str(comp_na) + '_reac_sign'
                    reac_sign = modelparams.dydt_vst[key_name]
                    reac_count = 0
                    for i in dydt_rec[0, :]:
                        i = int(i)
                        # Chemistry from z = 1 only: z = 0 is the inflow boundary
                        # (never advected), so reacting there would accumulate.
                        gprate = initc[1:sp, 1:, modelparams.rindx_g[i, 0:modelparams.nreac_g[i]]] ** modelparams.rstoi_g[i, 0:modelparams.nreac_g[i]]
                        if len(modelparams.rstoi_g[i, 0:modelparams.nreac_g[i]]) > 1:
                            gprate1 = gprate[:, :, 0] * gprate[:, :, -1] * rrc[i]
                        else:
                            gprate1 = gprate[:, :, 0] * rrc[i]
                        term3[1:sp, 1:, compi] += reac_sign[reac_count] * gprate1
                        reac_count += 1

            c[0:sp, :, u] = dt * (term1[0:sp, :, u] - term2[0:sp, :, u] + term3[0:sp, :, u]) + initc[0:sp, :, u]
            c[sp:, :, u] = np.flipud(c[0:sp, :, u])
            initc = c

        return c