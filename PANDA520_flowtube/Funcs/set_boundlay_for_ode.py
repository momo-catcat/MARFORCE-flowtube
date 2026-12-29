
def set_boundary_conditions(c, old_1, modelparams):
    # Vectorized: use precomputed index array of variable (non-const) components.
    # modelparams.var_comp_indices is set once in cmd_calib5 after eqn_pars.extr_mech.
    idx = modelparams.var_comp_indices
    c[0, :, idx] = old_1[0, :, idx]
    c[-1, :, idx] = old_1[-1, :, idx]
    return c


def set_boundary_conditions_continuousOH_point(c, old_1, modelparams):
    idx = modelparams.var_comp_indices
    c[0, :, idx] = old_1[0, :, idx]
    c[-1, :, idx] = old_1[-1, :, idx]

    # Restore z=0 inlet values for Init_comp species (non-const only).
    # modelparams.var_init_comp_indices is precomputed in cmd_calib5.
    init_idx = modelparams.var_init_comp_indices
    if len(init_idx):
        c[1:-1, 0, init_idx] = old_1[1:-1, 0, init_idx]
    return c


def restore_inlet_column(c, modelparams):
    """Hold the inlet column (z = 0) at the incoming gas composition.

    z = 0 is the inflow boundary: gas that has just entered the tube and has
    had no reaction time yet. Transport never updates it, so chemistry applied
    there is never flushed and accumulates every iteration (a parcel that sits
    under the lamp indefinitely). The original odesolve3 avoided this by
    applying chemistry only from z = 1; the split chemistry solver runs on
    every cell, so the inlet is put back after each chemistry step.
    modelparams.c_inlet (Rgrid x comp_num) is stored in cmd_calib5.
    """
    c_in = getattr(modelparams, 'c_inlet', None)
    if c_in is not None:
        idx = modelparams.var_comp_indices
        c[1:-1, 0, idx] = c_in[1:-1, idx]
    return c


def set_boundary_conditions_point(c, old_1, modelparams):
    idx = modelparams.var_comp_indices
    c[0, :, idx] = old_1[0, :, idx]
    c[-1, :, idx] = old_1[-1, :, idx]
    c[1:-1, 0, idx] = old_1[1:-1, 0, idx]
    return c
