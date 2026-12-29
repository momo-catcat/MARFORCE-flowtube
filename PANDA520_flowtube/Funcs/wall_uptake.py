"""Per-species wall uptake coefficient (gamma) for the flow-tube transport.

modelparams.wall_uptake selects the wall treatment:

  None (default)      every transported species is lost on first wall contact
                      (wall concentration held at 0, i.e. gamma = 1). Unchanged behaviour.
  {'mode': 'single', 'gamma': g}
                      radicals keep gamma = 1; every closed-shell species gets gamma = g.
  {'mode': 'volatility', 'logCstar_max': x [, 'table': csv]}
                      radicals keep gamma = 1; closed-shell species with
                      log10 C* (ug m-3, SIMPOL.1, from make_volatility_table.py) <= x get
                      gamma = 1, more volatile ones gamma = 0. Closed-shell species without
                      a C* (inorganics) get gamma = 0, except those in 'sticky' (default HNO3).
  Optional 'override': {species: gamma} is applied last in either mode.
  Optional 'quartz': a second config of the same form, used for the wall of the lamp section
  (quartz tube, first Zgridl nodes of tube 1); without it the lamp section uses the main config.

For gamma < 1 the wall row obeys the partial-uptake (Robin) condition
    -D dc/dr |_R = gamma_eff * cbar / 4 * c_wall,   gamma_eff = gamma / (1 - gamma/2)
(the Motz-Wise correction), applied in Funcs/odesolve3.py after every transport step.
gamma >= 1 keeps the perfect sink (c_wall = 0) exactly as before.
"""
import os
import re
import numpy as np
import pandas as pd

_R = 8.314462618


def _molar_mass(formula):
    m = {'C': 12.011, 'H': 1.008, 'O': 15.999, 'N': 14.007, 'S': 32.06}
    tot = 0.0
    for el, k in re.findall(r'([A-Z][a-z]?)(\d*)', str(formula)):
        if el not in m:
            return np.nan
        tot += m[el] * (int(k) if k else 1)
    return tot if tot > 0 else np.nan


def _is_radical_formula(formula):
    n = {'H': 0, 'N': 0}
    for el, k in re.findall(r'([A-Z][a-z]?)(\d*)', str(formula)):
        if el in n:
            n[el] += int(k) if k else 1
    return (n['H'] + n['N']) % 2 == 1


def wall_gamma(modelparams, cfg=None):
    """Return (gamma, cbar[cm/s]) arrays over modelparams.comp_namelist, or None.
    cfg defaults to modelparams.wall_uptake (the stainless-steel wall)."""
    if cfg is None:
        cfg = getattr(modelparams, 'wall_uptake', None)
    if not cfg:
        return None
    names = list(modelparams.comp_namelist)
    folder = os.path.dirname(modelparams.tsv_file)
    table = cfg.get('table', os.path.join(folder, 'volatility_SIMPOL.csv'))
    if os.path.exists(table):
        vt = pd.read_csv(table).set_index('Name')
    elif cfg['mode'] == 'volatility':
        raise FileNotFoundError(f'volatility table {table} (make_volatility_table.py)')
    else:                                       # 'single' mode needs no table
        vt = pd.DataFrame(columns=['radical', 'MW', 'log10Cstar'])

    gamma = np.ones(len(names))
    cbar = np.full(len(names), np.nan)
    sticky = set(cfg.get('sticky', ['HNO3']))
    for i, s in enumerate(names):
        if s in vt.index:
            radical = bool(vt.loc[s, 'radical'])
            mw = float(vt.loc[s, 'MW'])
            logc = vt.loc[s, 'log10Cstar']
        else:                                   # e.g. H, O atoms: formula = name
            radical = _is_radical_formula(s) or s in ('O', 'O1D', 'O3P')
            mw = _molar_mass(s)
            logc = np.nan
        if np.isfinite(mw):
            cbar[i] = np.sqrt(8.0 * _R * float(modelparams.TEMP) / (np.pi * mw * 1e-3)) * 100.0
        if radical:
            gamma[i] = 1.0
        elif cfg['mode'] == 'single':
            gamma[i] = float(cfg['gamma'])
        elif cfg['mode'] == 'volatility':
            if np.isfinite(logc):
                gamma[i] = 1.0 if logc <= float(cfg['logCstar_max']) else 0.0
            else:
                gamma[i] = 1.0 if s in sticky else 0.0
        else:
            raise ValueError(f"unknown wall_uptake mode {cfg['mode']!r}")
    for s, g in cfg.get('override', {}).items():
        if s in names:
            gamma[names.index(s)] = float(g)
    missing = [s for i, s in enumerate(names) if gamma[i] < 1 and not np.isfinite(cbar[i])]
    if missing:
        raise ValueError(f'no molar mass for partially sticky species {missing}')
    return gamma, cbar


def has_quartz(modelparams):
    cfg = getattr(modelparams, 'wall_uptake', None)
    return bool(cfg) and bool(cfg.get('quartz'))


def wall_factor(modelparams, D, dr, region='steel'):
    """Per-species factor for the wall row update in odesolve3 (len = n species):
    -1 keeps the perfect sink; otherwise w = gamma_eff * cbar * dr / (2 D) and the wall
    value is (4 c1 - c2) / (3 + w) from the next two rows (second-order one-sided).
    region 'quartz' uses modelparams.wall_uptake['quartz'] (lamp section) when given."""
    n = D.shape[-1]
    w = -np.ones(n)
    cache = getattr(modelparams, '_wall_gamma_reg', None)
    if cache is None:
        cache = modelparams._wall_gamma_reg = {}
    if region not in cache:
        cfg = getattr(modelparams, 'wall_uptake', None)
        if region == 'quartz' and has_quartz(modelparams):
            cfg = cfg['quartz']
        cache[region] = wall_gamma(modelparams, cfg)
        g = cache[region]
        if g is not None:
            names = list(modelparams.comp_namelist)
            part = [f'{names[i]}={g[0][i]:.0e}' for i in range(len(names)) if g[0][i] < 1]
            print(f'wall uptake [{region}] {cfg}: {int((g[0] >= 1).sum())} species '
                  f'gamma=1, {len(part)} with gamma<1', flush=True)
    g = cache[region]
    if g is None:
        return w
    gamma, cbar = g
    Dk = np.asarray(D, dtype=np.float64)[1, 1, :]
    for k in range(n):
        if gamma[k] < 1.0 and Dk[k] > 0:
            ge = gamma[k] / (1.0 - 0.5 * gamma[k])
            w[k] = ge * cbar[k] * dr / (2.0 * Dk[k])
    return w
