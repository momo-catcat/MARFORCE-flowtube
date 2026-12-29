# SUN (photolysis) sensitivity sweep for isoprene (manuscript Figure 9),
# rerun with the corrected solver:
#   - Itx = 2.860e-5 s-1 from the SA refit (run_SA_refit_v2.py, R60L40, Q2 = sample flow 22.4 slpm,
#     area-mean outlet, kDimer 1.488e-11, kTrimer 1.7e-11; 2026-12-11)
#   - inlet column held at incoming gas, photolysis off downstream of the lamp
#   - chemistry every `timesteps` x dt (default 8 x 0.25 ms = 2 ms)
#   - convergence judged every 0.1 s of model time
# Settings otherwise as Start_SetParam_SUN_*.py (R60L40, SUNfinal mechanism,
# CO 100 ppb). Outputs: Export_files/ISOP_OH_SUN_v2/ (one file set per sun_a).
#
# usage: python run_Isoprene_SUN_v2.py SUN_A [SUN_A ...] [--dt 2.5e-4] [--timesteps 8]
#            [--rgrid 60 --zgridl 10 --zgrid1 30 --zgrid2 30] [--itx 2.8e-5] [--cold]
#            [--wall-sink | --wall-sink-except FORMULA.. | --wall-gamma G | --wall-logc X] [--wall-sticky SP ...] [--mech FILE]
#            default wall (2026-12-15): radicals (RO2, OH, HO2, ...) and the species with a formula in
#            STICKY_FORMULAS (the highly oxidized C5 products) stick (gamma 1); ISOPOOH/IEPOX do not
#            (ISOPOOH calibration covers tube-2 loss, IEPOX does not convert on metal; --isopooh-gamma G
#            makes the ISOPOOH isomers partly sticky on steel),
#            every other closed-shell species gamma 0 whatever its volatility; --wall-sticky none
#            drops the formula list; --wall-logc 2.5 gives the previous volatility rule.
#            Lamp section (quartz, first Zgridl nodes of tube 1): only radicals stick, every
#            closed-shell species gamma 0 (default rule only; --no-quartz uses the steel rule there)
#            default mechanism (user decision 2026-12-16, "version 3"):
#            isoprene_reduced_plus_v5_LAMP_ROOOH_C5RO2in.eqn = LAMP (every J = multiplier x Itx)
#            + RO2 + OH -> ROOOH + measured lamp-made C5H11O5/C5H11O4 as input; the placeholder
#            precursors PREC5O5/PREC5O4 are injected automatically when the input csv has
#            PREC5O5conc/PREC5O4conc columns (otherwise they are 0 and a warning is printed).
#            --mech isoprene_reduced_plus_v5_LAMP.eqn gives version 1 (original reduced Wennberg 2018);
#            --mech isoprene_reduced_plus_v5_SUNfinal.eqn for the SUN-scaled photolysis
#            --itx 0 runs a lamp-off stage (no OH, no photolysis)
#        python run_Isoprene_SUN_v2.py --summary
# The chemistry step is dt*timesteps. --cold deletes the grid's warm-start file first,
# so runs with different settings cannot seed each other.

import os, sys, time, argparse, multiprocessing
import numpy as np
import pandas as pd
from Funcs.Calcu_by_flow import calculate_concentrations
from Funcs.Run_flowtube import Run_flowtube

HERE = os.path.dirname(os.path.abspath(__file__))
EXPORT_DIR = os.path.join(HERE, "Export_files", "ISOP_OH_SUN_v2")
CO_PPB = 100.0                 # constant CO background (ppb); set by --co-ppb
KEY_SPECIES = ['OH', 'HO2', 'ISOP1OH2OOH', 'IDHDP', 'ICPDH', 'IDHPE', 'HAC', 'GLYC']


class SimulationParams:
    def __init__(self, **kwargs):
        for key, value in kwargs.items():
            setattr(self, key, value)
        for key, value in self.__dict__.items():
            if isinstance(value, (int, float)):
                if not key.startswith("Zgrid") and not key.startswith("Rgrid") and key != "timesteps":
                    setattr(self, key, np.float32(value))
        for grid_key in ["Zgrid1", "Rgrid1", "Zgrid2", "Rgrid2", "Zgridl", "Rgridl",
                         "Zgrid_p", "Zgrid_s", "Rgrid_p", "timesteps"]:
            if hasattr(self, grid_key):
                setattr(self, grid_key, int(getattr(self, grid_key)))
        self.Rgrid = int(self.Rgrid1)
        for key, value in self.__dict__.items():
            if isinstance(value, (list, tuple, np.ndarray)):
                if all(isinstance(i, (int, float)) for i in value):
                    setattr(self, key, np.array(value, dtype=np.float32))


base_params = dict(
    p=101000, TEMP=293.15,
    Rl=0.78, Ll=2.7, R1=0.78, L1=26, R2=1.2, L2=68,
    Itx=2.860e-5,
    Qx=20, sampleflow=22.4,
    outflowLocation='before', fullOrSimpleModel='full',
    ISOPratio=5e-6, SO2ratio=5e-3, O2ratio=0.209,
    Zgridl=10, Rgridl=60, Zgrid1=30, Rgrid1=60, Zgrid2=30, Rgrid2=60,
    dt=2.5e-4, timesteps=8, inter_acc=1e-5, converge_dt=0.1,
    fix_timstep=2, model_mode='flowtube2', num_plot=1000,
    Diff_setname=['OH', 'HO2', 'SO3', 'H2SO4'],
    Diff_set=[0.215, 0.141, 0.126, 0.088],
    sch_name='isoprene_reduced_plus_v5_SUNfinal.eqn',
    tsv_file='SMILE_formula.csv',
    folder_mechaism='Isoprene/Wennberg', flag_mech='0',
    const_comp=['O2', 'H2O'],
    Init_comp=['ISOP1OH2OOH'], Init_set='on',
    key_spe_for_plot='IDHDP',
    plot_spec=['ISOP1OH2OOH', 'H2O', 'OH', 'HO2', 'IDHDP', 'ICPDH', 'IDHPE', 'HAC', 'GLYC',
               'IHPOO1', 'IHPOO2', 'IHPOO3'],
    file_name='ISOP_OH_SUN_v2.csv',
    dil_fac_now=0, wall_loss_set=0,
    tot_time=10, save_step=0.5, pars_skip=0,
)


def wall_tag(cfg):
    if not cfg:
        return ''
    tag = (f"_wallg{cfg['gamma']:.0e}" if cfg['mode'] == 'single'
           else f"_walllogC{cfg['logCstar_max']:g}")
    if cfg.get('override'):
        tag += cfg.get('override_tag') or '_st' + '-'.join(sorted(cfg['override']))
    if cfg.get('quartz'):
        tag += '_qz' + wall_tag(cfg['quartz']).replace('_wall', '')
    return tag


# formulas whose species stick to the wall in the default wall rule (user decision 2026-12-15)
# C5H10O3 (ISOPOOH, IEPOX) removed 2026-12-15 (user): the ISOPOOH calibration factor already includes the
# loss in the straight (tube-2) steel line, the lamp-off flow test allows at most a small tube-1 loss, and
# IEPOX does not convert on metal (sticky but reversible, Mentler MSc thesis 2018)
STICKY_FORMULAS = ['C5H12O6', 'C5H12O7', 'C5H10O5', 'C5H8O5', 'C5H10O6']

# default mechanism (user decision 2026-12-16): version 3 = LAMP + RO2+OH->ROOOH + measured C5H11O5/C5H11O4
DEFAULT_MECH = 'isoprene_reduced_plus_v5_LAMP_ROOOH_C5RO2in.eqn'
C5RO2IN_PREC = ['PREC5O5', 'PREC5O4']


def formula_species(formula):
    """Mechanism-file species with this formula (from SMILE_formula.csv)."""
    spec = pd.read_csv(os.path.join(HERE, 'input_mechanism', base_params['folder_mechaism'],
                                    base_params['tsv_file']), sep=';', encoding='utf-8-sig')
    return sorted(spec.loc[spec['Formula'] == formula, 'Name'])


def make_params(sun_a, overrides):
    p = {**base_params, **overrides, 'sun_a': sun_a}
    p['model_mode'] = (f"flowtube2_SUN{sun_a:.2e}_chem{p['dt'] * p['timesteps']:.1e}_itx{p['Itx']:.3e}"
                       + ('_flux' if p.get('outlet_average') == 'flux' else '')
                       + wall_tag(p.get('wall_uptake'))
                       + ('' if p['sch_name'] == base_params['sch_name']
                          else '_mech' + p['sch_name'].split('_v5_')[-1].replace('.eqn', ''))
                       + ('' if CO_PPB == 100.0 else f'_CO{CO_PPB:g}ppb'))
    wall = p.pop('wall_uptake', None)
    mp = SimulationParams(**p)
    mp.wall_uptake = wall            # dict: keep out of SimulationParams' float conversion
    calculate_concentrations(mp)
    # CO as constant background species, default 100 ppb (as in Start_SetParam_SUN_*.py); --co-ppb changes it
    # (2026-12-28, CO sensitivity test); file names get _CO<ppb>ppb only when it is not 100
    CO_conc = CO_PPB * 1e-9 * mp.p / (1.3806488e-23 * mp.TEMP * 1e6)
    mp.COconc = np.full_like(mp.O2conc, CO_conc)
    mp.const_comp = list(mp.const_comp) + ['CO']
    mp.const_comp_conc = np.transpose([getattr(mp, i + 'conc') for i in mp.const_comp])
    return mp


def summary():
    rows = []
    for f in sorted(os.listdir(EXPORT_DIR)):
        if f.endswith('_allstage_final_results.csv') and '_SUN' in f and '_chem' in f:
            tag = f.split('flowtube2_SUN')[1].split('_allstage')[0].replace('_flux', '')
            mech = tag.split('_mech')[1] if '_mech' in tag else 'SUNfinal'
            tag = tag.split('_mech')[0]
            wall = tag.split('_wall')[1] if '_wall' in tag else 'sink'
            tag = tag.split('_wall')[0]
            sun, chem, itx = tag.split('_chem')[0], tag.split('_chem')[1].split('_itx')[0], tag.split('_itx')[1]
            grid = f.split('inter_acc')[0]
            df = pd.read_csv(os.path.join(EXPORT_DIR, f), index_col=0)
            rows.append({'grid': grid, 'chem_step': float(chem), 'Itx': float(itx), 'sun_a': float(sun),
                         'average': 'flux' if '_flux' in f else 'area', 'wall': wall, 'mech': mech,
                         **{s: df[s].iloc[0] for s in KEY_SPECIES if s in df}})
    out = pd.DataFrame(rows).sort_values(['grid', 'Itx', 'sun_a', 'chem_step'])
    pd.set_option('display.float_format', '{:.3e}'.format)
    print(out.to_string(index=False))
    out.to_csv(os.path.join(EXPORT_DIR, 'SUN_v2_summary.csv'), index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument('sun_a', nargs='*', type=float)
    ap.add_argument('--dt', type=float, default=base_params['dt'])
    ap.add_argument('--timesteps', type=int, default=base_params['timesteps'])
    ap.add_argument('--rgrid', type=int)
    ap.add_argument('--zgridl', type=int)
    ap.add_argument('--zgrid1', type=int)
    ap.add_argument('--zgrid2', type=int)
    ap.add_argument('--itx', type=float)
    ap.add_argument('--cold', action='store_true')
    ap.add_argument('--summary', action='store_true')
    ap.add_argument('--input', help='input csv in Input_files (default ISOP_OH_SUN_v2.csv); '
                                    'results go to Export_files/<input name>')
    ap.add_argument('--average', choices=['area', 'flux'], default='area',
                    help='outlet average: cross-section mean or flow-weighted (mixing-cup)')
    wg = ap.add_mutually_exclusive_group()
    wg.add_argument('--wall-gamma', type=float,
                    help='one uptake coefficient for every closed-shell species (radicals stay 1)')
    wg.add_argument('--wall-sink', action='store_true',
                    help='old wall: every species lost on contact (gamma 1)')
    wg.add_argument('--wall-sink-except', nargs='+', metavar='FORMULA',
                    help='final wall (2026-12-21): every species sticks (gamma 1) in all sections, '
                         'except the species with these formulas (gamma 0), e.g. C5H10O3 '
                         '(ISOPOOH/IEPOX: their calibration was done in the same set-up)')
    wg.add_argument('--wall-logc', type=float,
                    help='closed-shell species with SIMPOL log10 C* (ug m-3) <= this stick (gamma 1), '
                         'the rest do not (gamma 0); radicals stay 1')
    ap.add_argument('--isopooh-gamma', type=float, default=0.0,
                    help='wall uptake coefficient on steel of the ISOPOOH isomers in the default wall rule '
                         '(default 0, not sticky; IEPOX stays 0); the lamp section (quartz) keeps 0')
    ap.add_argument('--no-quartz', action='store_true',
                    help='use the steel wall rule in the lamp section too (default: quartz rule there)')
    ap.add_argument('--wall-sticky', nargs='+', default=None,
                    help='species kept at gamma = 1 whatever the wall mode (e.g. H2O2)')
    ap.add_argument('--init-extra', nargs='+', default=[],
                    help='extra species injected at the tube-1 inlet with ISOPOOH; each needs a '
                         '<species>conc column in the input csv (e.g. MVK MACR for wall-converted ISOPOOH)')
    ap.add_argument('--mech', help='mechanism file in input_mechanism/Isoprene/Wennberg '
                                   '(default ' + DEFAULT_MECH + ', version 3; '
                                   'isoprene_reduced_plus_v5_LAMP.eqn = version 1; '
                                   'isoprene_reduced_plus_v5_SUNfinal.eqn for SUN-scaled photolysis)')
    ap.add_argument('--co-ppb', type=float, default=100.0,
                    help='constant CO background in ppb (default 100; 2026-12-28 CO sensitivity test)')
    a = ap.parse_args()
    CO_PPB = a.co_ppb
    if a.input:
        base_params['file_name'] = a.input
        EXPORT_DIR = os.path.join(HERE, "Export_files", a.input[:-4])
    if a.summary:
        summary(); sys.exit()
    multiprocessing.set_start_method("spawn")
    ov = {'dt': a.dt, 'timesteps': a.timesteps, 'outlet_average': a.average}
    # default wall (user decision 2026-12-15): radicals stick (gamma 1), and so do the species
    # with a formula in STICKY_FORMULAS, the highly oxidized C5 products C5H12O6, C5H12O7,
    # C5H10O5, C5H8O5, C5H10O6; every other closed-shell species, H2O2, ISOPOOH and IEPOX included,
    # has gamma 0. --isopooh-gamma G > 0 gives the ISOPOOH isomers gamma G on steel.
    # Previous default (2026-12-11): --wall-logc 2.5 (SIMPOL log10 C* <= 2.5 sticks).
    # --wall-sink gives the old all-sticky wall
    if a.wall_gamma is not None:
        ov['wall_uptake'] = {'mode': 'single', 'gamma': a.wall_gamma}
    elif a.wall_logc is not None:
        ov['wall_uptake'] = {'mode': 'volatility', 'logCstar_max': a.wall_logc}
    elif a.wall_sink_except:
        # final wall (user decision 2026-12-21): all species sticky (radicals and closed-shell, steel and
        # quartz alike), except the formulas given (C5H10O3 = ISOPOOH isomers + IEPOX, gamma 0)
        ov['wall_uptake'] = {'mode': 'single', 'gamma': 1.0,
                             'override': {sp: 0.0 for f in a.wall_sink_except for sp in formula_species(f)},
                             'override_tag': '_ex' + '-'.join(a.wall_sink_except)}
    elif not a.wall_sink:
        ov['wall_uptake'] = {'mode': 'single', 'gamma': 0.0,
                             'override': {**{sp: 1.0 for f in STICKY_FORMULAS for sp in formula_species(f)},
                                          **({sp: a.isopooh_gamma for sp in formula_species('C5H10O3')
                                              if 'OOH' in sp} if a.isopooh_gamma > 0 else {})},
                             'override_tag': '_stC5ox5' + (f'_ipg{a.isopooh_gamma:.0e}'
                                                           if a.isopooh_gamma > 0 else ''),
                             # lamp section is a quartz tube: closed-shell species (ISOPOOH included,
                             # which converts on metal, not quartz) do not stick there; radicals do
                             'quartz': {'mode': 'single', 'gamma': 0.0}}
        if a.no_quartz:
            ov['wall_uptake'].pop('quartz')
    if a.wall_sticky == ['none']:                   # no extra sticky species (drops STICKY_FORMULAS)
        if 'wall_uptake' in ov:
            ov['wall_uptake'].pop('override', None); ov['wall_uptake'].pop('override_tag', None)
    elif a.wall_sticky:                             # explicit list replaces the default sticky species
        if 'wall_uptake' not in ov:
            ap.error('--wall-sticky needs a wall mode other than --wall-sink')
        ov['wall_uptake']['override'] = {sp: 1.0 for sp in a.wall_sticky}
        ov['wall_uptake'].pop('override_tag', None)
    # default since 2026-12-16: version 3 (was isoprene_reduced_plus_v5_LAMP.eqn since 2026-12-11)
    ov['sch_name'] = a.mech or DEFAULT_MECH
    if 'C5RO2in' in ov['sch_name'] and not a.init_extra:
        # version 3 needs the placeholder precursors of the measured C5H11O5/C5H11O4 at the inlet
        cols = pd.read_csv(os.path.join(HERE, 'Input_files', base_params['file_name']), nrows=0).columns
        a.init_extra = [sp for sp in C5RO2IN_PREC if sp + 'conc' in cols]
        if len(a.init_extra) < len(C5RO2IN_PREC):
            print(f"WARNING: {base_params['file_name']} has no PREC5O5conc/PREC5O4conc columns: "
                  "C5H11O5/C5H11O4 input is 0, the run is RO2+OH->ROOOH only (version 2)", flush=True)
    if a.rgrid: ov.update(Rgridl=a.rgrid, Rgrid1=a.rgrid, Rgrid2=a.rgrid)
    if a.zgridl: ov['Zgridl'] = a.zgridl
    if a.zgrid1: ov['Zgrid1'] = a.zgrid1
    if a.zgrid2: ov['Zgrid2'] = a.zgrid2
    if a.itx is not None: ov['Itx'] = a.itx
    if a.init_extra:
        ov['Init_comp'] = list(base_params['Init_comp']) + list(a.init_extra)
    if ov.get('Itx', base_params['Itx']) == 0:
        # lamp off: IDHDP (the convergence species) stays 0, so judge convergence on ISOPOOH
        ov['key_spe_for_plot'] = 'ISOP1OH2OOH'
    for sun in a.sun_a:
        mp = make_params(sun, ov)
        if a.cold:
            for ext in ('.npz', '.npy'):
                ws = os.path.join(EXPORT_DIR, f"warmstart_stage0_R{mp.Rgrid}L{mp.Zgridl + mp.Zgrid1}{ext}")
                if os.path.exists(ws):
                    os.remove(ws)
        t0 = time.perf_counter()
        # Run_flowtube runs only stages with OH > 0; give every stage a positive flag so
        # lamp-off (--itx 0) stages run too (mp.OHconc itself is left unchanged)
        Run_flowtube(mp, np.ones(len(np.atleast_1d(mp.OHconc))))
        print(f"sun_a={sun:.2e} done in {(time.perf_counter() - t0) / 60:.1f} min", flush=True)
    summary()
