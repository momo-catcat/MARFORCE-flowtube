# Refit of the continuous-source Itx from the SA case with the corrected solver:
#   - light-driven reactions off downstream of the lamp (cmd_calib5.py)
#   - inlet column z = 0 held at the incoming gas (restore_inlet_column)
#   - chemistry called on every transport step (timesteps=1, 2 ms) so the
#     lit exposure is the real ~0.018 s, not 20 s per iteration
#   - convergence judged every converge_dt = 0.1 s of model time
# Same geometry/grid as run_SA_sweep_R30*.py. Outputs go to
# Export_files/OH_it_production_v2/ (separate folder: no warm start from
# runs made with the old scheme).
#
# usage: python run_SA_refit_lampfix.py ITX [ITX ...] [--kd 4e-14] [--kt 5e-13]
#        python run_SA_refit_lampfix.py --summary

import os, sys, time, argparse, multiprocessing
import numpy as np
import pandas as pd
from Funcs.Calcu_by_flow import calculate_concentrations
from Funcs.Run_flowtube import Run_flowtube

MEAS_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Input_files', 'SA_OH_orbitrap.csv')  # measured SA / dimer (1 Aug 2024)
N_STEADY = 50
HERE = os.path.dirname(os.path.abspath(__file__))
EXPORT_DIR = os.path.join(HERE, "Export_files", "OH_it_production_v2")
H2O2_TAG = ''          # set to _h2o2g<gamma> by --h2o2-gamma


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
    Qx=20, sampleflow=22.4,
    outflowLocation='before', fullOrSimpleModel='full',
    ISOPratio=5e-6, SO2ratio=5e-3, O2ratio=0.209,
    Zgridl=4, Rgridl=30, Zgrid1=20, Rgrid1=30, Zgrid2=20, Rgrid2=30,
    dt=2e-3, timesteps=1, inter_acc=1e-6, converge_dt=0.1,
    fix_timstep=2, model_mode='flowtube2', num_plot=500,
    Diff_setname=['OH', 'HO2', 'SO3', 'H2SO4', 'H', 'O'],
    Diff_set=[0.215, 0.141, 0.126, 0.088, 0.20, 0.20],
    sch_name='mcm_export.fac', tsv_file='mcm_export_species.tsv',
    folder_mechaism='SA', flag_mech='1',
    const_comp=['SO2', 'O2', 'H2O'],
    Init_comp=['O2'], Init_set='off',
    key_spe_for_plot='H2SO4',
    plot_spec=['OH', 'SO3', 'H2SO4', 'HO2', 'HSO3', 'H2O2', 'SO2', 'H2O', 'O2'],
    file_name='OH_it_production_v2.csv',
    dil_fac_now=0, wall_loss_set=0,
    tot_time=10, save_step=0.5, pars_skip=0,
)


def out_name(itx, kd, kt, p=base_params):
    return (f"R{p['Rgrid1']}L{p['Zgridl'] + p['Zgrid1']}"
            f"inter_acc{p['timesteps'] * p['inter_acc'] / 10000:.0e}dt{p['dt']:.0e}timstep{p['timesteps']:.0e}"
            f"itx{itx:.1e}{mode_tag(itx, kd, kt)}_allstage_final_results.csv")


def mode_tag(itx, kd, kt):
    # full-precision tag so nearby Itx / kDimer values never share a file name
    return f"flowtube2_itx{itx:.3e}_kd{kd:.2e}_kt{kt:.2e}" + H2O2_TAG


def summary():
    if not os.path.exists(MEAS_FILE):
        print(f'summary skipped: measured file {MEAS_FILE} not found'); return
    meas = pd.read_csv(MEAS_FILE).tail(N_STEADY)
    msa, mdm = meas['SA'].mean(), meas['SAdimer'].mean()
    rows = []
    for f in sorted(os.listdir(EXPORT_DIR)):
        if f.endswith('_allstage_final_results.csv'):
            df = pd.read_csv(os.path.join(EXPORT_DIR, f), index_col=0)
            if 'flowtube2_itx' in f:        # full-precision tag
                itx = float(f.split('flowtube2_itx')[1].split('_kd')[0])
            else:                            # older files: Itx rounded to 2 digits
                itx = float(f.split('itx')[1].split('flowtube2')[0])
            dt = float(f.split('dt')[1].split('timstep')[0])
            rg = int(f.split('R')[1].split('L')[0])
            zl = int(f.split('L')[1].split('inter')[0])
            kd = f.split('_kd')[1].split('_kt')[0]
            kt = f.split('_kt')[1].split('_allstage')[0].split('_h2o2g')[0]
            sa, dm = df['H2SO4'].iloc[0], df['H2SO4H2SO4'].iloc[0]
            rows.append(dict(Itx=itx, kDimer=kd, kTrimer=kt, dt=dt, Rgrid=rg, Zgrid_tube1=zl, sim_SA=sa, sim_dimer=dm,
                             SA_err_pct=100 * (sa - msa) / msa, dimer_err_pct=100 * (dm - mdm) / mdm))
    out = pd.DataFrame(rows).sort_values(['kDimer', 'Itx', 'Rgrid', 'Zgrid_tube1', 'dt'])
    print(f"measured SA={msa:.3e}  dimer={mdm:.3e}")
    print(out.to_string(index=False))
    out.to_csv(os.path.join(EXPORT_DIR, 'SA_refit_v2_summary.csv'), index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument('itx', nargs='*', type=float)
    ap.add_argument('--kd', type=float, default=4e-14)
    ap.add_argument('--kt', type=float, default=5e-13)
    ap.add_argument('--dt', type=float, default=base_params['dt'])
    ap.add_argument('--zgridl', type=int, default=base_params['Zgridl'])
    ap.add_argument('--zgrid1', type=int, default=base_params['Zgrid1'])
    ap.add_argument('--zgrid2', type=int, default=base_params['Zgrid2'])
    ap.add_argument('--rgrid', type=int, default=base_params['Rgrid1'], help='radial points, all sections')
    ap.add_argument('--summary', action='store_true')
    ap.add_argument('--outdir', help='Export_files subfolder (default OH_it_production_v2)')
    ap.add_argument('--input', help='input csv in Input_files (default OH_it_production_v2.csv)')
    ap.add_argument('--key', help='convergence species (default H2SO4; use HO2 when SO2 = 0)')
    ap.add_argument('--average', choices=['area', 'flux'], default='area',
                    help='outlet average: cross-section mean or flow-weighted (mixing-cup)')
    ap.add_argument('--h2o2-gamma', type=float,
                    help='wall uptake coefficient for H2O2 only (default: perfect sink like '
                         'every species)')
    a = ap.parse_args()
    if a.h2o2_gamma is not None:
        H2O2_TAG = f'_h2o2g{a.h2o2_gamma:.0e}'
    if a.input:
        base_params['file_name'] = a.input
    if a.key:
        base_params['key_spe_for_plot'] = a.key
    if a.outdir:
        EXPORT_DIR = os.path.join(HERE, "Export_files", a.outdir)
    if a.summary:
        summary(); sys.exit()
    multiprocessing.set_start_method("spawn")
    p = {**base_params, 'dt': a.dt, 'Zgridl': a.zgridl, 'Zgrid1': a.zgrid1, 'Zgrid2': a.zgrid2,
         'Rgridl': a.rgrid, 'Rgrid1': a.rgrid, 'Rgrid2': a.rgrid}
    for itx in a.itx:
        if os.path.exists(os.path.join(EXPORT_DIR, out_name(itx, a.kd, a.kt, p))):
            print(f"skip Itx={itx:.2e} (exists)"); continue
        mp = SimulationParams(**{**p, 'Itx': itx, 'kDimer_value': a.kd,
                                 'kTrimer_value': a.kt,
                                 'model_mode': mode_tag(itx, a.kd, a.kt),
                                 'outlet_average': a.average})
        if a.h2o2_gamma is not None:
            mp.wall_uptake = {'mode': 'single', 'gamma': 1.0, 'override': {'H2O2': a.h2o2_gamma}}
        calculate_concentrations(mp)
        if a.outdir:
            os.makedirs(EXPORT_DIR, exist_ok=True)
            mp.export_file_folder = EXPORT_DIR + '/'
        t0 = time.perf_counter()
        Run_flowtube(mp, mp.OHconc)
        print(f"Itx={itx:.2e} done in {(time.perf_counter() - t0) / 60:.1f} min", flush=True)
    summary()
