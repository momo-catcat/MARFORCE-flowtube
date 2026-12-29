# Simulations of the revised Br-MION2-Orbitrap / 1,2-ISOPOOH manuscript (MARFORCE v2.1)

Each `cmds_*.txt` file lists one simulation per line. Run the lines from `PANDA520_flowtube/`, either
one by one (`python run_Isoprene_SUN_v2.py ...`) or as a Slurm array with `submit_cmds_slurm.sh`
(see its header). Results are written to `Export_files/<input folder>/<stage>/`. Input files are in
`Input_files/`, mechanisms in `input_mechanism/Isoprene/Wennberg/`.

| Command file | Runs | What it is |
|---|---|---|
| `cmds_final_h2o2ns_itx5p53e-5.txt` | 30 | **Final simulations** (Figure 9, Sect. 3.6): the 13 water-scan and 17 reaction-time-scan lamp-on stages. Reduced Wennberg et al. (2018) mechanism with lamp photolysis (`isoprene_reduced_plus_v5_LAMP.eqn`), OH production rate Itx = 5.53e-5 s-1, every species lost on wall contact except C5H10O3 (ISOPOOH, IEPOX) and H2O2 (`--wall-sink-except C5H10O3 H2O2`), CO 100 ppb. |
| `cmds_SA_v5_SO2trace.txt`, `cmds_SA_kdgrid.txt` | 20 + 125 | Grid of H2SO4-formation simulations (1 Aug 2024, 0.5 sccm SO2 step) over SO2, Itx and the dimer rate coefficient, used to fit Itx (Sect. 2.3.1, Figure A4). Two lines of `cmds_SA_v5_SO2trace.txt` are comments. |
| `cmds_SA_H2O2_calibration.txt` | 6 | H2O2 calibration (Appendix A2): the SO2-free step at Itx 3.39e-5 / 5.53e-5 / 8.77e-5, with H2O2 lost on wall contact (lines 1-3) and not lost (lines 4-6, `--h2o2-gamma 0`). |
| `cmds_SA_so2step05_h2o2ns_check.txt` | 3 | Check of the H2O2 calibration with the end of the 0.5 sccm SO2 step. |
| `cmds_photolysis_test.txt` | 90 | Photolysis sensitivity (Sect. 2.3): the 30 final runs with all photolysis except H2O -> OH + H scaled by 0, 10 and 100 (`isoprene_reduced_plus_v5_LAMP_{J0,Jx10,Jx100}.eqn`). |
| `cmds_CO_test.txt` | 60 | CO sensitivity (Sect. 2.3): the 30 final runs with 0 and 200 ppb CO (`--co-ppb`). |

`run_SA_refit_v2.py` compares the simulated H2SO4 with the measurement in `Input_files/SA_OH_orbitrap.csv`
after each run (summary only; skipped if the file is missing).
