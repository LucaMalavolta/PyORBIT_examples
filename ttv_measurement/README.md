# Transit-timing measurements

The YAML examples use simulated transit photometry and show the four ways to
identify individual events in PyORBIT. The notebook
[make_simulated_datasets.ipynb](make_simulated_datasets.ipynb) contains the
photometric simulations.

## Joint photometry and radial velocities with two planets

[Model 017](ttv_twoplanets_batman_model017_joint_rv.yaml) fits six transits of
planet b, three transits of planet c, and 100 radial velocities containing both
planets. It reuses the tracked WASP-47-like light curve and adds a
[synthetic RV dataset](twoplanets_transits/WASP47_simulated_RV.dat).
Both datasets use the same time origin and times in days. RV values and their
standard errors are in m/s.

Both planet definitions enable `use_linear_ephemeris: True`. The ancillary
columns `id_transit_b` and `id_transit_c` supply orbital cycle numbers for
their respective planet. At each likelihood evaluation PyORBIT fits
`Tc + N * P` to each planet's sampled mid-transit times, then uses that
planet's derived `P` and `Tc` for its Keplerian RV component. The photometric
model keeps fitting the individual transit centers. There must be at least
two distinct observed cycles per enabled planet. With one input per transit,
set the orbital cycle as `inputs.<dataset>.id_transit`.

### Run in WSL

Use a PyORBIT checkout containing the linear-ephemeris implementation.
The commands below assume the PyORBIT and PyORBIT_examples checkouts are
siblings and start in `PyORBIT_examples/ttv_measurement`.

```bash
conda activate pyorbit
export PYTHONPATH="$(realpath ../../PyORBIT)${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg

config=ttv_twoplanets_batman_model017_joint_rv.yaml
python -c 'import numpy as np; from pyorbit.pyorbit_run import pyorbit_run; np.random.seed(42); pyorbit_run()' emcee "$config"
pyorbit_results emcee "$config" -wp -w -compute_rv_like
```

The seeded Python invocation runs the same entry point as
`pyorbit_run emcee "$config"`. PyORBIT reuses an existing checkpoint for the same
output name. Use an unused output name in a copy of the YAML for a fresh run.

The results are written under `ttv_twoplanets_batman_model017_joint_rv/emcee_plot/`.
In `planet_samples/`, inspect `b_P.dat`, `b_Tc.dat`, `c_P.dat` and `c_Tc.dat`
for the derived ephemerides, and `b_K.dat` and `c_K.dat` for the RV amplitudes.
The per-transit samples, such as `b_Tc_0.dat`, can be paired with the derived
ephemeris samples to compute O-C. This is a short demonstration run. Use longer
chains and check convergence for scientific inference.

### Regenerate the RV data

The RVs have circular components with amplitudes of 110 and 14 m/s, a common
offset of 8 m/s, and independent Gaussian errors of 2.5 m/s. The injected RV
phase for each planet uses the line through its simulated photometric mid-times.
The fit allows eccentric orbits and estimates the amplitudes, eccentricities,
and orbital phases from the joint data.

```python
import numpy as np

rng = np.random.default_rng(20261224)
time = np.sort(rng.uniform(0.0, 55.0, 100))
sigma = np.full_like(time, 2.5)
rv = 8.0 + rng.normal(0.0, sigma)
ttv_seconds = np.array([0, 60, 80, 40, -30, -60])
for n, nominal_tc, nominal_p, amplitude in [
    (6, 2.17, 4.159151, 110.0),
    (3, 1.97, 9.030501, 14.0),
]:
    cycles = np.arange(n)
    mid_times = nominal_tc + cycles * nominal_p + ttv_seconds[:n] / 86400.0
    tc, period = np.polynomial.polynomial.polyfit(cycles, mid_times, 1)
    rv -= amplitude * np.sin(2.0 * np.pi * (time - tc) / period)
flags = np.zeros_like(time, dtype=int)
np.savetxt(
    "twoplanets_transits/WASP47_simulated_RV.dat",
    np.column_stack((time, rv, sigma, flags, flags, flags - 1)),
    fmt=["%.8f", "%.6f", "%.2f", "%d", "%d", "%d"],
    header="time[day] RV[m/s] RV_error[m/s] jitter offset subset",
)
```
