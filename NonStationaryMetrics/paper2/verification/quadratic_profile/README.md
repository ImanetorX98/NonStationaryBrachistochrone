# Quadratic conformal profile in equatorial Kerr

This benchmark accompanies the section “Quadratic conformal profile” of *Adiabatic response of relativistic brachistochrones in conformal Kerr spacetimes*. It compares the canonical flow with the frozen orbit and the two first-order approximations for a prescribed launch in each clock branch.

The runs use `M = 1`, `a = 0.9`, `Ehat = 1.4`, `J = 6` for coordinate arrival time (`t`), and `J = 2.5` for proper time (`tau`). The script evaluates `A(s) = exp(epsilon * (s / 10)**2)` and compares azimuths at 121 common radii covering `8 <= r/M <= 12`. The figure displays the positive amplitudes. The table also includes the two negative-amplitude runs for each branch.

## Reproduce the data and figure

From the repository root, using the Python 3.13 environment specified in the
[dependency lockfile](../../../requirements-lock.txt):

```sh
python3 -m pip install -r NonStationaryMetrics/requirements-lock.txt
python3 NonStationaryMetrics/paper2/verification/quadratic_profile/verify_quadratic_profile.py
```

The script writes `quadratic_profile_residuals.csv` and `fig_quadratic_profile.pdf`
to `output/quadratic_profile/`. Use `--output-dir PATH` for a different destination.
The tracked CSV is the reference table. Values can differ in the last digits
across numerical environments.

The table contains one row per branch and amplitude. The three error columns
are maximum absolute azimuthal residuals in radians against the canonical
solution. The last two columns, `min_abs_H_P` and `min_v_squared`, report the
sampled minima of the absolute radial Hamiltonian derivative and the squared
control speed, respectively. All residuals and minima use the same radial grid.
