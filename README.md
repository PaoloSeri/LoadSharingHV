# Load-Sharing Reliability of HV Cable Insulation

MATLAB code for the load-sharing insulation reliability model described in:

> P. Seri, "A Load-Sharing Approach to Improved Reliability Assessment of High Voltage Cables," *IEEE Transactions on Power Delivery*, vol. 41, no. 6, pp. 3614–3623, Dec. 2026, doi: [10.1109/TPWRD.2026.3718716](https://doi.org/10.1109/TPWRD.2026.3718716).

## What this is

Conventional HV insulation design treats the dielectric as a series chain: the insulation fails when its weakest element fails. That model ignores stress redistribution. When one layer degrades or breaks down, the voltage it used to carry moves onto the surviving layers, which raises their local field and their hazard rate.

This repository implements the alternative: a load-sharing model. The insulation is split into `N` discrete elements. Every combination of intact and failed elements is a system state with its own field distribution. State-to-state transitions are driven by element hazard rates, and a Markov balance equation gives the reliability of the whole stack over time. The result is a reliability curve that sits above the series-model curve, so the predicted useful life is longer.

The code compares the two models side by side and reports the design life at a target reliability (default 99.9%).

## Files

| File | Role |
|------|------|
| `ParallelOcchini.m` | Full-size cylindrical cable (radial elements over length `L`) tested on flat square specimens. Field redistributed via `FailFieldRedistribution`. |
| `ParallelOcchini_circular.m` | Cylindrical design with a cylindrical test-specimen size-effect scaling. Field redistributed via `FailFieldRedistribution`. |
| `ParallelOcchini_planar.m` | Planar design tested on a flat specimen. Uniform field, no radial redistribution. |
| `FailFieldRedistribution.m` | Helper. Returns the post-failure field profile of a cylindrical stack after a given set of elements has failed. |

The three `ParallelOcchini*` scripts share the same structure. They differ in geometry and in how the statistical size-effect factor `C(Theta)` scales the test-specimen data up to the design. The two cylindrical scripts redistribute the field through `FailFieldRedistribution`; the planar script uses the uniform `V / (d - i*dx)` field directly.

## Model at a glance

Each element follows a two-stress life law with voltage endurance coefficient `beta_e` and thermal coefficient `beta_t`:

```
R_element(t) = exp( -C * E^beta_e * t^beta_t )
```

- `C` packs the material constant `C0` and the size effect that maps flat/cylindrical test specimens to the real design.
- `C0` is set here for R = 0.999 after 30 years at 165 kV/mm.
- For a state where elements `xk` have failed, the surviving elements see a raised field `E`. In the cylindrical case `FailFieldRedistribution.m` recomputes that field; in the planar case the field rises as `V / (d - i*dx)`.
- Element hazard rates feed a transition-rate matrix `A`. The ODE system `dP/dt = A*P` is solved symbolically with `dsolve`. The probability of the intact state is the series reliability `Rs`; the sum over all non-collapsed states is the load-sharing reliability `Rp`.

## Requirements

- MATLAB with the Symbolic Math Toolbox (uses `syms`, `dsolve`) and the Curve Fitting Toolbox (uses `fit`, `prepareCurveData`, `fittype`).
- No other dependencies.

## Running it

Open any `ParallelOcchini*` script and run it. Each script is self-contained: edit the parameters at the top, then run.

```matlab
% Example parameters in ParallelOcchini_circular.m
V  = 550e3;   % applied voltage [V]
N  = 15;      % number of radial elements
rD0 = 15e-3;  % inner insulation radius [m]
rD1 = 22e-3;  % outer insulation radius [m]
beta_e = 25;  % voltage endurance coefficient
beta_t = 3;   % thermal/time exponent
```

The script prints a progress fraction each time step, plots `R(t)` for both models as it goes, and at the end fits both curves to a power law. It prints the design life at R = 99.9% for each model:

- `Ls` — useful life from the series model.
- `Lp` — useful life from the load-sharing model.

`Lp` is always greater than `Ls`. The paper reports, for example, 20.2 vs. 35.2 years (planar), 25 vs. 45.8 years (cylindrical), and 14.9 vs. 23.2 years (mixed) at a 0.1% failure probability.

## Notes on cost and accuracy

- State count grows as `2^N`. The scripts use `N = 15` and loop over all combinations with `nchoosek`, so runtime and memory grow fast with `N`. Keep `N` small unless you have a reason to push it.
- The symbolic solve in `dsolve` is recomputed at every time step. For quick parameter sweeps, consider caching or switching to a numerical ODE solver.
- Results depend entirely on `beta_e`, `beta_t`, and `C0`. These are placeholders here. Replace them with values calibrated to the material under study.

## Limitations

The model does not include partial discharges, space-charge accumulation, moisture ingress, thermal transients, or defect- and cavity-driven non-uniform aging. Those mechanisms need separate submodels or experimental calibration. Treat the predicted lifetime gain as valid only within the assumed degradation regime, and validate before using it for engineering qualification.

## License

No license file is present in this repository. Add one before redistributing or reusing the code.

## Citation

```bibtex
@article{seri2026loadsharing,
  author  = {Seri, P.},
  title   = {A Load-Sharing Approach to Improved Reliability Assessment of High Voltage Cables},
  journal = {IEEE Transactions on Power Delivery},
  volume  = {41},
  number  = {6},
  pages   = {3614--3623},
  year    = {2026},
  doi     = {10.1109/TPWRD.2026.3718716}
}
```
