# PowerModelsDistributionStateEstimation.jl

<img src="https://raw.githubusercontent.com/Electa-Git/PowerModelsDistributionStateEstimation.jl/master/examples/assets/PMDSE_logo_new.png" align="left" width="200" alt="PowerModelsDistributionStateEstimation logo">

<a href="https://github.com/Electa-Git/PowerModelsDistributionStateEstimation.jl/actions?query=workflow%3ACI"><img src="https://github.com/Electa-Git/PowerModelsDistributionStateEstimation.jl/workflows/CI/badge.svg"></img></a>
<a href="https://codecov.io/gh/Electa-Git/PowerModelsDistributionStateEstimation.jl"><img src="https://img.shields.io/codecov/c/github/Electa-Git/PowerModelsDistributionStateEstimation.jl?logo=Codecov"></img></a>
<a href="https://electa-git.github.io/PowerModelsDistributionStateEstimation.jl/stable/"><img src="https://github.com/Electa-Git/PowerModelsDistributionStateEstimation.jl/workflows/Documentation/badge.svg"></img></a>

[![Active Development](https://img.shields.io/badge/Maintenance%20Level-Actively%20Developed-brightgreen.svg)](https://github.com/Electa-Git/PowerModelsDistributionStateEstimation.jl)

PowerModelsDistributionStateEstimation.jl is an extension package of [PowerModelsDistribution.jl](https://github.com/lanl-ansi/PowerModelsDistribution.jl) for Static Power Distribution Network State Estimation. The package is a flexible design tool, enabling benchmarks between different state estimation models. Different state estimation models can be built by using different power flow formulations, state estimation criteria, (in)equality constraints, etc. The package has [documentation](https://electa-git.github.io/PowerModelsDistributionStateEstimation.jl/stable/), which we try to keep up to date.

A state estimator determines the *most-likely* state of power distribution networks given a set of uncertainties, e.g., measurement errors, pseudo-measurements, etc. These uncertainties may pertain to any quantity of any network component, e.g., voltage magnitude (`vm`) of a `bus`, power demand (`pd`) of a `load`, etc.

## Core Problem Specification

Estimation Criteria:
- (Weighted) Least Squares ((W)LS)
- (Weighted) Least Absolute Values ((W)LAV)
- Maximum Likelihood Estimation (MLE)

Measurement Uncertainties:
- a deterministic value `Float64`, or
- a continuous univariate distribution `ContinuousUnivariateDistribution`
	- normal distribution, included through (W)LS or (W)LAV
	- non-normal distributions, included through MLE

## Core Network Constraint Formulations

- Exact Formulations
	- (reduced) ACP
	- (reduced) ACR
	- (reduced) IVR
- Linear Approximation
	- LinDist3Flow

- Other formulations might be added in the future, little preliminary work exists for a SDP relaxation, but it is currently suspended for lack
of research interest. If you would like to contribute (to add formulations or any other addition/improvement), you are welcome to get in touch.

## Data Formats

To use the package, two type of data inputs are required:
- Network data: support exists for OpenDSS “.dss”, matpower ".m" and some specific JSON files 
- Measurement data: CSV “.csv” files

See the [relative section of the docs](https://electa-git.github.io/PowerModelsDistributionStateEstimation.jl/stable/input_data_format/) for more info.

## Bad Data Detection and Identification

As of version 0.4.0, PMDSE supports the following bad data detection and identification functionalities:
- Chi-square analysis
- Largest normalized residuals
- Analysis of residuals from robust LAV estimation

## Examples

Examples on how to use PowerModelsDistributionStateEstimation can be found in Pluto Notebooks inside the `/examples` directory.

## Acknowledgements

This code has been developed at KU Leuven (University of Leuven). The primary
developers are Marta Vanin ([@MartaVanin](https://github.com/MartaVanin)) and Tom Van Acker ([@timmyfaraday](https://github.com/timmyfaraday)) with support from
the following contributors:

- Frederik Geth ([@frederikgeth](https://github.com/frederikgeth)), CSIRO, General PowerModelsDistribution.jl Advice.
- Sander Claeys ([@sanderclaeys](https://github.com/sanderclaeys)), KU Leuven, General PowerModelsDistribution.jl Advice, ENWL data parser.

## Citing PowerModelsDistributionStateEstimation + Additional References

If you find PowerModelsDistributionStateEstimation.jl useful for your work, we kindly invite you to cite our [paper](https://arxiv.org/abs/2011.11614):

```bibtex
@ARTICLE{Vanin2022,
  author={Vanin, Marta and Van Acker, Tom and D'hulst, Reinhilde and Van Hertem, Dirk},
  journal={IEEE Transactions on Power Systems}, 
  title={A Framework for Constrained Static State Estimation in Unbalanced Distribution Networks}, 
  year={2022},
  volume={37},
  number={3},
  pages={2075-2085},
  doi={10.1109/TPWRS.2021.3116291}}

```

If you are particularly interested in the non-Gaussian state estimation capabilities, you can refer to this other [paper](https://ieeexplore.ieee.org/abstract/document/10155202):

```bibtex
@ARTICLE{Vanin2023,
  author={Vanin, Marta and Van Acker, Tom and D’hulst, Reinhilde and Van Hertem, Dirk},
  journal={IEEE Transactions on Instrumentation and Measurement}, 
  title={Exact Modeling of Non-Gaussian Measurement Uncertainty in Distribution System State Estimation}, 
  year={2023},
  volume={},
  number={},
  pages={1-1},
  doi={10.1109/TIM.2023.3287253}}
```

### Additional references: augmented state estimation

It is possible to use the fast prototyping features of PMDSE to augment the state variables, e.g., with network parameters.
This is discussed in the following two references where, jointly to the conventional state, we derive:
1) impedance matrices or cable lengths: https://www.sciencedirect.com/science/article/pii/S0142061523002120
2) customer phase connectivity: https://arxiv.org/abs/2206.08436

## License

This code is provided under a BSD license.

## Notes

- The intention of this package is not to provide the fastest SE algorithms, but a framework to facilitate the distribution SE design process. If faster solution times are crucial, a customized algorithm can be developed afterwards, once the optimal design is chosen.
- Accurate load and transformer models are available on PowerModelsDistribution and can be easily included in this package for state estimation purposes, e.g., to perform a multi-level MV/LV state estimation. Extending the package to include these models in a more automatic and intuitive manner is scheduled for future releases.


## Transformer tap estimation

This branch extends PowerModelsDistributionStateEstimation.jl (PMDSE) with joint
estimation of MV/LV transformer tap ratios and the distribution network state.
The method is described in *Scalable Transformer Tap Estimation for Realistic
MV/LV Distribution Networks* by S. Stieners, M. Numair, and M. Vanin.

### Formulations

The method uses optimization variable augmentation (OVA) to estimate transformer
tap ratios alongside bus voltages. The experiments use a relaxed weighted least
absolute value (rWLAV) objective and the unbalanced four-wire `IVRENPowerModel`
from PowerModelsDistribution.jl.

- **Continuous OVA** estimates tap ratios as continuous variables within their
  bounds using Ipopt. The returned ratios can be rounded to the nearest admissible
  tap positions in post-processing.
- **Discrete OVA** uses integer tap indices to constrain the ratios to equally
  spaced admissible positions. The resulting mixed-integer nonlinear problem is
  solved with Juniper using Ipopt as its nonlinear solver.
- **Warm-started discrete OVA** first solves the continuous problem and rounds
  its tap estimates to admissible positions. The experiment code writes those
  ratios to `tm_set` as initial values for the discrete solve.

### Usage

Prepare a PowerModelsDistribution mathematical network dictionary with
measurements and state-estimation settings. Configure `tm_fix` to identify the
taps to estimate, and provide their bounds in `tm_lb` and `tm_ub`. For discrete
estimation, also provide the tap spacing in `tm_step`.

```julia
import PowerModelsDistribution as PMD
import PowerModelsDistributionStateEstimation as PMDSE
using Ipopt, Juniper
using JuMP: optimizer_with_attributes

# `data` is the prepared mathematical network dictionary.
nlp_optimizer = optimizer_with_attributes(Ipopt.Optimizer)
minlp_optimizer = optimizer_with_attributes(
    Juniper.Optimizer,
    "nl_solver" => nlp_optimizer,
)

continuous = PMDSE.solve_mc_se_oltc(
    deepcopy(data), PMD.IVRENPowerModel, nlp_optimizer,
)

discrete = PMDSE.solve_mc_se_oltc_minlp(
    deepcopy(data), PMD.IVRENPowerModel, minlp_optimizer,
)
```

Check `result["termination_status"]` and `result["primal_status"]` before using
the solution. For a result with a feasible solution, read the estimated tap
ratios from `result["solution"]["transformer"][transformer_id]["tap"]` and the
bus voltage solution from `result["solution"]["bus"][bus_id]`. The identifiers
are the keys of the mathematical network dictionary.

### Model assumptions

The case studies use one tap setting per three-phase transformer, shared across
phases. They model off-load taps with a fixed physical setting over the study
period and assume that transformer series impedance is independent of tap
position. The admissible ratios used in the case studies are `0.95`, `0.975`,
`1.00`, `1.025`, and `1.05`.

### Experiments and citation

See [the experiment README](implementation/README.md) for network data, case
studies, brute-force and greedy baselines, and reproduction instructions.

If you use this implementation, cite S. Stieners, M. Numair, and M. Vanin,
*Scalable Transformer Tap Estimation for Realistic MV/LV Distribution Networks*.
