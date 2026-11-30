# Scalable Transformer Tap Estimation for Realistic MV/LV Distribution Networks

Experiment code accompanying *Scalable Transformer Tap Estimation for Realistic MV/LV Distribution Networks* by S. Stieners, M. Numair, and M. Vanin.

The experiments use a development checkout of [PowerModelsDistributionStateEstimation.jl](https://github.com/Electa-Git/PowerModelsDistributionStateEstimation.jl) for continuous and discrete transformer tap estimation. The shared experiment code sets up the warm start for the discrete solver. The case study scripts implement the brute-force and greedy search benchmarks.

## Repository layout

| Path | Contents |
| --- | --- |
| `Transfomer Tap Position/casestudies/` | Experiment drivers that generate raw results |
| `Transfomer Tap Position/lib/` | Shared code for network setup, topology and equivalents, measurement generation, state estimation and plotting |
| `Transfomer Tap Position/scripts/` | Result-processing scripts and the standalone `Main.jl` script for experimenting |
| `dss_masters/`, `LV/`, `MV/` | OpenDSS master files and the included LV and MV network models |

## Julia environment

The checked-in manifest was generated with Julia **1.12.1**. The experiments use Ipopt for continuous optimization and Juniper for mixed-integer nonlinear optimization. See [Project.toml](Project.toml) for the Julia dependencies.

[Manifest.toml](Manifest.toml) points to local development checkouts of `Pliers`, `PowerModelsDistribution` and `PowerModelsDistributionStateEstimation`. To set up a fresh clone, obtain the corresponding experiment revisions and point the project to those checkouts. The manifest entries do not record the three commit hashes. Once the environment points to the correct checkouts, run this command from the repository root.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## Data

The repository includes the OpenDSS network inputs under `dss_masters/`, `LV/` and `MV/`. The network is based on Geth, Heidari, Clark, Lucas and Nimalsiri (2025), *Realistic Australian Medium Voltage Feeder with Associated Low Voltage Feeders*, v1, CSIRO Data Collection. The source dataset is distributed under CC BY-NC-SA 4.0. [Dataset DOI](https://doi.org/10.25919/GHNZ-BK28)

Case study 4 also requires `Transfomer Tap Position/Casestudy4/profiles/day_profiles/profile_319_day.csv`. Supply that profile at the expected path before running the case study. The checked-in network files do not include this profile.

## Reproducing the results

Run Julia from the **repository root**. Run the experiment drivers first, then the corresponding processing scripts. The processing scripts read the CSV results and write tables or plots under `Transfomer Tap Position/ProcessedResults/`. The case study 1 processor replaces this entire output directory. Run it before the other processors to keep their outputs.

| Case study | Driver under `casestudies/` | Processor under `scripts/` | Output |
| --- | --- | --- | --- |
| 1 | `CaseStudy1-Testcase1.jl` through `CaseStudy1-Testcase4.jl` | `process__casestudy_1.jl` | Tap estimation accuracy table |
| 2 | `Casestudy2.jl` | `process__casestudy_2.jl` | Method comparison summary |
| 2.2 | `Casestudy2_2.jl` | `process__casestudy_2_2.jl` | Benchmark comparison across network sizes |
| 3 | `Casestudy3.jl`, plus results from case study 1, testcase 1 | `process__casestudy_3.jl` | Voltage-magnitude MAPE with and without tap estimation |
| 4 | `Casestudy4.jl` | `process__casestudy_4.jl` | Voltage profiles and voltage-limit violation detection plots |

Generate the raw results for case study 1 with these commands.

```sh
julia --project=. "Transfomer Tap Position/casestudies/CaseStudy1-Testcase1.jl"
julia --project=. "Transfomer Tap Position/casestudies/CaseStudy1-Testcase2.jl"
julia --project=. "Transfomer Tap Position/casestudies/CaseStudy1-Testcase3.jl"
julia --project=. "Transfomer Tap Position/casestudies/CaseStudy1-Testcase4.jl"
```

The case study 1 processor also requires `all_sigmas` CSVs with `complete_repaired` in the filenames for testcases 1 and 2. Case study 3 uses the same repaired testcase 1 input. The repair workflow and those inputs are absent from the checked-in files. Once the repaired CSVs are available under `Casestudy1/Testcase1/` and `Casestudy1/Testcase2/` inside `Transfomer Tap Position/`, run the processor.

```sh
julia --project=. "Transfomer Tap Position/scripts/process__casestudy_1.jl"
```

For the full case study 2 and 2.2 comparisons, enable `RUN_CONTINUOUS_SVA`, `RUN_BRUTE_FORCE` and `RUN_GREEDY` in the corresponding drivers. Both Juniper variants are enabled by default. For the case study 3 comparison, enable `RUN_SE_WITHOUT_TAP_EST` in `Casestudy3.jl` to generate the results without tap estimation.

Case study 1 uses 50 runs per testcase and measurement-noise level. Case studies 2 and 2.2 use run ranges `1:50` and `1:10`, respectively. In these experiments, the run number is used as a seed. Case study 4 seeds its measurement noise with `10_000 + timestep`.

## Citation

If you use this experiment code, cite S. Stieners, M. Numair, and M. Vanin, *Scalable Transformer Tap Estimation for Realistic MV/LV Distribution Networks*. Cite the [CSIRO dataset](https://doi.org/10.25919/GHNZ-BK28) when using the network data.

## License

The upstream Julia package is licensed under BSD-3-Clause. This experiment repository currently has no separate license file. See the Data section for the network dataset license. [Upstream license](https://github.com/Electa-Git/PowerModelsDistributionStateEstimation.jl/blob/master/LICENSE)