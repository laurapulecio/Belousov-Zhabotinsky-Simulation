# Belousov–Zhabotinsky and Turing reaction–diffusion systems

A reproducible computational study of oscillatory chemical kinetics, finite-amplitude excitation and diffusion-driven pattern formation. Recovered from Laura Pulecio's 2023 academic project and extended in 2026. The [original code](archive/2023/) remains unchanged. The original group report was coauthored; Laura developed the supplied code and contributed most of the text. Neither the report nor third-party PDF is redistributed. The three-field model is a new reconstruction from the report.

## Findings

| Experiment | Result |
| --- | --- |
| Historical cubic model | Homogeneous equilibrium stable; finite-wavenumber modes grow, leading to spatial patterns. |
| Historical reduced Oregonator | Positive equilibrium stable; equal diffusivities cannot produce a classical Turing instability. |
| Reconstructed full Oregonator | Historical fast-scale parameter is twice the activator scale, not asymptotically small. |
| Extended Oregonator ODE | Modified parameters yield persistent numerical oscillations; local stability crossings located numerically. |
| Extended Oregonator PDE | A localized finite-amplitude perturbation propagates as an excitation pulse for new parameters. |

![Turing pattern evolution](results/turing_perturbation.png)

![Oregonator pulse](results/wave.png)

See [quantitative results and limitations](docs/results.md).

## Reproduce

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m rdmodel.experiment --output outputs
python -m rdmodel.validation --output outputs/validation
python -m rdmodel.waves --output outputs/wave
```

For direct dependency versions used locally, see [requirements-tested.txt](requirements-tested.txt).

## Repository

- rdmodel/models.py: two PDE models and analytical Jacobians.
- rdmodel/solver.py: vectorized conservative diffusion and explicit Euler solver.
- rdmodel/stability.py: continuous dispersion and discrete no-flux eigenmodes.
- rdmodel/kinetics.py: reconstructed three-field and reduced ODEs with stiff integration.
- rdmodel/experiment.py, validation.py, waves.py: repeatable experiments.
- tests/: 12 local unit and numerical checks.
- results/: numerical summaries and selected figures.
- [Mathematical model and discretization](docs/numerical-method.md), [kinetic derivation](docs/kinetics.md), [reproduction instructions](docs/reproduce.md), [study guide in Spanish](docs/guia-estudio.md).

## References

- A. M. Turing (1952), *The Chemical Basis of Morphogenesis*, Phil. Trans. R. Soc. B 237, 37–72. [DOI](https://doi.org/10.1098/rstb.1952.0012).
- R. J. Field and R. M. Noyes (1974), *Oscillations in chemical systems. IV. Limit cycle behavior in a model of a real chemical reaction*, J. Chem. Phys. 60, 1877–1884. [DOI](https://doi.org/10.1063/1.1681288).
- J. J. Tyson and P. C. Fife (1980), *Target patterns in a realistic model of the Belousov–Zhabotinskii reaction*, J. Chem. Phys. 73, 2224–2237. [DOI](https://doi.org/10.1063/1.440418).
- J. P. Keener and J. J. Tyson (1986), *Spiral waves in the Belousov-Zhabotinskii reaction*, Physica D 21, 307–324. [DOI](https://doi.org/10.1016/0167-2789(86)90007-2).

**License:** [MIT](LICENSE), for repository software and associated documentation. See [authorship and provenance](AUTHORS.md). The 2023 report and third-party references are not redistributed. The 2026 extension was developed with AI assistance. Cite this project using [CITATION.cff](CITATION.cff).

### Reproduction and scope

The checked-in [automated workflow](.github/workflows/ci.yml) runs all tests and experiments and verifies the numerical CSV outputs with floating-point tolerances. A green remote workflow is separate from the recorded local validation. The software is not an experimentally calibrated chemical model or a peer-reviewed publication.
