# Constraining the Neutron Star Equation of State with Multi-Messenger Data

<p align="center">
  <b>Computational Astrophysics | Neutron Star Physics | Bayesian Inference | Gravitational Waves</b>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/Python-3.x-blue?logo=python" />
  <img src="https://img.shields.io/badge/NumPy-Numerical%20Computing-013243?logo=numpy" />
  <img src="https://img.shields.io/badge/Matplotlib-Scientific%20Visualization-orange?logo=plotly" />
  <img src="https://img.shields.io/badge/Status-Completed-success" />
</p>

## Overview

Neutron stars are among the densest objects in the Universe. Their internal structure is governed by matter at extreme densities, where nuclear interactions and the properties of strongly interacting matter determine the relationship between pressure and energy density.

The **equation of state (EoS)** of neutron-star matter remains an important open problem in nuclear astrophysics.

This project develops a computational framework to constrain neutron-star equations of state using observational information from multiple astrophysical messengers, combining pulsar mass–radius measurements with gravitational-wave tidal-deformability constraints.

A family of piecewise-polytropic equations of state is generated and tested against relativistic stellar-structure calculations. Bayesian-inspired likelihood weighting is then used to identify models compatible with the adopted observational constraints.

The resulting analysis reconstructs neutron-star mass–radius relationships and estimates the radius, maximum mass, and tidal deformability of neutron stars.

## Scientific Objectives

- Construct physically parameterized neutron-star equations of state using piecewise-polytropic representations.
- Solve relativistic stellar-structure equations to calculate neutron-star mass and radius.
- Compute tidal deformability across sequences of neutron-star configurations.
- Incorporate pulsar mass–radius measurements and gravitational-wave tidal constraints.
- Apply likelihood weighting to constrain the equation-of-state parameter space.
- Estimate posterior distributions for important neutron-star properties.
- Investigate the relationship between dense nuclear matter and observable astrophysical quantities.

## Physical Framework

### 1. Piecewise-Polytropic Equation of State

The equation of state is represented using multiple polytropic segments:

\[
P(\rho)=K_i\rho^{\Gamma_i}
\]

where:

- \(P\) is pressure.
- \(\rho\) is rest-mass density.
- \(K_i\) is the polytropic coefficient.
- \(\Gamma_i\) is the adiabatic index.

Different polytropic segments describe the crust and high-density core of the neutron star.

The coefficients are constructed to maintain continuity across the density transitions.

### 2. Relativistic Stellar Structure

Neutron-star configurations are calculated by integrating the Tolman–Oppenheimer–Volkoff (TOV) equations:

\[
\frac{dm}{dr}=4\pi r^2\epsilon
\]

\[
\frac{dP}{dr}=
-\frac{(\epsilon+P)(m+4\pi r^3P)}
{r(r-2m)}
\]

where:

- \(m(r)\) is enclosed gravitational mass.
- \(r\) is radial coordinate.
- \(\epsilon\) is energy density.
- \(P\) is pressure.

The resulting stellar sequences provide mass–radius relationships for different EoS parameter combinations.

### 3. Tidal Deformability

Neutron stars deform under external gravitational fields, particularly during binary inspiral.

The dimensionless tidal deformability is:

\[
\Lambda=\frac{2}{3}k_2
\left(\frac{R}{M}\right)^5
\]

where:

- \(k_2\) is the quadrupolar tidal Love number.
- \(R\) is stellar radius.
- \(M\) is gravitational mass.

The tidal response provides information about the internal structure and compactness of neutron stars.

### 4. Multi-Messenger Observational Constraints

The framework incorporates observational constraints from:

**Pulsar observations**
- PSR J0030+0451
- PSR J0740+6620
- PSR J0437−4715

Their adopted mass and radius constraints contribute to the likelihood calculation.

**Gravitational-wave observations**
- GW170817-inspired binary tidal-deformability constraint.
- Effective tidal deformability calculated from the component stars.

The combined likelihood provides observational weighting for the candidate equations of state.

## Computational Methodology

The computational pipeline consists of the following stages:

1. Define a piecewise-polytropic equation of state.
2. Construct crust–core transitions and thermodynamically consistent coefficients.
3. Calculate energy density, pressure, and sound speed.
4. Generate neutron-star configurations across central-density values.
5. Numerically integrate the relativistic stellar-structure and tidal perturbation equations.
6. Reject physically inadmissible or unstable configurations.
7. Evaluate observational likelihoods using pulsar and gravitational-wave constraints.
8. Generate and weight candidate EoS models.
9. Calculate weighted parameter distributions and credible intervals.
10. Visualize the resulting mass–radius constraints and radius distributions.

## Computational Results

The completed simulation produced the following representative constraints:

| Parameter | Estimated value | 90% interval |
|---|---:|---:|
| Radius of a 1.4 solar-mass neutron star | 11.89 km | 11.19–12.82 km |
| Maximum neutron-star mass | 2.30 M☉ | 2.10–2.49 M☉ |
| Tidal deformability at 1.4 M☉ | 373.04 | 272.04–556.81 |

**Sampling statistics**

- Initial EoS samples: 3,000
- Accepted EoS models: 761
- Effective sample size: 143

These values are outputs of the implemented simulation under its adopted parameter ranges and approximate observational likelihoods. They are not claimed as new observational measurements.

## Results and Visualizations

### 1. Neutron-Star Mass–Radius Constraints

The first panel illustrates the family of neutron-star mass–radius curves generated from the candidate equations of state.

The observational constraints from three pulsars are overlaid to show how their measured properties restrict the allowed stellar configurations.

![Neutron Star Mass Radius Constraints](Screenshot%202026-12-23%20160059.png)

### 2. Radius Prior and Posterior Distributions

The second panel compares the prior and likelihood-weighted distributions of the radius of a 1.4 solar-mass neutron star.

The resulting distribution illustrates how observational constraints modify the initial parameter distribution.

## Technologies and Tools

- **Python** – Computational implementation.
- **NumPy** – Numerical operations, parameter sampling, and array calculations.
- **Matplotlib** – Scientific plotting and visualization.
- **Numerical integration** – Relativistic stellar-structure calculations.
- **Statistical inference** – Likelihood evaluation and weighted parameter estimation.

## Repository Structure

```text
Constraining-the-Neutron-Star-Equation-of-State-with-Multi-Messenger-Data/
│
├── main.py
│
├── Screenshot 2026-12-23 160059.png
│
└── README.md
```

## Installation and Execution

Clone the repository:

```bash
git clone https://github.com/srikth/Constraining-the-Neutron-Star-Equation-of-State-with-Multi-Messenger-Data.git
```

Navigate to the project directory:

```bash
cd Constraining-the-Neutron-Star-Equation-of-State-with-Multi-Messenger-Data
```

Install the dependencies:

```bash
pip install numpy matplotlib
```

Run the simulation:

```bash
python main.py
```

The program calculates the neutron-star equation-of-state constraints, prints the weighted parameter estimates, and generates the visualization:

```text
neutron_star_eos.png
```

## Scientific Significance

Constraining the neutron-star equation of state connects observations of compact astrophysical objects with the fundamental physics of matter at extreme densities.

The project demonstrates how relativistic stellar structure, tidal perturbation theory, numerical modelling, and observational likelihoods can be combined in a computational astrophysics workflow.

Potential applications of this framework include:

- Neutron-star interior modelling.
- Dense nuclear matter investigations.
- Gravitational-wave astrophysics.
- Compact-object population studies.
- Relativistic astrophysical simulations.
- Multi-messenger constraints on fundamental physics.

## Limitations and Scope

The current implementation uses a simplified observational likelihood framework and approximate published pulsar and gravitational-wave constraints.

In particular:

- The gravitational-wave constraint is represented using an approximate effective tidal-deformability likelihood rather than a full event-level gravitational-wave posterior.
- Observational measurements are represented using simplified probability distributions.
- The effective sample size is smaller than the number of accepted EoS models because the likelihood weights are not uniform.
- The results depend on the adopted parameter ranges, equation-of-state parameterization, and observational assumptions.

Consequently, the numerical constraints should be interpreted as results of this computational experiment rather than a definitive measurement of the neutron-star equation of state.

## Conclusion

This project implements a numerical framework for investigating neutron-star matter through relativistic stellar modelling and multi-messenger observational constraints.

By generating candidate equations of state, calculating mass–radius sequences and tidal deformabilities, and applying observational likelihood weighting, the simulation demonstrates a computational approach to constraining the properties of ultra-dense matter.

The work brings together general relativity, nuclear astrophysics, gravitational-wave physics, numerical computation, and statistical inference.

---

**Author:** Srikanth Shanmugam

**Research Interests:** Computational Astrophysics | Neutron Star Physics | General Relativity | Gravitational Waves | Multi-Messenger Astronomy

**GitHub:** https://github.com/srikth

**Profile:** https://srikth.github.io/
