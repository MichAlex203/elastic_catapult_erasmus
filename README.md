# Nonlinear Analysis of an Elastic Catapult – Elastica Theory

**Erasmus+ Project – BIP Sorbonne**

A Python-based numerical investigation of the nonlinear equilibrium and deformation behavior of an elastic catapult, using the classical Elastica theory, Newton–Raphson iterations and Arc-Length Continuation methods.

---

## 1. Project Overview

This project investigates the mechanical behavior of an elastic catapult through the nonlinear analysis of a slender elastic structure undergoing large rotations and deformations.

The mathematical model is based on the nonlinear Elastica theory, which describes the equilibrium configurations of an elastic rod subjected to loading and geometrical constraints.

Unlike conventional small-deflection beam theory, the formulation accounts for geometrical nonlinearities and allows the investigation of multiple equilibrium configurations, including unstable branches and snap-through phenomena.

The main objectives are:

- Numerical solution of the nonlinear Elastica differential equation.
- Calculation of the deformed configuration of the elastic structure.
- Investigation of the relationship between the applied inclination angle and the bending moment.
- Comparison of Newton–Raphson and Arc-Length Continuation methods.
- Identification of snapping phenomena during loading and unloading.
- Visualization of the evolution of the equilibrium configurations.

## 2. Theoretical Background

### Elastica Theory

The analysis is based on the nonlinear equilibrium equation of an elastic rod.

The governing dimensionless differential equation is:

$$
\frac{d^2\theta}{ds^2} - \lambda^2\sin(\theta+\alpha)=0
$$

where:

- $$\theta$$ is the local rotation angle of the elastic rod.
- $$s$$ is the dimensionless arc-length coordinate.
- $$\alpha$$ is the prescribed inclination angle at the clamp.
- $$\lambda^2$$ is the dimensionless loading parameter.

The dimensionless loading parameter is defined as:

$$
\lambda^2=\frac{PL^2}{B}
$$

where:

- $$P$$ is the applied loading parameter.
- $$L$$ is the characteristic rod length.
- $$B=EI$$ is the flexural rigidity.

The model considers large rotations and geometrically nonlinear behavior.

### Boundary Conditions

The differential equation is solved subject to the following boundary conditions:

At the clamped end:

$$
\theta(0)=0
$$

At the free end:

$$
\frac{d\theta}{ds}(1)=0
$$

The free-end condition represents zero bending moment at the tip.

### Deformed Geometry

Once the rotation field is calculated, the deformed configuration is reconstructed by integrating the tangent direction along the rod:

$$
\frac{dX}{ds}=\sin(\theta+\alpha)
$$

$$
\frac{dY}{ds}=-\cos(\theta+\alpha)
$$

This allows the calculation and visualization of the complete deformed shape.

## 3. Repository Structure

```text
elastic_catapult_erasmus/
│
├── ArcLengthSolver.py
├── NR_Solver.py
├── newMain.py
├── newPostProcessor.py
│
└── README.md
```

### Main Python Modules

| File | Description |
|---|---|
| `newMain.py` | Main execution script coordinating the numerical analyses, continuation procedures, snapping detection and visualizations. |
| `NR_Solver.py` | Implements the Newton–Raphson method for solving the discretized nonlinear Elastica equation. |
| `ArcLengthSolver.py` | Implements the predictor-corrector Arc-Length Continuation algorithm for tracking the nonlinear equilibrium path. |
| `newPostProcessor.py` | Reconstructs deformed configurations and generates moment-rotation and continuation diagrams. |

## 4. Numerical Implementation

The governing nonlinear differential equation is discretized using a finite difference scheme.

The second derivative is approximated using the central difference formula:

$$
\theta''_i \approx
\frac{\theta_{i+1}-2\theta_i+\theta_{i-1}}{h^2}
$$

where $$h$$ is the discretization step.

The resulting nonlinear algebraic system is solved using iterative numerical techniques.

### Newton–Raphson Method

The Newton–Raphson method is used to calculate equilibrium configurations for prescribed values of the inclination angle.

At each iteration, the residual vector and Jacobian matrix are evaluated.

The correction is obtained from:

$$
\mathbf{J}\Delta\boldsymbol{\theta} = -\mathbf{R}
$$

The solution is updated until the residual satisfies the prescribed convergence tolerance.

A continuation strategy is also employed by using the previously converged solution as the initial guess for the next loading step.

### Arc-Length Continuation Method

The Arc-Length method is implemented to follow the equilibrium path even when conventional load-controlled Newton–Raphson iterations encounter convergence difficulties.

The algorithm consists of:

1. **Predictor Step:** Estimate the next equilibrium point using the previous tangent direction.
2. **Corrector Step:** Apply Newton-type corrections while satisfying the arc-length constraint.
3. **Tangent Update:** Calculate the new tangent direction along the equilibrium path.
4. **Path Tracking:** Continue following the nonlinear equilibrium branch.

This approach is particularly useful for investigating limit points and nonlinear snapping behavior.

## 5. Simulation Parameters

The main numerical parameters are defined in `newMain.py`.

| Parameter | Symbol | Value |
|---|---|---:|
| Number of discretization nodes | $$N$$ | 100 |
| Discretization step | $$h$$ | $$1/(N-1)$$ |
| Dimensionless loading parameter | $$\lambda^2$$ | $$\pi^2$$ |
| Number of continuation sweep steps | — | 300 |
| Arc-Length step size | $$ds$$ | 0.1 |
| Maximum Arc-Length iterations | — | 5000 |
| Newton–Raphson tolerance | — | $$10^{-8}$$ |
| Arc-Length tolerance | — | $$10^{-6}$$ |

The inclination angle is investigated over the interval:

$$
\alpha\in[0,2\pi]
$$

Both increasing and decreasing inclination-angle sweeps are considered.

## 6. Nonlinear Equilibrium and Snapping Analysis

One of the main objectives of the project is to investigate the nonlinear equilibrium behavior of the elastic catapult.

### Forward Loading

The inclination angle is progressively increased from zero to $$2\pi$$.

At each step, the Newton–Raphson method calculates the corresponding equilibrium configuration.

The bending moment at the clamped end is evaluated from the derivative of the rotation field:

$$
M_0=-\theta'(0)
$$

using a second-order forward finite difference approximation.

### Backward Unloading

A second analysis is performed by progressively decreasing the inclination angle from $$2\pi$$ to zero.

The forward and backward equilibrium paths are compared to investigate possible differences in the structural response.

### Snap-Through Detection

Snapping is identified by examining sudden changes in the calculated clamped-end bending moment between consecutive equilibrium solutions.

The maximum absolute moment variation is used to estimate the snapping location:

$$
\Delta M_i=
|M_{0,i+1}-M_{0,i}|
$$

The corresponding inclination angle provides an estimate of the snapping point.

This procedure is performed independently for forward loading and backward unloading.

## 7. Results and Postprocessing

The `newPostProcessor.py` module generates the graphical representations required to interpret the nonlinear response.

### Deformed Configurations

The evolution of the elastic rod's geometry is visualized for different values of the inclination angle.

The plots illustrate:

- Initial and deformed configurations.
- Changes in the overall rod orientation.
- Evolution of the elastic shape during rotation.
- The relationship between the applied inclination and the resulting deformation.

### Moment–Rotation Diagram

The clamped-end bending moment is plotted against the prescribed inclination angle.

The diagram includes:

- Forward Newton–Raphson equilibrium path.
- Backward Newton–Raphson equilibrium path.
- Estimated forward snapping point.
- Estimated backward snapping point.

### Newton–Raphson vs Arc-Length Comparison

A combined diagram compares the equilibrium paths obtained using the two numerical methods.

This comparison highlights the capabilities of Arc-Length Continuation in tracking nonlinear equilibrium branches.

### Arc-Length Equilibrium Path

The Arc-Length solution is also presented separately, with dashed lines used to distinguish the identified unstable regions.

These visualizations help interpret the nonlinear structural response and the possible presence of multiple equilibrium configurations.

## 8. Installation and Requirements

The project is implemented in Python.
Install the required libraries using:

```bash
pip install numpy matplotlib
```

Run the main script:

```bash
python newMain.py
```

The script performs the following operations:

1. Arc-Length Continuation analysis.
2. Reconstruction of deformed configurations for different inclination angles.
3. Forward Newton–Raphson sweep.
4. Backward Newton–Raphson sweep.
5. Detection of forward and backward snapping points.
6. Generation of moment-rotation diagrams.
7. Comparison between Newton–Raphson and Arc-Length equilibrium paths.

## 9. Conclusions and Engineering Significance

This project demonstrates the importance of nonlinear numerical methods in the analysis of elastic structures undergoing large deformations.

The comparison between Newton–Raphson and Arc-Length Continuation highlights the limitations of conventional load-controlled solution procedures when nonlinear equilibrium paths contain limit points or complex branches.

The investigation of forward and backward loading paths provides insight into the snapping behavior of elastic structures and the possibility of different equilibrium configurations under different loading histories.

The numerical framework provides a foundation for understanding the mechanical principles behind elastic catapult systems and other structures exhibiting geometrical nonlinearities and snap-through behavior.

## 10. Project Information

**Program:** Erasmus+  
**Project:** Elastic Catapult – Nonlinear Structural Analysis  
**Academic Institution:** BIP Sorbonne  
**Programming Language:** Python  
**Numerical Methods:** Finite Differences, Newton–Raphson and Arc-Length Continuation

---

*This project was developed as part of an Erasmus+ academic project, investigating the nonlinear mechanical behavior of an elastic catapult.*
