# LyapunovStability.jl

Lyapunov stability analysis for dynamical systems in Julia.

`LyapunovStability.jl` provides tools for stability verification and
invariance-based analysis of polyhedral sets.

Positive Invariance (PI) is a property of a set whose trajectory, once inside that set, remains in it. It is particulary usefull when dealing with constraints in a control problem.

We can represent the constraints as a set of linear inequalities that can define bounds on the variables.

Such inequalities in the state space define a convex polyhedron on ``\mathbb{R}^n`` writed as:

``\Omega = \{x \in \mathbb{R}^n : Fx \leq w\}, \quad
F \in \mathbb{R}^{f \times n}, \quad w \in \mathbb{R}^f.
``

We can see a example of an polyhedral PI-set below:

![polyhedral PI-set in state space](trajectory.gif)

## Installation

Install the package directly from GitHub:

```bash
git clone https://github.com/Nicholas-Wallace/LyapunovStability.jl
```

After clone the repository you can add this package to any julia project by running

```julia
julia> ]
pkg> dev path/to/LyapunovStability.jl 
```

The package will also be available from the General registry once registered.

## Guide
```@content
Pages["guide/invariance.md"]
```
## Quick start

### 1. Define the system

Load the package and define the discrete-time LTI system in state-space form.

```julia
using LyapunovStability

A = [1.0 1.0; 0.0 1.0]
B = [2.0; 1.0;;]
C = [1.0 0.0]

system = SLIT(A, B, C, SSF)
```

### 2. Define the constraints

Specify the state constraints in `X` and the input constraints in `U`.

```julia
X = [0.8 0.0; 0.0 1.0; -1.0 0.0; 0.0 -1.0]
U = [1.2; -1.5;;]
```

### 3. Check invariance

Verify whether `X` is positively invariant and store the result in `ip`.

```julia
ip = is_pinvariant(system, X; U=U)
```

### 4. Plot the result

Plot the invariant polyhedron returned by `is_pinvariant`.

```julia
plot_poly(ip)
```

The rows of `X` and `U` define the state and input constraints, respectively.
`is_pinvariant` uses the NEOS server, so this example requires an internet
connection.

## Index

```@index
```
