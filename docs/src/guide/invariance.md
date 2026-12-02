# Invariance

Analise the Positive Invariance property in polyhedral sets is the main goal of this pkg, so we have some optimization-based functions to help us in this subject.

## Verifying invariance

To verify if a polyhedral set is PI, we have

```@docs
is_pinvariant
```

This function runs a convex optimization problem with [JuMP](https://jump.dev/) using [NEOServer](https://neos-server.org/neos/) solver. So if you want it is possible to check the logs and a detailed using the job identification and password.

```
julia> ip = is_pinvariant(sys, X, U=U)
Job 25160423 dispatched
password: SOXGKqYM
```

With the flag `return_model` you can also get a JuMP Model to check the constraints, variables, try other solvers and use the JuMP functionalities.

```
julia> model = is_pinvariant(sys, X, U=U, return_model=true)
A JuMP Model
├ solver: AmplNLWriter
├ objective_sense: MIN_SENSE
│ └ objective_function_type: VariableRef
├ num_variables: 27
├ num_constraints: 54
│ ├ Vector{AffExpr} in MOI.Zeros: 2
│ ├ Vector{AffExpr} in MOI.Nonpositives: 2
│ ├ VariableRef in MOI.GreaterThan{Float64}: 25
│ └ VariableRef in MOI.LessThan{Float64}: 25
└ Names registered in the model
  └ :G, :H, :M, :contractiave_pi0, :contractiave_pi1, :lambda, :u_included0, :u_included1
```

## Finding invariant polyhedra

If you don't have a polyhedral set to test, or even if you know that one polyhedral set ``\Omega_1`` is not PI and want to find ``\Omega_2`` ensuring that ``\Omega_2 \subset \Omega_1``, [`LyapunovStability.pinvariant`](@ref) provides that.

```
ip_new = pinvariant_poly(system, X, U=U)

```

![pi polyhedron inside X](pinvariant_poly.svg)

Is important to mention that this function runs a bilinear optimization problem with constraints that can be very hard to find a solution.

One way to handle that is to use a multi start approach. This is a solver option and you can pass a `ms_seed` as a kwarg to reproducibility.

Other option is to set a initial solution for the solver with `F_init` kwarg and it tries to improve your initial solution.
