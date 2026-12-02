
"""
    is_pinvariant(system::SLIT, X; <keyword arguments>) -> InvariantPolyhedron
    is_pinvariant(system::SystemDelayed, X; <keyword arguments>) -> InvariantPolyhedron
    is_pinvariant(system::LTIDisturbanceDelayedInput, X, D; <keyword arguments>) -> InvariantPolyhedron

Check whether the polyhedron `X` is positively invariant for `system`, a
concrete subtype of `System`. Accepted types are `SLIT`, `SystemDelayed`, and
`LTIDisturbanceDelayedInput`; `LTIDisturbance` is not supported.

The dynamics depend on `system`:
- `SLIT`: `x[k+1] = system.A*x[k] + system.B*u[k]`
- `SystemDelayed`: `x[k+1] = system.A*x[k] + system.Ad*u[k-system.d]`
- `LTIDisturbanceDelayedInput`: `x[k+1] = system.A*x[k] + system.B*u[k-system.d] + system.E*w[k]`

The feedback is read from `system.feedback`:
- `SOF`: `u[k] = G*system.C*x[k]`
- `SSF`: `u[k] = G*x[k]`
- `OL`: not supported.

`X`, `U`, and `D` define polyhedra with unit right-hand sides: `X*x <= 1`,
`U*u <= 1`, and `D*w <= 1`. The problem is solved with Knitro via NEOS, and
the computed gain is written to `system.G`.

# Arguments
- `system::System`: system to analyze; a concrete subtype of `System` (`SLIT`,
  `SystemDelayed`, or `LTIDisturbanceDelayedInput`).
- `X::Matrix`: state constraint polyhedron, interpreted as `X*x <= 1`.
- `D::Matrix`: disturbance polyhedron, interpreted as `D*w <= 1`; required
  only for `LTIDisturbanceDelayedInput`.

# Keyword arguments
- `U=nothing`: input constraint matrix; input constraints are omitted when
  `nothing`.
- `time=10`: Knitro time limit in minutes.
- `ms_seed=0`: Knitro multistart seed.
- `return_model=false`: return the `JuMP.Model` before optimization instead of
  solving.

# Returns
`InvariantPolyhedron` if `X` is invariant; otherwise an error is thrown. With
`return_model=true`, returns the `JuMP.Model`.
"""
function is_pinvariant end

function is_pinvariant(system::SLIT, X::Matrix;
                       U::Union{Matrix,Nothing}=nothing,
                       time::Real=10,
                       ms_seed::Int=0,
                       return_model::Bool=false)

  model = Model() do
    return NEOSServer.Optimizer(; email="wallace.lopes.162@ufrn.edu.br", solver="Knitro")
  end

  _set_knitro_options!(model; time=time, ms_seed=ms_seed)

  system.feedback == OL && error("realimentação OL não possui ganho a otimizar")

  @variable(model, 0 <= lambda <= 1)

  invariance_constraints!(model, system, X; find=false)

  if U !== nothing
    input_constraints!(model, system, U, size(system.A, 1); find=false, X=X)
  end

  @objective(model, Min, lambda)

  return_model && return model

  optimize!(model)
  @show termination_status(model)

  termination_status(model) == MathOptInterface.LOCALLY_SOLVED ||
    error("Poliedro não é invariante")

  system.G = value.(model[:G])

  return InvariantPolyhedron(X, ones(size(X, 1)), value(lambda), system)
end


function is_pinvariant(system::SystemDelayed, X::Matrix;
                       U::Union{Matrix,Nothing}=nothing,
                       time::Real=10,
                       ms_seed::Int=0,
                       return_model::Bool=false)

  model = Model() do
    return NEOSServer.Optimizer(; email="wallace.lopes.162@ufrn.edu.br", solver="Knitro")
  end

  _set_knitro_options!(model; time=time, ms_seed=ms_seed)

  system.feedback == OL && error("realimentação OL não possui ganho a otimizar")

  @variable(model, 0 <= lambda <= 1)

  invariance_constraints!(model, system, X; find=false)

  if U !== nothing
    input_constraints!(model, system, U, size(system.A, 1); find=false, X=X)
  end

  @objective(model, Min, lambda)

  return_model && return model

  optimize!(model)
  @show termination_status(model)

  termination_status(model) == MathOptInterface.LOCALLY_SOLVED ||
    error("Poliedro não é invariante")

  system.G = value.(model[:G])

  return InvariantPolyhedron(X, ones(size(X, 1)), value(lambda), system)
end


function is_pinvariant(system::LTIDisturbanceDelayedInput, X::Matrix, D::Matrix;
                       U::Union{Matrix,Nothing}=nothing,
                       time::Real=10,
                       ms_seed::Int=0,
                       return_model::Bool=false)

  model = Model() do
    return NEOSServer.Optimizer(; email="wallace.lopes.162@ufrn.edu.br", solver="Knitro")
  end

  _set_knitro_options!(model; time=time, ms_seed=ms_seed)

  system.feedback == OL && error("realimentação OL não possui ganho a otimizar")

  @variable(model, 0 <= lambda <= 1)

  invariance_constraints!(model, system, X, D; find=false)

  if U !== nothing
    input_constraints!(model, system, U, size(system.A, 1); find=false, X=X)
  end

  @objective(model, Min, lambda)

  return_model && return model

  optimize!(model)
  @show termination_status(model)

  termination_status(model) == MathOptInterface.LOCALLY_SOLVED ||
    error("Poliedro não é invariante")

  system.G = value.(model[:G])

  return InvariantPolyhedron(X, ones(size(X, 1)), value(lambda), system)
end
