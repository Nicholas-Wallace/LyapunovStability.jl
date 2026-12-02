"""
    abstract type System

Abstract supertype for the discrete-time LTI systems in this package.
Concrete subtypes are [`SLIT`](@ref), [`SystemDelayed`](@ref),
[`LTIDisturbance`](@ref), and [`LTIDisturbanceDelayedInput`](@ref).

Use [`set_feedback!`](@ref) to change the feedback mode of a system.
"""
abstract type System end

"""
    @enum Feedback SOF SSF OL

Feedback mode of a [`System`](@ref):

- `SOF`: static output feedback, `u[k] = G*C*x[k]`.
- `SSF`: static state feedback, `u[k] = G*x[k]`.
- `OL`: open loop, no feedback.
"""
@enum Feedback SOF SSF OL

"""
    mutable struct SLIT <: System

Represents a discrete-time LTI system

    x[k+1] = A*x[k] + B*u[k]
    y[k]   = C*x[k]

where `feedback` is `SOF` (`u[k] = G*C*x[k]`), `SSF` (`u[k] = G*x[k]`), or `OL`
(no feedback). The gain `G` is initialized to ones with dimensions given by
[`gdims`](@ref). Construct with `SLIT(A, B, C[, feedback])`; `feedback`
defaults to `OL`.
"""
mutable struct SLIT <: System
  A::Matrix{Float64}
  B::Matrix{Float64}
  C::Matrix{Float64}
  feedback::Feedback
  G::Matrix{Float64}
end

"""
Dimensions of the feedback gain matrix G, where m = size(B, 2):

  SOF -> m x p (p = size(C, 1))
  SSF -> m x n (n = size(A, 1))
  OL  -> m x 0 (no feedback)
"""
function gdims(feedback::Feedback, A, B, C)
  m = size(B, 2)
  feedback == SOF && return (m, size(C, 1))
  feedback == SSF && return (m, size(A, 1))
  return (m, 0)
end

"""
    checkdims(A, B, C) -> (n, m, p)

Validates the state-space dimensions: `A` must be square (`n×n`), `B` must have
`n` rows (`n×m`) and `C` must have `n` columns (`p×n`). Throws `DimensionMismatch`
and otherwise returns `(n, m, p)`.
"""
function checkdims(A, B, C)
  n = size(A, 1)
  size(A, 2) == n ||
    throw(DimensionMismatch("A must be square (n×n), got $(size(A))"))
  size(B, 1) == n ||
    throw(DimensionMismatch("B must have $n rows (n×m), got $(size(B))"))
  size(C, 2) == n ||
    throw(DimensionMismatch("C must have $n columns (p×n), got $(size(C))"))
  return n, size(B, 2), size(C, 1)
end

"""
    checkdims(A, B, E, C) -> (n, m, p, q)

Validates the state-space dimensions of a system with a disturbance input:
`A` must be square (`n×n`), `B` and `E` must have `n` rows (`n×m` and `n×q`)
and `C` must have `n` columns (`p×n`). Throws `DimensionMismatch` and otherwise
returns `(n, m, p, q)`.
"""
function checkdims(A, B, E, C)
  n, m, p = checkdims(A, B, C)
  size(E, 1) == n ||
    throw(DimensionMismatch("E must have $n rows (n×q), got $(size(E))"))
  return n, m, p, size(E, 2)
end


function SLIT(A, B, C, feedback::Feedback)
  checkdims(A, B, C)
  SLIT(A, B, C, feedback, ones(gdims(feedback, A, B, C)...))
end

SLIT(A, B, C) = SLIT(A, B, C, OL)

"""
    set_feedback!(sys::SLIT, feedback::Feedback)

Updates the feedback of `sys` and resizes `G` to the matching dimensions.
Note that the previous value of `G` will be lost.
"""
function set_feedback!(sys::SLIT, feedback::Feedback)
  sys.feedback = feedback
  sys.G = ones(gdims(feedback, sys.A, sys.B, sys.C)...)
  return sys
end



"""
    mutable struct SystemDelayed <: System

Represents a discrete-time LTI system with input delayed by `d` samples

    x[k+1] = A*x[k] + Ad*u[k-d]
    y[k]   = C*x[k]

where `feedback` is `SOF` (`u[k] = G*C*x[k]`), `SSF` (`u[k] = G*x[k]`), or `OL`
(no feedback). The gain `G` is initialized to ones with dimensions given by
[`gdims`](@ref). Construct with `SystemDelayed(A, Ad, C, d[, feedback])`;
`feedback` defaults to `OL`.
"""
mutable struct SystemDelayed <: System
  A::Matrix{Float64}
  Ad::Matrix{Float64}
  C::Matrix{Float64}
  d::Int
  feedback::Feedback
  G::Matrix{Float64}
end

function SystemDelayed(A, Ad, C, d, feedback::Feedback)
  checkdims(A, Ad, C)
  SystemDelayed(A, Ad, C, d, feedback, ones(gdims(feedback, A, Ad, C)...))
end

SystemDelayed(A, Ad, C, d) = SystemDelayed(A, Ad, C, d, OL)

"""
    set_feedback!(sys::SystemDelayed, feedback::Feedback)

Updates the feedback of `sys` and resizes `G` to the matching dimensions.
"""
function set_feedback!(sys::SystemDelayed, feedback::Feedback)
  sys.feedback = feedback
  sys.G = ones(gdims(feedback, sys.A, sys.Ad, sys.C)...)
  return sys
end

"""
    mutable struct LTIDisturbance <: System

Represents a discrete-time LTI system with disturbance `w[k]`

    x[k+1] = A*x[k] + B*u[k] + E*w[k]
    y[k]   = C*x[k]

where `feedback` is `SOF` (`u[k] = G*C*x[k]`), `SSF` (`u[k] = G*x[k]`), or `OL`
(no feedback). The gain `G` is initialized to ones with dimensions given by
[`gdims`](@ref). Construct with `LTIDisturbance(A, B, E, C[, feedback])`;
`feedback` defaults to `OL`.
"""
mutable struct LTIDisturbance <: System
  A::Matrix
  B::Matrix
  E::Matrix
  C::Matrix
  feedback::Feedback
  G::Matrix
end

function LTIDisturbance(A, B, E, C, feedback::Feedback)
  checkdims(A, B, E, C)
  LTIDisturbance(A, B, E, C, feedback, ones(gdims(feedback, A, B, C)...))
end

LTIDisturbance(A, B, E, C) = LTIDisturbance(A, B, E, C, OL)

"""
    set_feedback!(sys::LTIDisturbance, feedback::Feedback)

Updates the feedback of `sys` and resizes `G` to the matching dimensions.
Note that the previous value of `G` will be lost.
"""
function set_feedback!(sys::LTIDisturbance, feedback::Feedback)
  sys.feedback = feedback
  sys.G = ones(gdims(feedback, sys.A, sys.B, sys.C)...)
  return sys
end

"""
    mutable struct LTIDisturbanceDelayedInput <: System

Represents a discrete-time LTI system with input delayed by `d` samples and
disturbance `w[k]`

    x[k+1] = A*x[k] + B*u[k-d] + E*w[k]
    y[k]   = C*x[k]

where `feedback` is `SOF` (`u[k] = G*C*x[k]`), `SSF` (`u[k] = G*x[k]`), or `OL`
(no feedback). The gain `G` is initialized to ones with dimensions given by
[`gdims`](@ref). Construct with
`LTIDisturbanceDelayedInput(A, B, E, C, d[, feedback])`; `feedback` defaults
to `OL`.
"""
mutable struct LTIDisturbanceDelayedInput <: System
  A::Matrix
  B::Matrix
  E::Matrix
  C::Matrix
  d::Int
  feedback::Feedback
  G::Matrix
end

function LTIDisturbanceDelayedInput(A, B, E, C, d, feedback::Feedback)
  checkdims(A, B, E, C)
  LTIDisturbanceDelayedInput(A, B, E, C, d, feedback, ones(gdims(feedback, A, B, C)...))
end

LTIDisturbanceDelayedInput(A, B, E, C, d) = LTIDisturbanceDelayedInput(A, B, E, C, d, OL)

"""
    set_feedback!(sys::LTIDisturbanceDelayedInput, feedback::Feedback)

Updates the feedback of `sys` and resizes `G` to the matching dimensions.
Note that the previous value of `G` will be lost.
"""
function set_feedback!(sys::LTIDisturbanceDelayedInput, feedback::Feedback)
  sys.feedback = feedback
  sys.G = ones(gdims(feedback, sys.A, sys.B, sys.C)...)
  return sys
end




