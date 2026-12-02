function _check_state_dim(M, n)
    size(M, 1) == n ||
        throw(DimensionMismatch(
            "cada estado de x0 deve ter $n componentes (dimensão de A), recebido $(size(M, 1))"))
    return M
end

"""
    trajectory(system::SLIT, x0, passos) -> Matrix{Float64}

Simulate `passos` steps of the closed-loop `SLIT` system starting from the last
state in `x0`. The dynamics depend on `system.feedback`:

    SOF -> x[k+1] = (A + B*G*C) * x[k]
    SSF -> x[k+1] = (A + B*G)   * x[k]
    OL  -> x[k+1] =  A          * x[k]

`x0` may be a single state or a matrix with one state per column; each state
must have `size(A, 1)` components. Returns the initial states followed by the
simulated states, one state per column.
"""
function trajectory(system::SLIT, x0::Matrix, passos)
    _check_state_dim(x0, size(system.A, 1))
    traj = Matrix{Float64}(x0)

    if system.feedback == SOF
        for _ in 1:passos
            traj = hcat(traj, system.A * traj[:, end] + system.B * system.G * system.C * traj[:, end])
        end
    elseif system.feedback == SSF
        for _ in 1:passos
            traj = hcat(traj, system.A * traj[:, end] + system.B * system.G * traj[:, end])
        end
    else
        for _ in 1:passos
            traj = hcat(traj, system.A * traj[:, end])
        end
    end

    return traj
end

function trajectory(system::SLIT, x0::AbstractVector, passos)
    traj = eltype(x0) <: Number ? reshape(Float64.(collect(x0)), :, 1) :
                                  hcat([collect(x) for x in x0]...)
    return trajectory(system, traj, passos)
end


"""
    trajectory(system::SystemDelayed, x0, passos) -> Matrix{Float64}

Simulate `passos` steps of the delayed closed-loop system starting from the
last state in `x0`. The dynamics depend on `system.feedback`:

    SOF -> x[k+1] = A*x[k] + Ad*G*C*x[k-d]
    SSF -> x[k+1] = A*x[k] + Ad*G*x[k-d]
    OL  -> x[k+1] = A*x[k]

where `d = system.d`. `x0` may be a single state or a matrix with one state per
column, and must contain at least `d + 1` states; each state must have
`size(A, 1)` components. Returns the initial states followed by the simulated
states, one state per column.
"""
function trajectory(system::SystemDelayed, x0::Matrix, passos)
    n = size(system.A, 1)
    d = system.d
    _check_state_dim(x0, n)

    size(x0, 2) >= d + 1 ||
        throw(ArgumentError(
            "x0 deve ter pelo menos $(d + 1) estados (colunas) para atraso d = $d, recebido $(size(x0, 2))"))

    traj = Matrix{Float64}(x0)

    if system.feedback == SOF
        for _ in 1:passos
            traj = hcat(traj, system.A * traj[:, end] + system.Ad * system.G * system.C * traj[:, end - d])
        end
    elseif system.feedback == SSF
        for _ in 1:passos
            traj = hcat(traj, system.A * traj[:, end] + system.Ad * system.G * traj[:, end - d])
        end
    else
        for _ in 1:passos
            traj = hcat(traj, system.A * traj[:, end])
        end
    end

    return traj
end

function trajectory(system::SystemDelayed, x0::AbstractVector, passos)
    traj = eltype(x0) <: Number ? reshape(Float64.(collect(x0)), :, 1) :
                                  hcat([collect(x) for x in x0]...)
    return trajectory(system, traj, passos)
end

function _check_disturbance_dim(W, q, passos)
    size(W, 1) == q ||
        throw(DimensionMismatch(
            "cada distúrbio de W deve ter $q componentes (dimensão de E), recebido $(size(W, 1))"))
    size(W, 2) >= passos ||
        throw(DimensionMismatch(
            "W deve ter pelo menos $passos colunas (uma por passo), recebido $(size(W, 2))"))
    return W
end

"""
    trajectory(system::LTIDisturbance, x0, passos) -> Matrix{Float64}
    trajectory(system::LTIDisturbance, x0, W, passos) -> Matrix{Float64}

Simulate `passos` steps of the disturbed closed-loop system starting from the
last state in `x0`. The dynamics depend on `system.feedback`:

    SOF -> x[k+1] = (A + B*G*C) * x[k] + E*w[k]
    SSF -> x[k+1] = (A + B*G)   * x[k] + E*w[k]
    OL  -> x[k+1] =  A          * x[k] + E*w[k]

`W` is a `q × passos` matrix whose columns are the disturbances, with
`q = size(E, 2)`; if omitted, zero disturbances are used. `x0` may be a single
state or a matrix with one state per column; each state must have `size(A, 1)`
components. Returns the initial states followed by the simulated states, one
state per column.
"""
function trajectory(system::LTIDisturbance, x0::Matrix, W::AbstractMatrix, passos)
    n = size(system.A, 1)
    _check_state_dim(x0, n)
    _check_disturbance_dim(W, size(system.E, 2), passos)

    traj = Matrix{Float64}(x0)

    if system.feedback == SOF
        for i in 1:passos
            x = traj[:, end]
            traj = hcat(traj, system.A * x + system.B * system.G * system.C * x + system.E * W[:, i])
        end
    elseif system.feedback == SSF
        for i in 1:passos
            x = traj[:, end]
            traj = hcat(traj, system.A * x + system.B * system.G * x + system.E * W[:, i])
        end
    else
        for i in 1:passos
            x = traj[:, end]
            traj = hcat(traj, system.A * x + system.E * W[:, i])
        end
    end

    return traj
end

function trajectory(system::LTIDisturbance, x0::AbstractVector, W::AbstractMatrix, passos)
    traj = eltype(x0) <: Number ? reshape(Float64.(collect(x0)), :, 1) :
                                  hcat([collect(x) for x in x0]...)
    return trajectory(system, traj, W, passos)
end

function trajectory(system::LTIDisturbance, x0, passos)
    W = zeros(size(system.E, 2), passos)
    return trajectory(system, x0, W, passos)
end

"""
    trajectory(system::LTIDisturbanceDelayedInput, x0, passos) -> Matrix{Float64}
    trajectory(system::LTIDisturbanceDelayedInput, x0, W, passos) -> Matrix{Float64}

Simulate `passos` steps of the disturbed system with delayed input starting
from the last state in `x0`. The dynamics depend on `system.feedback`:

    SOF -> x[k+1] = A*x[k] + B*G*C*x[k-d] + E*w[k]
    SSF -> x[k+1] = A*x[k] + B*G*x[k-d]   + E*w[k]
    OL  -> x[k+1] = A*x[k]                + E*w[k]

where `d = system.d`. `W` is a `q × passos` matrix whose columns are the
disturbances, with `q = size(E, 2)`; if omitted, zero disturbances are used.
`x0` may be a single state or a matrix with one state per column, and must
contain at least `d + 1` states; each state must have `size(A, 1)` components.
Returns the initial states followed by the simulated states, one state per
column.
"""
function trajectory(system::LTIDisturbanceDelayedInput, x0::Matrix, W::AbstractMatrix, passos)
    n = size(system.A, 1)
    d = system.d
    _check_state_dim(x0, n)

    size(x0, 2) >= d + 1 ||
        throw(ArgumentError(
            "x0 deve ter pelo menos $(d + 1) estados (colunas) para atraso d = $d, recebido $(size(x0, 2))"))

    _check_disturbance_dim(W, size(system.E, 2), passos)

    traj = Matrix{Float64}(x0)

    if system.feedback == SOF
        for i in 1:passos
            x = traj[:, end]
            xd = traj[:, end - d]
            traj = hcat(traj, system.A * x + system.B * system.G * system.C * xd + system.E * W[:, i])
        end
    elseif system.feedback == SSF
        for i in 1:passos
            x = traj[:, end]
            xd = traj[:, end - d]
            traj = hcat(traj, system.A * x + system.B * system.G * xd + system.E * W[:, i])
        end
    else
        for i in 1:passos
            x = traj[:, end]
            traj = hcat(traj, system.A * x + system.E * W[:, i])
        end
    end

    return traj
end

function trajectory(system::LTIDisturbanceDelayedInput, x0::AbstractVector, W::AbstractMatrix, passos)
    traj = eltype(x0) <: Number ? reshape(Float64.(collect(x0)), :, 1) :
                                  hcat([collect(x) for x in x0]...)
    return trajectory(system, traj, W, passos)
end

function trajectory(system::LTIDisturbanceDelayedInput, x0, passos)
    W = zeros(size(system.E, 2), passos)
    return trajectory(system, x0, W, passos)
end
