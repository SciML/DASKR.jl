using DASKR
using Test
using DiffEqBase
using DiffEqBase: SciMLBase

# Test the JuliaDiffEq common interface
function resrob(r, yp, y, p, tres)
    r[1] = -0.04 * y[1] + 1.0e4 * y[2] * y[3]
    r[2] = -r[1] - 3.0e7 * y[2] * y[2] - yp[2]
    r[1] -= yp[1]
    return r[3] = y[1] + y[2] + y[3] - 1.0
end

function testjac(res, du, u, p, t)
    res[1] = du[1] - 1.5 * u[1] + 1.0 * u[1] * u[2]
    return res[2] = du[2] + 3 * u[2] - u[1] * u[2]
end

jac_called = false
function testjac_jac(J, du, u, p, gamma, t)
    global jac_called
    jac_called = true
    J[1, 1] = gamma - 1.5 + 1.0 * u[2]
    J[1, 2] = 1.0 * u[1]
    J[2, 1] = -1 * u[2]
    J[2, 2] = gamma + 3 - u[1]
    return nothing
end

let
    u0 = [1.0, 0, 0]
    du0 = [-0.04, 0.04, 0.0]
    prob = DAEProblem(resrob, du0, u0, (0.0, 100000.0))
    dt = 1000
    saveat = float(collect(0:dt:100000))
    sol = solve(prob, daskr())
    @test length(sol.t) > 2
    sol = solve(prob, daskr(), save_everystep = false)
    @test length(sol.u) == length(sol.t) == 2
    prob2 = DAEProblem(
        resrob, du0, u0, (0.0, 100000.0),
        differential_vars = [true, true, false]
    )
    sol = solve(prob2, daskr(), saveat = saveat)
    @test sol.t == saveat
    sol = solve(prob2, daskr(), saveat = dt)
    @test sol.t == saveat
    sol = solve(
        prob2, daskr(), saveat = saveat,
        save_everystep = true
    )
    @test minimum([t in sol.t for t in saveat])
    sol = solve(prob, daskr(), saveat = saveat, save_everystep = true)
    @test intersect(sol.t, saveat) == saveat

    # Test for callback
    @test_throws ErrorException solve(
        prob, daskr(), saveat = saveat,
        save_everystep = true,
        callback = DiscreteCallback((u, t, integrator) -> false, integrator -> nothing)
    )

    # Check for warnings
    @info "Testing for Compatibility Warnings"
    sol = solve(
        prob, daskr(), saveat = saveat, save_everystep = true,
        verbose = true, save_idxs = true, d_discontinuities = true,
        isoutofdomain = true,
        unstable_check = true, calck = true, progress = true,
        dtmin = 1, dtmax = 2, dense = true,
        internalnorm = 0
    )

    prob3 = DAEProblem(testjac, [0.5, -2.0], ones(2), (0.0, 10.0))
    sol = solve(prob3, daskr())
    @test maximum(sol.u[end]) < 2 #should be cyclic

    # inconsistent initial conditions - use BrownFullBasicInit to compute consistent ICs
    # Note: With DefaultInit → CheckInit (Sundials v5 pattern), inconsistent ICs will error
    function f!(res, du, u, p, t)
        res[1] = du[1] - 1.01
        return
    end
    u0 = [0.0]
    tspan = (0.0, 10.0)
    du0 = [0.0]  # Inconsistent: should be [1.01] for du[1] - 1.01 = 0
    dae_prob = DAEProblem(f!, du0, u0, tspan, differential_vars = [true])
    # Use BrownFullBasicInit to let DASKR compute consistent initial conditions
    sol = solve(dae_prob, daskr(); initializealg = DiffEqBase.BrownFullBasicInit())

    # Jacobian
    function f2!(res, du, u, p, t)
        res[1] = 1.01du[1]
        return
    end

    function f2_jac!(out, du, u, p, gamma, t)
        global jac_called
        jac_called = true
        return out[1] = 1.01
    end
    u0 = [0.0]
    tspan = (0.0, 10.0)
    du0 = [0.0]
    dae_prob = DAEProblem(
        DAEFunction(f2!, jac = f2_jac!),
        du0, u0, tspan, differential_vars = [true]
    )
    sol = solve(dae_prob, daskr())
    @test jac_called
    nothing
end

@testset "Direct solver workspace" begin
    function decay_dae!(res, du, u, p, t)
        for i in 1:(length(u) - 1)
            res[i] = du[i] + u[i]
        end
        res[end] = u[end] - u[end - 1]
        return nothing
    end

    @testset "$solver, N=$n" for (solver, n) in (
            (:Dense, 2), (:Dense, 256), (:Banded, 2), (:Banded, 32), (:Banded, 2048),
        )
        prob = DAEProblem(
            decay_dae!, -ones(n), ones(n), (0.0, 1.0);
            differential_vars = [trues(n - 1); false]
        )
        alg = daskr(
            linear_solver = solver, jac_lower = 1,
            max_order = n == 32 ? 2 : 5, exclude_algebraic_errors = n == 32
        )
        sol = solve(prob, alg; abstol = 1.0e-8, reltol = 1.0e-6)
        @test successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test maximum(abs, sol.u[end] .- exp(-1.0)) < 1.0e-4
    end

    n = 16
    band_jac_called = Ref(false)
    function decay_band_jac!(J, du, u, p, cj, t)
        band_jac_called[] = true
        @test size(J) == (3, n)
        for i in 1:(n - 1)
            J[2, i] = 1 + cj
        end
        J[3, n - 1] = -1
        J[2, n] = 1
        return nothing
    end
    prob = DAEProblem(
        DAEFunction(decay_dae!; jac = decay_band_jac!),
        -ones(n), ones(n), (0.0, 1.0); differential_vars = [trues(n - 1); false]
    )
    alg = daskr(linear_solver = :Banded, jac_lower = 1)
    sol = solve(prob, alg; abstol = 1.0e-8, reltol = 1.0e-6)
    @test band_jac_called[]
    @test successful_retcode(sol)
    @test sol.t[end] == 1.0
    @test maximum(abs, sol.u[end] .- exp(-1.0)) < 1.0e-4

    invalid_band = daskr(linear_solver = :Banded, jac_lower = -1)
    @test solve(prob, invalid_band; verbose = false).retcode == ReturnCode.Failure
end

# Test DAE initialization algorithms
@testset "DAE Initialization" begin
    function init_resrob(r, yp, y, p, tres)
        r[1] = -0.04 * y[1] + 1.0e4 * y[2] * y[3]
        r[2] = -r[1] - 3.0e7 * y[2] * y[2] - yp[2]
        r[1] -= yp[1]
        return r[3] = y[1] + y[2] + y[3] - 1.0
    end

    u0 = [1.0, 0, 0]
    du0 = [-0.04, 0.04, 0.0]  # Consistent initial conditions

    # Test NoInit
    prob = DAEProblem(init_resrob, du0, u0, (0.0, 100.0))
    sol = solve(prob, daskr(); initializealg = DiffEqBase.NoInit())
    @test sol.retcode == ReturnCode.Success

    # Test CheckInit with consistent ICs
    sol = solve(prob, daskr(); initializealg = SciMLBase.CheckInit())
    @test sol.retcode == ReturnCode.Success

    # Test CheckInit with inconsistent ICs (should error)
    bad_du0 = [0.0, 0.0, 0.0]
    prob_bad = DAEProblem(init_resrob, bad_du0, u0, (0.0, 100.0))
    @test_throws ErrorException solve(prob_bad, daskr(); initializealg = SciMLBase.CheckInit())

    # Test BrownFullBasicInit (requires differential_vars)
    prob_with_diffvars = DAEProblem(
        init_resrob, bad_du0, u0, (0.0, 100.0),
        differential_vars = [true, true, false]
    )
    sol = solve(prob_with_diffvars, daskr(); initializealg = DiffEqBase.BrownFullBasicInit())
    @test sol.retcode == ReturnCode.Success

    # Test ShampineCollocationInit
    sol = solve(prob_with_diffvars, daskr(); initializealg = DiffEqBase.ShampineCollocationInit())
    @test sol.retcode == ReturnCode.Success

    # Test OverrideInit (falls back to CheckInit when no initialization_data)
    sol = solve(prob, daskr(); initializealg = SciMLBase.OverrideInit())
    @test sol.retcode == ReturnCode.Success

    # Test DefaultInit (should use CheckInit by default, matching Sundials v5 pattern)
    sol = solve(prob, daskr(); initializealg = DiffEqBase.DefaultInit())
    @test sol.retcode == ReturnCode.Success
end

# DDASKR returns IDID = -1 every 500 internal steps; the solve must continue
# until tspan[2] and only stop with MaxIters once `maxiters` steps are taken.
# `maxiters` that are not multiples of 500 must agree across save modes.
let
    prob = DAEProblem(
        resrob, [-0.04, 0.04, 0.0], [1.0, 0.0, 0.0], (0.0, 100000.0),
        differential_vars = [true, true, false]
    )
    sol_ref = solve(
        prob, daskr(); abstol = 1.0e-10, reltol = 1.0e-7, save_everystep = true
    )
    nsteps = length(sol_ref.t) - 1
    for save_everystep in (false, true)
        sol = solve(prob, daskr(); abstol = 1.0e-10, reltol = 1.0e-7, save_everystep)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 100000.0
        @test sum(sol.u[end]) ≈ 1.0
        sol = solve(
            prob, daskr(); abstol = 1.0e-10, reltol = 1.0e-7, save_everystep,
            maxiters = 100
        )
        @test sol.retcode == SciMLBase.ReturnCode.MaxIters
        # 600 is past the first 500-step IDID=-1 boundary but below the finish
        # (~nsteps), so both modes must return MaxIters.
        @test 600 < nsteps
        sol = solve(
            prob, daskr(); abstol = 1.0e-10, reltol = 1.0e-7, save_everystep,
            maxiters = 600
        )
        @test sol.retcode == SciMLBase.ReturnCode.MaxIters
        @test sol.t[end] < 100000.0
        # Finishing on the last allowed step is Success, not MaxIters.
        sol = solve(
            prob, daskr(); abstol = 1.0e-10, reltol = 1.0e-7, save_everystep,
            maxiters = nsteps
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 100000.0
        sol = solve(
            prob, daskr(); abstol = 1.0e-10, reltol = 1.0e-7, save_everystep,
            maxiters = nsteps - 1
        )
        @test sol.retcode == SciMLBase.ReturnCode.MaxIters
    end
end

# Interval-output mode must honour a tiny maxiters budget (not only at the
# 500-step IDID=-1 boundary). With dtmax = 0.01 this needs ≥100 steps.
let
    function decay!(res, du, u, p, t)
        res[1] = -u[1] - du[1]
        return nothing
    end
    prob = DAEProblem(
        decay!, [-1.0], [1.0], (0.0, 1.0), differential_vars = [true]
    )
    sol = solve(
        prob, daskr(); abstol = 1.0e-8, reltol = 1.0e-6,
        save_everystep = false, dtmax = 0.01, maxiters = 1
    )
    @test sol.retcode == SciMLBase.ReturnCode.MaxIters
    sol = solve(
        prob, daskr(); abstol = 1.0e-8, reltol = 1.0e-6,
        save_everystep = true, dtmax = 0.01, maxiters = 1
    )
    @test sol.retcode == SciMLBase.ReturnCode.MaxIters
end

# Empty CallbackSet is allowed; a real DiscreteCallback is not.
let
    prob = DAEProblem(
        resrob, [-0.04, 0.04, 0.0], [1.0, 0.0, 0.0], (0.0, 1.0),
        differential_vars = [true, true, false]
    )
    sol = solve(prob, daskr(); callback = SciMLBase.CallbackSet())
    @test SciMLBase.successful_retcode(sol)
    @test_throws ErrorException solve(
        prob, daskr();
        callback = DiscreteCallback((u, t, integrator) -> false, integrator -> nothing)
    )
end

# MaxIters with save_start=false still returns the last accepted (t, u).
let
    prob = DAEProblem(
        resrob, [-0.04, 0.04, 0.0], [1.0, 0.0, 0.0], (0.0, 100000.0),
        differential_vars = [true, true, false]
    )
    opts = (;
        abstol = 1.0e-10, reltol = 1.0e-7, saveat = [1.0, 10.0, 1.0e4],
        save_start = false, maxiters = 1,
    )
    sol = solve(prob, daskr(); opts..., save_everystep = false)
    sol_steps = solve(prob, daskr(); opts..., save_everystep = true)
    @test sol.retcode == SciMLBase.ReturnCode.MaxIters
    @test !isempty(sol.t)
    @test !isempty(sol.u)
    @test length(sol.t) == length(sol.u)
    @test sol.u[end] isa AbstractVector
    @test sol.t[end] > first(prob.tspan)
    @test sol.u[end] != prob.u0
    @test sol.t[end] ≈ sol_steps.t[end]
    @test sol.u[end] ≈ sol_steps.u[end]
end

@testset "DASKR failure outputs" begin
    valid_point = DASKR._daskr_valid_failure_point
    for idid in (-1, -6, -7, -13, -14)
        @test valid_point(idid, 0.5, 0.25, 2, 1)
    end
    for idid in (-2, -3)
        @test valid_point(idid, 0.5, 0.25, 2, 1)
        @test valid_point(idid, 0.5, 0.5, 2, 2)
        @test !valid_point(idid, 0.5, 0.25, 2, 2)
    end
    for idid in (-4, -12, -15, -33)
        @test !valid_point(idid, 0.5, 0.25, 2, 1)
    end

    function unit_rate!(res, du, u, p, t)
        res[1] = du[1] - 1
        return nothing
    end
    prob = DAEProblem(unit_rate!, ones(1), zeros(1), (0.0, 1.0))
    # Exact steps for u(t) = t. DDASKR's precision check passes at 1/4
    # and fails with IDID = -2 after the accepted step to 3/8.
    opts = (; reltol = 0.0, abstol = 7.0e-15, dt = 0.125, dtmax = 0.125, verbose = false)
    sol = solve(prob, daskr(); opts..., save_everystep = false, dense = true)
    @test sol.retcode == ReturnCode.Failure
    @test sol.t == [0.0, 0.375]
    @test sol.u == [zeros(1), [0.375]]
    @test sol.du == [ones(1), ones(1)]

    for (save_opts, expected) in (
            ((; saveat = 0.25), [0.0, 0.25, 0.375]),
            ((; saveat = [0.25], save_end = true), [0.25, 0.375]),
            ((; saveat = [0.25, 1.0]), [0.25]),
            ((; saveat = 0.25, save_end = false), [0.0, 0.25]),
            ((; save_start = false), [0.375]),
            # DDASKR returns TN = 3/8 but leaves Y and YPRIME at 5/16.
            ((; saveat = [0.3125], save_end = true), [0.3125]),
        )
        sol = solve(prob, daskr(); opts..., save_everystep = false, save_opts...)
        @test sol.retcode == ReturnCode.Failure
        @test sol.t == expected
        @test sol.u == [[t] for t in expected]
        @test sol.du === nothing
    end

    for (save_opts, expected) in (
            ((; save_start = false), [1.0]),
            ((; saveat = [0.25, 0.5]), [0.25, 0.5]),
            ((; saveat = [0.25, 1.0], save_end = false), [0.25]),
            ((; saveat = [0.25], save_end = true), [0.25, 1.0]),
        )
        sol = solve(prob, daskr(); save_everystep = false, save_opts...)
        @test sol.retcode == ReturnCode.Success
        @test sol.t == expected
    end

    sol = solve(
        prob, daskr(); saveat = [0.125], save_end = false,
        dt = 0.125, dtmax = 0.125, maxiters = 2,
    )
    @test sol.retcode == ReturnCode.MaxIters
    @test sol.t == [0.125]
end
