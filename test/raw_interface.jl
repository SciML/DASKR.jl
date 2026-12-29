using DASKR
using Test

# Test the raw interface

function vanderpol(t, y, yp, res)
    res[1] = yp[1] - y[1] * (1 - y[2]^2) + y[2]
    return res[2] = yp[2] - y[1]
end

let
    y = [0.0, 1.0]
    yp = [-1.0, 0.0]
    id = Int32[1, 1]
    tstart = 0.0
    tstop = 50.0
    Nsteps = 500
    abstol = 1.0e-4
    reltol = 1.0e-4

    tstep = tstop / Nsteps
    tout = [tstep]
    idid = Int32[0]
    info = zeros(Int32, 20)

    info[11] = 0
    info[16] = 0    # == 1 to ignore algebraic variables in the error calculation
    info[17] = 0
    info[18] = 2    # more initialization info
    N = Int32[length(y)]
    t = [tstart]
    nrt = Int32[0]
    rtol = [reltol]
    atol = [abstol]
    lrw = Int32[N[1]^3 + 9 * N[1] + 60 + 3 * nrt[1]]
    rwork = zeros(lrw[1])
    liw = Int32[2 * N[1] + 40]
    iwork = zeros(Int32, liw[1])
    iwork[40 .+ (1:N[1])] = id
    jroot = zeros(Int32, max(nrt[1], 1))
    ipar = Int32[length(y), nrt[1], length(y)]
    # res_c now returns (callback, userdata) - userdata is passed as rpar
    res, rpar = DASKR.res_c(vanderpol)
    rt = Int32[0]
    jac = Int32[0]
    psol = Int32[0]
    DASKR.unsafe_solve(
        res, N, t, y, yp, tout, info, rtol, atol, idid, rwork, lrw, iwork,
        liw, rpar, ipar, jac, psol, rt, nrt, jroot
    )
    @show (t, y, yp)
    @test idid[1] == 3
    @test t[1] == tout[1]
    tout = [5.0]
    DASKR.unsafe_solve(
        res, N, t, y, yp, tout, info, rtol, atol, idid, rwork, lrw, iwork,
        liw, rpar, ipar, jac, psol, rt, nrt, jroot
    )
    @show (t, y, yp)
    @test idid[1] == 3
    @test t[1] == tout[1]
end

@testset "Raw callback buffers" begin
    t, cj = Ref(1.5), Ref(2.5)
    y, yp = [1.0, 2.0], [3.0, 4.0]
    ipar = Int32[2, 1, 3]

    function root(t::Float64, y::Vector{Float64}, yp::Vector{Float64}, out::Vector{Int32})
        @test length(out) == 1
        out[1] = t > 1.0 && last(y) + last(yp) == 6.0
        return nothing
    end
    rt, rtdata = DASKR.rt_c(root)
    rval = zeros(Int32, 1)
    ccall(
        rt, Nothing,
        (Ref{Int32}, Ref{Float64}, Ptr{Float64}, Ptr{Float64}, Ref{Int32}, Ptr{Int32}, Any, Ptr{Int32}),
        Ref(Int32(2)), t, y, yp, Ref(Int32(1)), rval, rtdata, ipar
    )
    @test rval == [1]

    function jacobian(t::Float64, y::Vector{Float64}, yp::Vector{Float64}, pd::Matrix{Float64}, cj::Float64)
        @test size(pd) == (3, 2)
        pd[end, end] = t + last(y) + last(yp) + cj
        return nothing
    end
    jac, jacdata = DASKR.jac_c(jacobian)
    pd = zeros(3, 2)
    ccall(
        jac, Nothing,
        (Ref{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ref{Float64}, Any, Ptr{Int32}),
        t, y, yp, pd, cj, jacdata, ipar
    )
    @test pd[end, end] == 10.0
end
