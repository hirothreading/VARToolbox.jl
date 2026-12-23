# =======================================================================
# Phase 10 -- v4.0 behaviour missed by Phase 9, plus port-only defects
# found by the December 2026 audit. `phase10.mat` is generated from VAR
# Toolbox 4.0 by gen/gen_phase10.m.
# =======================================================================

F10 = fixture("phase10")
W10 = fixture("phase3b")
SW10 = fixture("phase3")["SW"]

@testset "Phase 10 -- IV + sign restrictions use the full-sample VCV" begin
    Vg, og = VARmodel(W10["ENDO"], 12, 1)
    Vg = @set Vg.IV = W10["IV"]
    og = @set og.nsteps = 12
    og = @set og.ndraws = 20
    og = @set og.pctg = 68
    og = @set og.sr_mod = 0
    _, Viv = VARir(Vg, @set og.ident = "iv")
    pool = [Matrix{Float64}(a) for a in vec(F10["sriv_draws"])]
    S = SR(Viv, W10["SIGN"], og; src = DrawSource(normals = pool))
    T = 1e-6                                 # conditioning, as in Phase 3
    @test approxeq(S.Ball, F10["sriv_Ball"]; rtol = T)
    @test approxeq(S.B, F10["sriv_Bfp"]; rtol = T)
    @test approxeq(S.IRmed, F10["sriv_IRmed"]; rtol = T)
    @test approxeq(S.IRinf, F10["sriv_IRinf"]; rtol = T)
    @test approxeq(S.IRsup, F10["sriv_IRsup"]; rtol = T)
    @test approxeq(S.VDmed, F10["sriv_VDmed"]; rtol = T)
    @test approxeq(S.IR, F10["sriv_IRfp"]; rtol = T)
    @test approxeq(S.VD, F10["sriv_VDfp"]; rtol = T)
    @test all(x -> isapprox(x, 100; atol = 1e-8), sum(S.VDall, dims = 2))
    for d in 1:20
        B = S.Ball[:, :, d]
        @test isapprox(B * B', Viv.sigma; rtol = 1e-10)
        # Column 1 is still the instrument's direction.
        @test isapprox(B[:, 1] ./ B[1, 1], vec(Viv.Biv) ./ Viv.Biv[1]; rtol = 1e-10)
    end
    # Under sr_mod = 1 the drawn sigma reaches B, so B*B' varies by draw.
    S1 = SR(Viv, W10["SIGN"], @set og.sr_mod = 1; rng = MersenneTwister(3))
    @test all(x -> isapprox(x, 100; atol = 1e-8), sum(S1.VDall, dims = 2))
    @test !isapprox(S1.Ball[:, :, 1] * S1.Ball[:, :, 1]',
                    S1.Ball[:, :, 2] * S1.Ball[:, :, 2]'; rtol = 1e-3)
end

@testset "Phase 10 -- SR and SignRestrictions" begin
    V, o = VARmodel(SW10, 4, 1)
    o = @set o.nsteps = 4
    o = @set o.ndraws = 5
    SIGN = [1.0 0 0; 0 1 0; 0 0 1]
    run() = SR(V, SIGN, o; src = DrawSource(rng = MersenneTwister(1)))
    @test run().Ball == run().Ball           # posterior draws use src.rng

    # Direct call with sr_hor > 1 and the default ident checks the rotation.
    oh = @set VARoption().sr_hor = 3
    @test oh.ident == "short"
    nfound = 0
    for s in 1:20
        B = SignRestrictions([1.0 0 0; 1 0 0; 1 0 0], V, oh;
                             src = DrawSource(rng = MersenneTwister(s)))
        B === nothing && continue
        nfound += 1
        @test all(B[:, 1] .> 0)
    end
    @test nfound > 0
end

@testset "Phase 10 -- ident = exog is a one-s.d. shock" begin
    x = reshape(flat(F10["exog_x"]), :, 1)
    V, o = VARmodel(SW10, 4, 1, x, 0)
    o = @set o.nsteps = 12
    o = @set o.ident = "exog"
    IR0, V0 = VARir(V, o)
    @golden IR0[:, :, 1] F10["exog_IR1_impact0"]
    @golden V0.B[:, 1] F10["exog_B1"]
    IR1, _ = VARir(V, @set o.impact = 1)
    @golden IR1[:, :, 1] F10["exog_IR1_impact1"]
    @test F10["exog_std"] > 1.5              # so the scaling is visible
    Vn, _ = VARmodel(SW10, 4, 1)
    @test_throws ErrorException VARir(Vn, o)
end

@testset "Phase 10 -- nlag_ex > nlag" begin
    EXO = fixture("phase9")["hd_EXOG"]
    for (nlag, c, nx) in ((1, 1, 3), (1, 2, 3), (1, 3, 3), (2, 2, 4), (3, 2, 1))
        V, o = VARmodel(SW10, nlag, c, EXO, nx)
        HD, _ = VARhd(V, o)
        @test maximum(abs, HD.endo[(nlag+1):end, :] - V.Y) < 1e-9

        # With every Rademacher weight +1 the artificial data ARE the data.
        ow = @set o.method = "wild"
        y, _ = VARToolbox._artificial_data(V, ow,
            DrawSource(uniforms = [zeros(V.nobs, 1)]); allow_iv_wild = false)
        @test isapprox(y, SW10; rtol = 1e-8)

        ob = @set ow.ndraws = 3
        ob = @set ob.nsteps = 5
        INF, SUP, _, _ = VARirband(V, ob; rng = MersenneTwister(1))
        @test all(isfinite, INF) && all(INF .<= SUP)
        VI, VS, _, _ = VARvdband(V, ob; rng = MersenneTwister(1))
        @test all(isfinite, VI) && all(VI .<= VS)
    end

    # The instrument is aligned with the residual dates.
    V, o = VARmodel(SW10, 1, 1, EXO, 3)
    z = V.resid[:, 1] .+ 0.1 .* sin.(1:V.nobs)
    V = @set V.IV = reshape(vcat(fill(99.0, 3), z), :, 1)
    o = @set o.ident = "iv"
    _, Vz = VARir(V, o)
    @test Vz.FirstStage.nobs == V.nobs
    @test Vz.FirstStage.rsqr > 0.5
    ob = @set o.method = "wild"
    ob = @set ob.ndraws = 3
    @test all(isfinite, VARirband(V, ob; rng = MersenneTwister(1))[1][:, :, 1])
end

@testset "Phase 10 -- OLSmodel and LPmodel edge cases" begin
    O = OLSmodel([2.0, 0, 0, 0], reshape([1.0, 0, 0, 0], :, 1), 0)
    @test isinf(only(O.tstat))
    @test isnan(only(O.tprob)) && isnan(F10["ols_inf_tprob"])
    # v4.0 errors with zero residual degrees of freedom; the port does not.
    @test F10["ols_df0_errors"] == 1
    O0 = OLSmodel([1.0, 3.0], [1.0 0; 1 1], 0)
    @test O0.beta ≈ [1, 2]
    @test all(isnan, O0.tprob) && all(isnan, O0.bint)
    y = randn(MersenneTwister(1), 10)
    @test OLSmodel(y, zeros(0, 0), 1).beta ≈ [mean(y)]

    rng = MersenneTwister(2)
    E, Sh = randn(rng, 60, 1), randn(rng, 60, 1)
    lo = @set LPoption().nlag = 2
    lo = @set lo.nsteps = 3
    a = LPmodel(E, Sh, lo)[4]
    b = LPmodel(E, hcat(Sh, randn(rng, 60)), lo)[4]
    @test a.ntotcoeff == b.ntotcoeff == size(b.h[1].x, 2)
    @test a.h[1].tprob == b.h[1].tprob
end

@testset "Phase 10 -- CorrTable and censor" begin
    Cz = CorrTable(F10["ct_zero_X"])
    @test approxeq(Cz, F10["ct_zero"]; rtol = 1e-10) || (isnan(Cz[1, 2]) && abs(Cz[2, 1]) < 1e-12)
    @test isnan(Cz[1, 2])
    # Listwise deletion here; MATLAB propagates NaN instead (documented).
    Cn = CorrTable(F10["ct_nan_X"])
    @test !isnan(Cn[3, 1]) && isnan(F10["ct_nan"][3, 1])
    @test_throws ArgumentError censor(randn(10, 2), 60)
    @test_throws ArgumentError censor(randn(10, 2), 0)
end

@testset "Phase 10 -- plotting" begin
    E10 = Base.get_extension(VARToolbox, :VARToolboxPlotsExt)
    # NaN padding stays a gap instead of becoming a zero-height ramp.
    p = Plots.plot()
    AreaPlot!(p, [NaN NaN; NaN NaN; 0.8 -0.2; 0.5 0.1])
    for s in p.series_list
        @test all(isnan, s[:y][1:2]) && all(isfinite, s[:y][3:4])
    end
    for (n, f) in ((30, "m"), (10, "q"), (3, "y"))
        pos, labs, _ = E10._date_ticks(2000.0, n, 8, f)
        @test length(pos) == length(labs) && first(labs) in ("2000", "2001")
    end
end
