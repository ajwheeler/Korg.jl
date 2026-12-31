# Independent quadratic Bézier control points from de la Cruz Rodríguez & Piskunov 2013,
# eqs. (8)–(10) and (14), using the Fritsch & Butland 1984 derivative. Interior intervals
# average the left-node and right-node estimates. The first interval uses only the
# right-node estimate and the last interval only the left-node one.
function expected_bezier_C(x, y)
    n = length(x)
    h = diff(x)
    d = diff(y) ./ h
    yprime = zeros(eltype(y), n)
    for i in 2:(n-1)
        α = (1 / 3) * (1 + h[i] / (h[i] + h[i-1]))
        yprime[i] = (d[i-1] * d[i]) / (α * d[i] + (1 - α) * d[i-1])
    end
    control_points = zeros(eltype(y), n - 1)
    for k in 1:(n-1)
        C_left = y[k] + h[k] / 2 * yprime[k]
        C_right = y[k+1] - h[k] / 2 * yprime[k+1]
        control_points[k] = if k == 1
            C_right
        elseif k == n - 1
            C_left
        else
            (C_left + C_right) / 2
        end
    end
    control_points
end

@testset "transfer" begin
    using SpecialFunctions: expint

    @testset "expint" begin
        xs = 2:0.01:8
        @test Korg.RadiativeTransfer.exponential_integral_2.(xs)≈expint.(2, xs) rtol=1e-3
    end

    @testset "compare transfer schemes" begin
        # 3.0 is where we transition from planar to spherical atmospheres in the marcs grid
        atm = interpolate_marcs(5000.0, 3.0)
        patm = Korg.PlanarAtmosphere(atm)

        sol = synthesize(atm, [], format_A_X(), (5000, 5001))
        ref_ind = 1

        wl_cm = sol.wavelengths * 1e-8
        S = Korg.blackbody.(Korg.get_temps(atm), wl_cm')

        for atm in [atm, patm], τ_scheme in ["anchored", "bezier"],
            I_scheme in ["linear", "linear_flux_only", "bezier"],
            include_inward_rays in [true, false]

            flux, _ = Korg.RadiativeTransfer.radiative_transfer(atm, sol.alpha, S, 20;
                                                                include_inward_rays=include_inward_rays,
                                                                α_ref=sol.alpha[:, ref_ind],
                                                                τ_scheme=τ_scheme,
                                                                I_scheme=I_scheme)

            atmtype = if atm isa Korg.PlanarAtmosphere
                "planar"
            else
                "spherical"
            end
            @test assert_allclose_grid(sol.flux, flux * 1e-8,
                                       [("λ [$I_scheme $τ_scheme $atmtype]", sol.wavelengths, "Å")];
                                       rtol=0.16, print_rachet_info=false)
        end
    end

    @testset "Bezier control points and optical depth" begin
        RT = Korg.RadiativeTransfer

        # Non-uniform decreasing grid, matching the sign of atmospheric heights.
        x = [0.0, -0.2, -0.5, -1.1, -2.0]
        y = exp.(-x)
        C_code = RT.fritsch_butland_C(x, y)
        C_expected = expected_bezier_C(x, y)
        # Values evaluated independently from the formulas above.
        C_hardcoded = [1.0978546127141566, 1.3999039698911038, 2.130095488766539,
                       4.3601254213579885]
        @test C_expected ≈ C_hardcoded
        @test C_code ≈ C_hardcoded
        @test C_code ≈ C_expected

        # Linear data: every control point must sit at the interval midpoint, including
        # the first and last intervals, which use a one-sided tangent.
        x_lin = collect(0.0:-0.5:-2.0)
        y_lin = 1.0 .+ 2.0 .* x_lin
        midpoints = (y_lin[1:(end-1)] .+ y_lin[2:end]) ./ 2
        @test RT.fritsch_butland_C(x_lin, y_lin) ≈ midpoints

        # Issue #600 optical-depth example: α = exp(-s) so Δτ = Δα exactly.
        s = collect(0.0:-0.25:-10.0)
        α = exp.(-s)
        τ = similar(α)
        RT.compute_tau_bezier!(τ, s, α)
        rel_err = diff(τ) ./ diff(α) .- 1
        trapezoid = 0.25 .* (α[1:(end-1)] .+ α[2:end]) ./ 2 ./ diff(α) .- 1
        # Interior, top, and bottom layers. The unfixed control points give ~0.0104,
        # ~0.0937, and ~-0.0729 here; the trapezoid interior error is ~0.0052.
        @test abs(rel_err[20]) < 1e-4
        @test abs(rel_err[1]) < 1e-4
        @test abs(rel_err[end]) < 1e-4
        @test abs(rel_err[20]) < abs(trapezoid[20])
        @test all(isfinite, τ)
        @test all(diff(τ) .> 0)
        # The clamp in compute_tau_bezier! is inactive on this smooth profile.
        C_tau = RT.fritsch_butland_C(s, α)
        @test all(0.5 * minimum(α) .<= C_tau .<= 2 * maximum(α))

        # Linear S(τ) is integrated exactly by the linear scheme. With the correct
        # control points the quadratic Bézier interpolant is also linear, so the two
        # intensity schemes must agree.
        τ_I = collect(0.0:0.3:3.0)
        S_lin = 1.0 .+ 0.5 .* τ_I
        I_lin = zeros(length(τ_I))
        I_bez = zeros(length(τ_I))
        RT.compute_I_linear!(I_lin, τ_I, S_lin)
        RT.compute_I_bezier!(I_bez, τ_I, S_lin)
        @test I_bez ≈ I_lin rtol=1e-12

        # Quadratic S(τ) = τ² has a closed-form emergent intensity when I(τ_max) = 0:
        # ∫ τ² exp(-τ) dτ = -exp(-τ)(τ² + 2τ + 2).
        S_quad = τ_I .^ 2
        I_quad = zeros(length(τ_I))
        RT.compute_I_bezier!(I_quad, τ_I, S_quad)
        antideriv(t) = -exp(-t) * (t^2 + 2t + 2)
        I_exact = antideriv(τ_I[end]) - antideriv(τ_I[1])
        @test abs(I_quad[1] / I_exact - 1) < 0.005
    end

    @testset "mu grid" begin
        @testset "valid specifications" for mu_specification in [
            5,
            20,
            [0, 0.2, 1.0],
            0:0.5:1.0,
            [1.0]
        ]
            # what length should it be?
            if mu_specification isa Number
                n = mu_specification
            else
                n = length(mu_specification)
            end

            μs, ws = Korg.RadiativeTransfer.generate_mu_grid(mu_specification)
            @test length(μs) == n
            @test length(ws) == n
            @test sum(ws) ≈ 1.0
        end

        @testset "invalid mu specifications" begin
            @test_throws ArgumentError Korg.RadiativeTransfer.generate_mu_grid(1:-0.5:0)
            @test_throws ArgumentError Korg.RadiativeTransfer.generate_mu_grid(1:0.5:2)
            @test_throws ArgumentError Korg.RadiativeTransfer.generate_mu_grid([-0.5, 0.5])
        end
    end
end
