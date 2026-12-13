# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset "Surface models" begin
    mono = MonoSize(10e-6)
    classes = SizeDistribution([5e-6, 20e-6, 80e-6], [0.2, 0.5, 0.3])

    @testset "limits" begin
        for model in (mono, classes)
            @test relative_volume(model, 0.0) ≈ 1.0
            @test relative_volume(model, max_thickness(model)) == 0.0
            @test relative_area(model, max_thickness(model)) == 0.0
            @test relative_volume(model, 2 * max_thickness(model)) == 0.0      # no negative volume
        end
        @test max_thickness(mono) == 5e-6
        @test max_thickness(classes) == 40e-6
        @test relative_area(mono, 0.0) ≈ 6 / 10e-6
        @test sum(classes.fractions) ≈ 1.0
        @test SizeDistribution([1e-6, 2e-6], [2.0, 6.0]).fractions == [0.25, 0.75]
        @test_throws ArgumentError MonoSize(0.0)
        @test_throws ArgumentError SizeDistribution([1e-6], [0.5, 0.5])
    end

    @testset "A = -dV/dΔl exactly" begin
        # Conservation of matter rests on this identity: checked by automatic
        # differentiation, including across the disappearance of a class.
        derivative(model, x) = MultiphaseReactors.ForwardDiff.derivative(t -> relative_volume(model, t), x)
        for model in (mono, classes)
            for fraction in (0.0, 0.1, 0.37, 0.8, 0.99)
                x = fraction * max_thickness(model)
                @test relative_area(model, x) ≈ -derivative(model, x) rtol = 1e-12
            end
        end
        # Just before and after the smallest class is consumed (radius 2.5 micrometres).
        @test relative_area(classes, 2.5e-6 - 1e-12) ≈ relative_area(classes, 2.5e-6 + 1e-12) rtol = 1e-6
    end

    @testset "thickness from the volume left" begin
        thickness = MultiphaseReactors.thickness
        for model in (mono, classes), fraction in (0.01, 0.3, 0.77, 0.999)
            x = fraction * max_thickness(model)
            @test thickness(model, relative_volume(model, x)) ≈ x rtol = 1e-9
        end
        for model in (mono, classes)
            @test thickness(model, 1.0) == 0.0
            @test thickness(model, 0.0) == max_thickness(model)
            @test thickness(model, -1e-9) == max_thickness(model)     # negative amounts count as zero
            # dΔl/dv = -1 / A, by the implicit function theorem.
            v = relative_volume(model, 0.4 * max_thickness(model))
            slope = MultiphaseReactors.ForwardDiff.derivative(t -> thickness(model, t), v)
            @test slope ≈ -1 / relative_area(model, thickness(model, v)) rtol = 1e-8
        end
    end

    @testset "distribution against a direct sum over the classes" begin
        diameters, fractions = classes.diameters, classes.fractions
        for x in (0.0, 1e-6, 2.4e-6, 3e-6, 9e-6, 15e-6, 39e-6)
            volume = sum(f * max(1 - 2x / d, 0)^3 for (d, f) in zip(diameters, fractions))
            # Surface of N spheres of diameter d - 2x, N = f / (pi d^3 / 6) per unit volume.
            area = sum(f / (pi * d^3 / 6) * pi * max(d - 2x, 0)^2 for (d, f) in zip(diameters, fractions))
            @test relative_volume(classes, x) ≈ volume rtol = 1e-12
            @test relative_area(classes, x) ≈ area rtol = 1e-8
        end
        # One class is the mono-size model, which is A = A0 (n/n0)^(2/3).
        single = SizeDistribution([10e-6], [1.0])
        for x in (0.0, 1e-6, 4e-6)
            @test relative_volume(single, x) ≈ relative_volume(mono, x)
            @test relative_area(mono, x) ≈ relative_area(mono, 0.0) * relative_volume(mono, x)^(2 / 3)
        end
    end
end

@testset "roughness of a geometric surface" begin
    smooth = MonoSize(100e-6)
    rough = RoughSurface(smooth, 10)
    # Same shrinking, ten times the area.
    for consumed in (0.0, 10e-6, 40e-6)
        @test MultiphaseReactors.relative_volume(rough, consumed) == MultiphaseReactors.relative_volume(smooth, consumed)
        @test MultiphaseReactors.relative_area(rough, consumed) ≈ 10 * MultiphaseReactors.relative_area(smooth, consumed)
    end
    @test MultiphaseReactors.max_thickness(rough) == MultiphaseReactors.max_thickness(smooth)
    @test MultiphaseReactors.thickness(rough, 0.5) == MultiphaseReactors.thickness(smooth, 0.5)
    @test MultiphaseReactors.is_geometric(rough)
    @test_throws ArgumentError RoughSurface(smooth, 0)
    @test_throws ArgumentError RoughSurface(ConstantSurface(1.0), 10)
    @test MultiphaseReactors.parse_surface(Dict("model" => "monosize", "d0" => 100e-6, "roughness" => 10), "test") isa RoughSurface
    @test MultiphaseReactors.parse_surface(Dict("model" => "monosize", "d0" => 100e-6), "test") == smooth
end
