@info "Running test/ETOPO.jl — ETOPO5 and ETOPO2 downloads"
@testset "ETOPO" begin
    # Elevation at the grid point nearest to (lat, lon), whatever the longitude convention
    function elevation(Z, lats, lons, lat, lon)
        i = argmin(abs.(mod.(lons .- lon .+ 180, 360) .- 180))
        j = argmin(abs.(lats .- lat))
        return Z[i, j]
    end
    # These pin down the byte order and the lat/lon orientation
    function test_landmarks(Z, lats, lons)
        @test size(Z) == (length(lons), length(lats))
        @test issorted(lats) && issorted(lons)
        @test elevation(Z, lats, lons, 33, 90) > 4000      # Tibetan Plateau
        @test elevation(Z, lats, lons, 30, 200) < -3000    # North Pacific abyssal plain
        @test elevation(Z, lats, lons, -80, 90) > 2000     # East Antarctic ice sheet
        @test elevation(Z, lats, lons, 89.9, 0) < -3000    # Arctic Ocean at the North Pole
        return nothing
    end
    @testset "load ETOPO5 (default)" begin
        Z, lats, lons = ETOPO.load()
        @test size(Z) == (4320, 2160)
        @test first(lons) == 0 && last(lats) == 90
        @test all(==(-4290), Z[:, end])     # North Pole band, as documented in ETOPO5.txt
        test_landmarks(Z, lats, lons)
        Z5, lats5, lons5 = ETOPO.load(:ETOPO5)
        @test Z5 == Z && lats5 == lats && lons5 == lons
    end
    @testset "load ETOPO2" begin
        Z, lats, lons = ETOPO.load(:ETOPO2)
        @test size(Z) == (10800, 5400)
        @test first(lons) ≈ -180 + 1 / 60 && last(lats) ≈ 90 - 1 / 60
        test_landmarks(Z, lats, lons)
    end
    @test_throws ArgumentError ETOPO.load(:not_a_dataset)
    grd, _ = Primeau_2x2x2.load()
    nwet = count(iswet(grd))
    @testset "fractiontopo" begin
        f = ETOPO.fractiontopo(grd)
        @test length(f) == nwet
        @test all(x -> 0 ≤ x ≤ 1, f)
        @test sum(f) ≈ count(any(iswet(grd), dims = 3)) # fractions sum to 1 in each wet column
        @test f == ETOPO.fractiontopo(grd; data = :ETOPO5)
    end
    @testset "roughnesstopo" begin
        r = ETOPO.roughnesstopo(grd)
        @test length(r) == nwet
        @test all(≥(0), r)
        @test any(>(0), r)
    end
end
