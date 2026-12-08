"""
    ETOPO

Access to the ETOPO global relief models:

- `:ETOPO5` (default) — the 5-arc-minute ETOPO5 model (NGDC, 1993). The
  lightest option (~19 MB download) and plenty for binning onto coarse
  ocean grids.
- `:ETOPO2` — the 2-arc-minute ETOPO2v2 model (NGDC, 2006), with about 6
  times more points than ETOPO5 (~89 MB download).
- `:bedrock` and `:ice` — the 1-arc-minute ETOPO1 model (Amante and
  Eakins, 2009), bedrock or ice-surface variant, with 25 times more
  points than ETOPO5 (~400 MB download each).

The number in the name is the grid spacing in arc-minutes.

Provides [`ETOPO.load`](@ref) plus the bin-on-grid helpers [`fractiontopo`](@ref) and
[`roughnesstopo`](@ref) for mapping subgrid topography onto an `OceanGrid`.

Loading the dataset requires `Distances` and `NCDatasets` so that the
`AIBECSETOPOExt` extension is activated.
"""
module ETOPO

using OceanGrids
using Dates
using Unitful
using DataDeps              # For storage location of data
using Downloads

const DATA_FILE_NAME = Dict(
    :bedrock => "ETOPO1_Bed_g_gdal.grd",
    :ice => "ETOPO1_Ice_g_gdal.grd",
    :ETOPO2 => "ETOPO2v2c_f4.nc",
    :ETOPO5 => "ETOPO5.DAT"
)

const URL = Dict(
    :bedrock => "https://www.ngdc.noaa.gov/mgg/global/relief/ETOPO1/data/bedrock/grid_registered/netcdf/ETOPO1_Bed_g_gdal.grd.gz",
    :ice => "https://www.ngdc.noaa.gov/mgg/global/relief/ETOPO1/data/ice_surface/grid_registered/netcdf/ETOPO1_Ice_g_gdal.grd.gz",
    :ETOPO2 => "https://www.ngdc.noaa.gov/mgg/global/relief/ETOPO2/ETOPO2v2-2006/ETOPO2v2c/netCDF/ETOPO2v2c_f4_netCDF.zip",
    :ETOPO5 => "https://www.ngdc.noaa.gov/mgg/global/relief/ETOPO5/TOPO/ETOPO5/ETOPO5.DAT"
)

# Create registry entry for ETOPO
function register_ETOPO(data = :ETOPO5)
    haskey(URL, data) || throw(ArgumentError("Unknown ETOPO dataset `:$data`. Available: $(join(repr.(sort!(collect(keys(URL)))), ", "))."))
    register(
        DataDep(
            string("ETOPO_", data),
            """
            Reference:
            $(citation(data)) [accessed $(Dates.today())]
            """,
            URL[data],
            sha2_256;
            # ETOPO1 comes gzipped and ETOPO2 zipped; ETOPO5 is a plain binary file
            post_fetch_method = data === :ETOPO5 ? identity : unpack
        )
    )
    return nothing
end


"""
    Z, lats, lons = ETOPO.load()
    Z, lats, lons = ETOPO.load(:ETOPO5)
    Z, lats, lons = ETOPO.load(:ETOPO2)
    Z, lats, lons = ETOPO.load(:bedrock)
    Z, lats, lons = ETOPO.load(:ice)

Returns the fine resolution topography from ETOPO, as elevations `Z[i, j]`
(in meters, positive up) at longitude `lons[i]` and latitude `lats[j]`
(latitudes from south to north).

The default, `:ETOPO5`, is the 5-arc-minute ETOPO5 model, the fastest to
download and to bin onto a grid. `:ETOPO2` is the 2-arc-minute ETOPO2v2
model, and `:bedrock` and `:ice` are the 1-arc-minute ETOPO1 variants.

Requires `using Distances, NCDatasets` so that the `AIBECSETOPOExt`
extension is activated.
"""
function load(args...; kwargs...)
    msg = """
        AIBECS.ETOPO.load requires `using Distances, NCDatasets`.
        Add them to your environment, then retry.
    """
    error(msg)
end

citation(data = :ETOPO5) = data === :ETOPO5 ? citation_ETOPO5() :
    data === :ETOPO2 ? citation_ETOPO2() : citation_ETOPO1()
bibkey(data = :ETOPO5) = data === :ETOPO5 ? "NGDC_1993" :
    data === :ETOPO2 ? "NGDC_2006" : "Amante_Eakins_2009"
citation_ETOPO2() = "National Geophysical Data Center, 2006. 2-minute Gridded Global Relief Data (ETOPO2) v2. National Geophysical Data Center, NOAA. doi:10.7289/V5J1012Q [access date]."
citation_ETOPO5() = "National Geophysical Data Center, 1993. 5-minute Gridded Global Relief Data (ETOPO5). National Geophysical Data Center, NOAA. doi:10.7289/V5D798BF [access date]."
citation_ETOPO1() = "Amante, C. and B.W. Eakins, 2009. ETOPO1 1 Arc-Minute Global Relief Model: Procedures, Data Sources and Analysis. NOAA Technical Memorandum NESDIS NGDC-24. National Geophysical Data Center, NOAA. doi:10.7289/V5C8276M [access date]."

"""
    bintopo(Z, lat, lon, grd)

Bins the depths `Z` into at locations `(lat,lon)` onto `grd`.
To be used with the ETOPO dataset to dertermine the amount of subgrid topography in each box area
"""
function bintopo(Z::AbstractArray{T, 2}, lats, lons, grd) where {T}
    bin3D = zeros(size(grd))
    # Use the top edge to invert the functions lon[i], lat[j], and depth[k]
    # I.e., to find the index in grd for a given lon, lat, depth
    edepth = ustrip.(grd.depth .+ 0.5grd.δdepth)
    elon = ustrip.(grd.lon .+ 0.5grd.δlon)
    elat = ustrip.(grd.lat .+ 0.5grd.δlat)
    kmax = dropdims(count(iswet(grd), dims = 3), dims = 3)
    for (j, lat) in enumerate(lats)
        jgrd = searchsortedfirst(elat, lat)
        for (i, lon) in enumerate(lons)
            igrd = searchsortedfirst(elon, mod(lon, 360))
            kmax[jgrd, igrd] == 0 && continue
            kgrd = searchsortedfirst(view(edepth, 1:(kmax[jgrd, igrd] - 1)), -Z[i, j])
            bin3D[jgrd, igrd, kgrd] += 1
        end
    end
    return bin3D
end

"""
    fractiontopo(grd; data = :ETOPO5)

Returns the fraction of subgrid sediments in each wet box of grd.

The `data` keyword selects the ETOPO dataset to bin (see [`ETOPO.load`](@ref)).
The default, ETOPO5, is the fastest; pass `data = :ETOPO2` or
`data = :bedrock` (ETOPO1) for a finer source.

Requires `using Distances, NCDatasets` so that the `AIBECSETOPOExt`
extension is activated. Note that (i) points located above sea level
are counted in the top layer, and (ii) points located in a dry box or
below are counted in the deepest wet box.
"""
function fractiontopo end
# Pure-math helper: takes the binned ETOPO array and returns the fraction
# per wet box. No NCDatasets/Distances dependency, so it stays in main.
fractiontopo(bin3D, grd) = vectorize(bin3D ./ repeat(sum(bin3D, dims = 3), outer = (1, 1, size(grd)[3])), grd)
export fractiontopo

"""
    roughnesstopo(grd; data = :ETOPO5)

Estimates topographic roughness from ETOPO.

The `data` keyword selects the ETOPO dataset to use (see [`ETOPO.load`](@ref)).
The default, ETOPO5, is the fastest; pass `data = :ETOPO2` or
`data = :bedrock` (ETOPO1) for a finer source. Note that the roughness
estimate depends on the resolution of the source dataset.

Requires `using Distances, NCDatasets` so that the `AIBECSETOPOExt`
extension is activated.
"""
function roughnesstopo end

function sumroughness(A::AbstractArray{T, 2}, Z, lats, lons, grd) where {T}
    roughness = zeros(size(grd))
    edepth = ustrip.(grd.depth .+ 0.5grd.δdepth)
    elon = ustrip.(grd.lon .+ 0.5grd.δlon)
    elat = ustrip.(grd.lat .+ 0.5grd.δlat)
    kmax = dropdims(count(iswet(grd), dims = 3), dims = 3)
    for (j, lat) in enumerate(lats)
        jgrd = searchsortedfirst(elat, lat)
        for (i, lon) in enumerate(lons)
            igrd = searchsortedfirst(elon, mod(lon, 360))
            kmax[jgrd, igrd] == 0 && continue
            kgrd = searchsortedfirst(view(edepth, 1:(kmax[jgrd, igrd] - 1)), -Z[i, j])
            roughness[jgrd, igrd, kgrd] += A[i, j]
        end
    end
    return roughness[iswet(grd)]
end

end # module
