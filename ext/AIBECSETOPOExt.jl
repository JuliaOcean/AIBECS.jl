module AIBECSETOPOExt

using AIBECS
using AIBECS.ETOPO: ETOPO, register_ETOPO, citation, bibkey, DATA_FILE_NAME, bintopo, sumroughness
using DataDeps
using Distances: Haversine
using NCDatasets
using Unitful
using OceanGrids: iswet

function ETOPO.load(data = :ETOPO5)
    register_ETOPO(data)
    file = @datadep_str joinpath(string("ETOPO_", data), DATA_FILE_NAME[data])
    Z, lats, lons = data === :ETOPO5 ? read_ETOPO5(file) :
        data === :ETOPO2 ? read_ETOPO2(file) : read_ETOPO1(file)
    @info """You are about to use the ETOPO data set.
    If you use it for research, please cite:

    - $(citation(data))

    You can find the corresponding BibTeX entries in the CITATION.bib file
    at the root of the AIBECS.jl package repository.
    (Look for the "$(bibkey(data))" key.)
    """
    return Z, lats, lons
end

function read_ETOPO1(nc_file)
    Z, lats, lons, dims = Dataset(nc_file, "r") do ds
        dims = Tuple(ds["dimension"][:])
        ds["z"][:], range(ds["y_range"]..., length = dims[2]),
            range(ds["x_range"]..., length = dims[1]), dims
    end
    return reverse(reshape(Z, dims), dims = 2), lats, lons
end

# ETOPO2v2c is a COARDS NetCDF file with `z(y, x)` on a cell-centered
# 2-arc-minute grid: 10800 longitudes from 179°59′W to 179°59′E and 5400
# latitudes from 89°59′S to 89°59′N (already south to north).
function read_ETOPO2(nc_file)
    Z = Dataset(nc_file, "r") do ds
        ds["z"].var[:, :] # raw Float32 values (scale 1, offset 0, no missing data)
    end
    nlon, nlat = size(Z)
    lats = range(-90 + 1 / 60, 90 - 1 / 60, length = nlat)
    lons = range(-180 + 1 / 60, 180 - 1 / 60, length = nlon)
    return Z, lats, lons
end

# ETOPO5.DAT is a headerless stream of big-endian 16-bit integers
# (elevations in meters): 2160 latitude bands going south from 90°N to
# 89°55′S (there is no South Pole band), each holding 4320 values going
# east from 0° to 359°55′E.
function read_ETOPO5(dat_file)
    nlon, nlat = 4320, 2160
    filesize(dat_file) == 2 * nlon * nlat ||
        error("Unexpected size for $dat_file: got $(filesize(dat_file)) bytes, expected $(2 * nlon * nlat).")
    raw = Matrix{Int16}(undef, nlon, nlat)
    read!(dat_file, raw)
    Z = reverse(Int32.(ntoh.(raw)), dims = 2) # latitudes from south to north, like ETOPO1
    lats = range(-90 + 1 / 12, 90, length = nlat)
    lons = range(0, 360 - 1 / 12, length = nlon)
    return Z, lats, lons
end

function ETOPO.fractiontopo(grd; data = :ETOPO5)
    @warn "Binning ETOPO to grd. This may take a few seconds"
    Z, lats, lons = ETOPO.load(data)
    return ETOPO.fractiontopo(bintopo(Z, lats, lons, grd), grd)
end

function ETOPO.roughnesstopo(grd; data = :ETOPO5)
    @warn "Estimating roughness from ETOPO. This may take a few seconds"
    Z, lats, lons = ETOPO.load(data)
    R_earth = ustrip(u"m", 6371.0u"km")
    δlon = step(lons)
    δlat = step(lons)
    midlats = 0.5(lats[1:(end - 1)] + lats[2:end])
    midlons = 0.5(lons[1:(end - 1)] + lons[2:end])
    δxs = [Haversine(R_earth)((0.0, lat), (δlon, lat)) for lat in midlats]
    δy = Haversine(R_earth)((lons[1], 0.0), (lons[1], δlat))
    A_lon = abs.(diff(Z, dims = 1)) .* δy
    Z_lon = 0.5(Z[1:(end - 1), :] + Z[2:end, :])
    A_lat = abs.(diff(Z, dims = 2)) .* repeat(reshape(δxs, (1, length(δxs))), outer = (size(Z, 1), 1))
    Z_lat = 0.5(Z[:, 1:(end - 1)] + Z[:, 2:end])
    return sumroughness(A_lon, Z_lon, lats, midlons, grd) +
        sumroughness(A_lat, Z_lat, midlats, lons, grd)
end

end # module
