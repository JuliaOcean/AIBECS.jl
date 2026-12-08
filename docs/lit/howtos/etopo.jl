#---------------------------------------------------------
# # [Subgrid topography from ETOPO](@id etopo)
#---------------------------------------------------------

# This how-to shows how to obtain subgrid-scale seafloor information
# from the [ETOPO](https://www.ncei.noaa.gov/products/etopo-global-relief-model)
# global relief models and bin it onto an AIBECS grid.
# Two diagnostics are exposed:
#
# - `fractiontopo` — fraction of subgrid sediment in each wet box,
# - `roughnesstopo` — proxy for topographic roughness.

# Three resolutions are available (the number in the name is the grid
# spacing in arc-minutes):
#
# - `:ETOPO5` (default) — 5-arc-minute ETOPO5, about 19 MB to download,
# - `:ETOPO2` — 2-arc-minute ETOPO2v2, about 89 MB, with 6 times more points,
# - `:bedrock` and `:ice` — 1-arc-minute ETOPO1, about 400 MB each, with
#   25 times more points.
#
# The default ETOPO5 is the fastest to download and to bin, and is plenty
# for a grid as coarse as OCIM2's 2°×2°. To use a finer source, pass it
# to `ETOPO.load` (e.g. `ETOPO.load(:ETOPO2)`) or through the `data`
# keyword of the helpers (e.g. `ETOPO.fractiontopo(grd; data = :bedrock)`).

# Loading the ETOPO data requires `Distances` and `NCDatasets` so the
# `AIBECSETOPOExt` extension activates.

using AIBECS
using Plots
using Distances
using NCDatasets
using JLD2 # required by `OCIM2.load`

# ## Load ETOPO and the target grid

grd, _ = OCIM2.load()
Z, lats, lons = ETOPO.load()                 # ETOPO5 by default

# ## Fraction of sediment per box

f = ETOPO.fractiontopo(grd)
plothorizontalslice(f, grd, depth = 3000u"m", color = :viridis)

# Cells with `f > 0` at depth `z` correspond to grid boxes whose subgrid
# topography pokes above `z`.

# ## Roughness proxy

r = ETOPO.roughnesstopo(grd)
plothorizontalslice(r, grd, depth = 3000u"m", color = :inferno)

# Higher values flag boxes overlapping the seafloor with significant
# elevation variability — useful when parameterising boundary fluxes
# (e.g. sediment release) or interior mixing.
