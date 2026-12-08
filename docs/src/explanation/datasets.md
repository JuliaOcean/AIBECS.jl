# Datasets

AIBECS.jl ships a handful of small pedagogical circulations *inside* the
package (built from scratch in pure Julia, no download needed) and downloads
larger data products on demand: ocean circulation matrices, dust deposition
fields, topography, and a few others. This page catalogs everything the
package can build or fetch.

## Why downloads are deferred to first use

The downloaded datasets are large (the OCIM2 transport matrices are ~29 MB
each, OCIM2_48L is ~554 MB, ETOPO1 is ~400 MB compressed), and bundling them
would bloat every install for users who only need a subset. AIBECS instead
uses [DataDeps.jl](https://github.com/oxinabox/DataDeps.jl) to declare each
dataset as a *data dependency*: a named record with a URL, a checksum, and
a citation.

The first time you call e.g. `OCIM2.load()`, DataDeps:

1. Checks the local DataDeps cache (`~/.julia/datadeps/AIBECS-OCIM2_CTL_He/` by default) for a copy.
2. If absent, prompts you to accept the licence and citation (auto-accepted on CI when `ENV["DATADEPS_ALWAYS_ACCEPT"] = true`), then downloads the file from the source listed below.
3. Verifies the recorded checksum, refusing to use a corrupted file.
4. Caches the file so subsequent loads are instant and offline-friendly.

This pattern (described in [White et al., 2019](https://doi.org/10.5334/jors.244))
is the same mechanism used by `MLDatasets.jl`, `WordNet.jl`, and other
data-heavy Julia packages. The benefit for AIBECS users: the package stays
small and pure-code, the data lives at a stable URL with a citation, and any
change to the upstream file is caught by the checksum mismatch instead of
silently changing model output.

The toy / pedagogical circulations are different: they are built in memory
from a few constants and the helpers in `CirculationGeneration.jl`, so they
add no install-time cost and need no network access.

## Ocean circulations

### Built from scratch (bundled in AIBECS)

These pedagogical circulations are constructed each time `Module.load()` is
called, using `OceanGrids` plus the `T_advection` / `T_diffusion` helpers in
[src/CirculationGeneration.jl](https://github.com/JuliaOcean/AIBECS.jl/blob/main/src/CirculationGeneration.jl). Nothing is
downloaded or cached.

| Module | Layout | Grid size | Citation | Source | Size (MB) |
|---|---|---|---|---|---|
| `TwoBoxModel` | surface + deep | 1×1×2 | [Sarmiento & Gruber (2006)](https://press.princeton.edu/books/hardcover/9780691017075/ocean-biogeochemical-dynamics) | bundled | 0 |
| `Archer_etal_2000` | 3-box (HL surface, LL surface, deep) on a 6-cell grid | 2×1×3 | [Archer et al. (2000)](https://doi.org/10.1029/1999GB001216) | bundled | 0 |
| `Primeau_2x2x2` | shoebox (5 wet boxes, 3 dry) | 2×2×2 | [Primeau, Intro2TransportOperators](https://github.com/fprimeau/BIOGEOCHEM_TEACHING/blob/master/Intro2TransportOperators.ipynb) | bundled | 0 |
| `Haine_and_Hall_2025` | 9-box (3 latitudes × 3 depths) | 3×1×3 | [Haine & Hall (2002)](https://doi.org/10.1175/1520-0485(2002)032%3C1932:AGTTWM%3E2.0.CO;2); [Haine et al. (2025)](https://doi.org/10.1029/2024MS004637) | bundled | 0 |

### Downloaded (data-based circulations)

Five families of transport matrices and grids are available. All files are
JLD2 (or `.tar.gz` for OCIM2_48L) generated from the upstream MATLAB
distributions by [briochemc/OceanCirculations](https://github.com/briochemc/OceanCirculations).

| Module | Variant | Grid size | Citation | Source | Size (MB) |
|---|---|---|---|---|---|
| `OCIM0` | (single) | 180×90×24 | [DeVries & Primeau (2011)](https://doi.org/10.1175/JPO-D-10-05011.1); [Primeau et al. (2013)](https://doi.org/10.1002/jgrc.20181) | [link](https://zenodo.org/records/19944573/files/OCIM0.1.jld2) | 11 |
| `OCIM1` | CTL | 180×91×24 | [DeVries (2014)](https://doi.org/10.1002/2013GB004739) | [link](https://zenodo.org/records/19944597/files/OCIM1_CTL.jld2) | 28 |
| `OCIM2` | CTL_He (default) | 180×91×24 | [DeVries & Holzer (2019)](https://doi.org/10.1029/2018JC014716) | [link](https://zenodo.org/records/19949125/files/OCIM2_CTL_He.jld2) | 29 |
| `OCIM2` | CTL_noHe | 180×91×24 | [DeVries & Holzer (2019)](https://doi.org/10.1029/2018JC014716) | [link](https://zenodo.org/records/19949125/files/OCIM2_CTL_noHe.jld2) | 29 |
| `OCIM2` | KiHIGH_He | 180×91×24 | [DeVries & Holzer (2019)](https://doi.org/10.1029/2018JC014716) | [link](https://zenodo.org/records/19949125/files/OCIM2_KiHIGH_He.jld2) | 29 |
| `OCIM2` | KiHIGH_noHe | 180×91×24 | [DeVries & Holzer (2019)](https://doi.org/10.1029/2018JC014716) | [link](https://zenodo.org/records/19949125/files/OCIM2_KiHIGH_noHe.jld2) | 28 |
| `OCIM2` | KiLOW_He | 180×91×24 | [DeVries & Holzer (2019)](https://doi.org/10.1029/2018JC014716) | [link](https://zenodo.org/records/19949125/files/OCIM2_KiLOW_He.jld2) | 29 |
| `OCIM2` | KiLOW_noHe | 180×91×24 | [DeVries & Holzer (2019)](https://doi.org/10.1029/2018JC014716) | [link](https://zenodo.org/records/19949125/files/OCIM2_KiLOW_noHe.jld2) | 29 |
| `OCIM2` | KvHIGH_He | 180×91×24 | [DeVries & Holzer (2019)](https://doi.org/10.1029/2018JC014716) | [link](https://zenodo.org/records/19949125/files/OCIM2_KvHIGH_He.jld2) | 29 |
| `OCIM2` | KvHIGH_KiHIGH_noHe | 180×91×24 | [DeVries & Holzer (2019)](https://doi.org/10.1029/2018JC014716) | [link](https://zenodo.org/records/19949125/files/OCIM2_KvHIGH_KiHIGH_noHe.jld2) | 28 |
| `OCIM2` | KvHIGH_KiLOW_He | 180×91×24 | [DeVries & Holzer (2019)](https://doi.org/10.1029/2018JC014716) | [link](https://zenodo.org/records/19949125/files/OCIM2_KvHIGH_KiLOW_He.jld2) | 29 |
| `OCIM2` | KvHIGH_KiLOW_noHe | 180×91×24 | [DeVries & Holzer (2019)](https://doi.org/10.1029/2018JC014716) | [link](https://zenodo.org/records/19949125/files/OCIM2_KvHIGH_KiLOW_noHe.jld2) | 29 |
| `OCIM2` | KvHIGH_noHe | 180×91×24 | [DeVries & Holzer (2019)](https://doi.org/10.1029/2018JC014716) | [link](https://zenodo.org/records/19949125/files/OCIM2_KvHIGH_noHe.jld2) | 29 |
| `OCIM2_48L` | base | 180×91×48 | [Holzer, DeVries & de Lavergne (2021)](https://doi.org/10.1038/s41467-021-24648-x) | [link](https://zenodo.org/records/19944665/files/OCIM2_48L_base.tar.gz) | 554 |
| `OCCA` | (single) | 180×80×10 | [Forget (2010)](https://doi.org/10.1175/2009JPO4043.1) | [link](https://zenodo.org/records/19944605/files/OCCA.jld2) | 5 |

Loading any OCIM matrix requires `using JLD2` (which activates the
`AIBECSJLD2Ext` extension); loading `OCIM2_48L` additionally requires
`using MAT, NCDatasets`.

## Other datasets

Aeolian deposition, topography, river discharge, groundwater discharge, and
the AWESOME-OCIM toolbox. These are hosted by their original maintainers
(except Chien, which lives on Zenodo).

| Module | Variant | What it is | Citation | Source | Size (MB) |
|---|---|---|---|---|---|
| `AeolianSources` | Chien (default) | 2°×2° seasonal aerosol deposition (fires, biofuels, dust, sea salt, biogenics, volcanoes, fossil fuels) | [Chien et al. (2016)](https://doi.org/10.1002/2015GB005334) | [link](https://zenodo.org/records/17869479/files/post.aerosols.2x2.seasonal.nc) | 1 |
| `AeolianSources` | Kok | annual dust deposition by source region (DustCOMM) | [Kok et al. (2021)](https://doi.org/10.5194/acp-21-8169-2021) | [link](https://research.aos.ucla.edu/dustcomm/K21b/DustCOMM_source_region_wetdep_annual_PM20_abs.nc) | 6 |
| `ETOPO` | ETOPO5 (default) | 5-arc-min global relief (uncompressed binary) | [NGDC (1993)](https://doi.org/10.7289/V5D798BF) | [link](https://www.ngdc.noaa.gov/mgg/global/relief/ETOPO5/TOPO/ETOPO5/ETOPO5.DAT) | 19 |
| `ETOPO` | ETOPO2 | 2-arc-min global relief, ETOPO2v2c (zipped NetCDF) | [NGDC (2006)](https://doi.org/10.7289/V5J1012Q) | [link](https://www.ngdc.noaa.gov/mgg/global/relief/ETOPO2/ETOPO2v2-2006/ETOPO2v2c/netCDF/ETOPO2v2c_f4_netCDF.zip) | 89 |
| `ETOPO` | bedrock | 1-arc-min global relief, bedrock surface (compressed) | [Amante & Eakins (2009)](https://doi.org/10.7289/V5C8276M) | [link](https://www.ngdc.noaa.gov/mgg/global/relief/ETOPO1/data/bedrock/grid_registered/netcdf/ETOPO1_Bed_g_gdal.grd.gz) | 402 |
| `ETOPO` | ice | 1-arc-min global relief, ice-surface (compressed) | [Amante & Eakins (2009)](https://doi.org/10.7289/V5C8276M) | [link](https://www.ngdc.noaa.gov/mgg/global/relief/ETOPO1/data/ice_surface/grid_registered/netcdf/ETOPO1_Ice_g_gdal.grd.gz) | 395 |
| `GroundWaters` | (single) | coastal fresh-groundwater discharge shapefile | [Luijendijk et al. (2020)](https://doi.org/10.1038/s41467-020-15064-8); [PANGAEA dataset](https://doi.org/10.1594/PANGAEA.907641) | [link](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-020-15064-8/MediaObjects/41467_2020_15064_MOESM8_ESM.zip) | 32 |
| `AO` | master | AWESOME-OCIM MATLAB toolbox (source archive) | [John et al. (2020)](https://doi.org/10.1016/j.chemgeo.2019.119403) | [link](https://github.com/hengdiliang/AWESOME-OCIM/archive/refs/heads/master.zip) | 123 |

Loading these typically requires the matching extension dependencies:
`AeolianSources` needs `NCDatasets`, `ETOPO` needs `Distances, NCDatasets`,
`GroundWaters` needs `Shapefile, DataFrames`.

## Cache layout

DataDeps stores files under `~/.julia/datadeps/<DataDepName>/` by default.
You can override the location by setting `ENV["DATADEPS_LOAD_PATH"]` before
loading AIBECS. The DataDep names this package registers are:

- `AIBECS-OCIM0.1`, `AIBECS-OCIM1_CTL`, `AIBECS-OCIM2_<variant>` (one per OCIM2 variant), `AIBECS-OCIM2_48L`, `AIBECS-OCCA`
- `AIBECS-Chien_etal_2016`, `AIBECS-Kok_etal_2021`
- `ETOPO_ETOPO5`, `ETOPO_ETOPO2`, `ETOPO_bedrock`, `ETOPO_ice`
- `groundwater_discharge`
- `AWESOME-OCIM`

To force a re-download (e.g. after a checksum mismatch or to test a URL
change), delete the corresponding directory and call `Module.load()` again.

## AWESOME OCIM toolbox

The [AWESOME OCIM (AO)](https://github.com/hengdiliang/AWESOME-OCIM) is a
MATLAB toolbox by John, Liang, Weber, DeVries, Primeau, Moore, Holzer, and
Mahowald (2020) that bundles the OCIM1 transport matrix alongside auxiliary
GEOTRACES, WOA, and Weber–John datasets. AIBECS does not expose AO contents
directly but can fetch and unpack the toolbox so you can browse the files
yourself:

```julia
using AIBECS
AO_path = AO.download_and_unpack()
# AO_path/OCIM1/  — MATLAB transport matrices and grid info
# AO_path/data/   — bundled observational fields (GEOTRACES, WOA, Weber–John)
# AO_path/util/   — MATLAB helper scripts
```

See the [`AO`](@ref) docstring for the citation. The toolbox is distributed
as a GitHub archive zip, so downloads depend on GitHub's availability;
mirror it to your own storage if you plan heavy use.
