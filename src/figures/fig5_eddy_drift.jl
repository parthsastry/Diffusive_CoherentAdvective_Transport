using CairoMakie
using Oceananigans
using Oceananigans.Units

using Statistics

"""
    fig5_eddy_drift.jl

Fig. 5 - idealised eddy drifting on a beta plane, at t = 300 days
(output frame 3601 of `fields.jld2`, written by src/simulation/eddyDrift.jl).

Rows: (1) sea-surface height with the eddy-centre track and the
eta = 0.02 m contour; (2) surface anomalies of the two origin tracers
theta' (x position) and phi' (y position); (3) depth-integrated tracer
change, coarse-grained over 16 x 16 grid cells (80 km).

Run from the repository root with:

    julia --project=src/simulation src/figures/fig5_eddy_drift.jl [fields.jld2] [output.png]

Defaults: data/simulation/fields.jld2 -> fig/paper/Fig5_eddy_drift.png
"""

const REPO = normpath(joinpath(@__DIR__, "..", ".."));
fields_path = length(ARGS) >= 1 ? ARGS[1] :
    joinpath(get(ENV, "EDDYDIFF_DATA", joinpath(REPO, "data")), "simulation", "fields.jld2");
output_path = length(ARGS) >= 2 ? ARGS[2] :
    joinpath(get(ENV, "EDDYDIFF_FIG", joinpath(REPO, "fig", "paper")), "Fig5_eddy_drift.png");
mkpath(dirname(output_path));

const FRAME = 3601;   # t = 300 days (output every 2 h)
const LZ = 2000.0;    # domain depth (m), as in eddyDrift.jl
const ETA_CONTOUR = [0.02];  # SSH contour (m) shown in every panel
fields = FieldDataset(fields_path, backend=OnDisk());

SSH = fields.SSH;
xSSH, ySSH = nodes(SSH);
xSSH = xSSH ./ 1e3; ySSH = ySSH ./ 1e3;

# Time series of SSH maximum position
container = [findmax(SSH[i]) for i in 2:length(SSH)];
maxSSH = [container[i][1] for i in 1:length(container)];
maxSSHidx = [container[i][2] for i in 1:length(container)];
eddyPos = [(xSSH[maxSSHidx[i][1]], ySSH[maxSSHidx[i][2]]) for i in 1:length(maxSSHidx)];

θx = interior(fields.θx[FRAME], :, :, :);
θy = interior(fields.θy[FRAME], :, :, :);
Nx, Ny, Nz = size(θx);
Δz = LZ / Nz;         # uniform vertical spacing (31.25 m for Nz = 64)

θxAnom = θx .- (xSSH .* ones(Nx, Ny, Nz) .* 1E3);
θyAnom = θy .- (ySSH' .* ones(Nx, Ny, Nz) .* 1E3);

θxChange = sum(θxAnom, dims=3) .* Δz;
θyChange = sum(θyAnom, dims=3) .* Δz;

SSH = interior(fields.SSH[FRAME], :, :);

blockSize = 16;
coarse_θxChange = dropdims(mean(reshape(θxChange[:, :, 1], blockSize, Nx ÷ blockSize, blockSize, Ny ÷ blockSize), dims=(1, 3)), dims=(1, 3));
coarse_θyChange = dropdims(mean(reshape(θyChange[:, :, 1], blockSize, Nx ÷ blockSize, blockSize, Ny ÷ blockSize), dims=(1, 3)), dims=(1, 3));

fig = Figure(size=(2600, 2800));

gSSH = fig[1,1] = GridLayout();
gSurf = fig[2, 1] = GridLayout();
gCoarse = fig[3, 1] = GridLayout();

axSSH = Axis(
    gSSH[1, 1], xlabel=L"$x$ (km)", ylabel=L"$y$ (km)",
    aspect=DataAspect(), title = L"Sea Surface Height $\eta$ (m)",
    xlabelsize=50, ylabelsize=50, titlesize=50, yticklabelsize=50, xticklabelsize=50
);
axθx = Axis(
    gSurf[1, 1], xlabel=L"$x$ (km)", ylabel=L"$y$ (km)",
    aspect=DataAspect(), title = L"Surface Tracer Anomaly $\theta^\prime$",
    xlabelsize=50, ylabelsize=50, titlesize=50, yticklabelsize=50, xticklabelsize=50
);
axθy = Axis(
    gSurf[1,2], xlabel=L"$x$ (km)", ylabel=L"$y$ (km)",
    aspect=DataAspect(), title = L"Surface Tracer Anomaly $\phi^\prime$",
    xlabelsize=50, ylabelsize=50, titlesize=50, yticklabelsize=50, xticklabelsize=50
);

maxValθ = maximum(abs, coarse_θxChange[16:27, 2:13, 1]);
maxValϕ = maximum(abs, coarse_θyChange[16:27, 2:13, 1]);
maxColor = maximum(abs, [maxValθ, maxValϕ]);

axCoarseθx = Axis(
    gCoarse[1, 1], xlabel=L"$x$ (km)", ylabel=L"$y$ (km)",
    aspect=DataAspect(), title = L"Coarsened Integrated Tracer $\theta$ Change",
    xlabelsize=50, ylabelsize=50, titlesize=50, yticklabelsize=50, xticklabelsize=50
);
axCoarseθy = Axis(
    gCoarse[1, 2], xlabel=L"$x$ (km)", ylabel=L"$y$ (km)",
    aspect=DataAspect(), title = L"Coarsened Integrated Tracer $\phi$ Change",
    xlabelsize=50, ylabelsize=50, titlesize=50, yticklabelsize=50, xticklabelsize=50
);

# SSH
hm = heatmap!(axSSH, xSSH, ySSH, SSH, colormap = :balance, colorrange = (-0.1, 0.1));
Colorbar(gSSH[1,2], hm, label = L"$\eta (x, y)$ (m)", labelsize=50, ticklabelsize=50, vertical=true, height=700);
scatter!(axSSH, eddyPos[1:FRAME], color=:black);
contour!(axSSH, xSSH, ySSH, SSH; color=:black, levels = ETA_CONTOUR);
xlims!(axSSH, 1330, 2130);
ylims!(axSSH, 150, 950);

# Surface Anomalies
hm = heatmap!(axθx, xSSH, ySSH, θxAnom[:, :, Nz] ./ 1000, colormap = :vik, colorrange = (-1000, 1000));
Colorbar(gSurf[1, 1][1, 2], hm, label = L"$\theta^\prime (x, y)$",
    labelsize=50, ticklabelsize=50, vertical=true, height=700);
scatter!(axθx, eddyPos[1:FRAME], color=:black);
contour!(axθx, xSSH, ySSH, SSH; color=:black, levels = ETA_CONTOUR);
xlims!(axθx, 1330, 2130);
ylims!(axθx, 150, 950);

hm = heatmap!(axθy, xSSH, ySSH, θyAnom[:, :, Nz] ./ 1000, colormap = :vik, colorrange = (-1000, 1000));
Colorbar(gSurf[1, 2][1, 2], hm, label = L"$\phi^\prime (x, y)$",
    labelsize=50, ticklabelsize=50, vertical=true, height=700);
scatter!(axθy, eddyPos[1:FRAME], color=:black);
# scatter!(axθ, trackMidpoint, color=:white, marker=:star5, markersize=50);
contour!(axθy, xSSH, ySSH, SSH; color=:black, levels = ETA_CONTOUR);
xlims!(axθy, 1330, 2130);
ylims!(axθy, 150, 950);;

# Coarsened Tracer Changes
hm = heatmap!(axCoarseθx, xSSH[blockSize÷2:blockSize:end], ySSH[blockSize÷2:blockSize:end], coarse_θxChange,
    colormap = :vik, colorrange=(-maxColor, maxColor));
Colorbar(gCoarse[1, 1][1, 2], hm, label = L"$\Delta\int\theta (x, y) \, \mathrm{d}z$ (m)",
    labelsize=50, ticklabelsize=50, vertical=true, height=700);
scatter!(axCoarseθx, eddyPos[1:FRAME], color=:black);
# scatter!(axθ, trackMidpoint, color=:white, marker=:star5, markersize=50);
contour!(axCoarseθx, xSSH, ySSH, SSH; color=:black, levels = ETA_CONTOUR);
xlims!(axCoarseθx, 1330, 2130);
ylims!(axCoarseθx, 150, 950);

hm = heatmap!(axCoarseθy, xSSH[blockSize÷2:blockSize:end], ySSH[blockSize÷2:blockSize:end], coarse_θyChange,
    colormap = :vik, colorrange=(-maxColor, maxColor));
Colorbar(gCoarse[1, 2][1, 2], hm, label = L"$\Delta\int\phi (x, y)\, \mathrm{d}z$ (m)",
    labelsize=50, ticklabelsize=50, vertical=true, height=700);
scatter!(axCoarseθy, eddyPos[1:FRAME], color=:black);
# scatter!(axθ, trackMidpoint, color=:white, marker=:star5, markersize=50);
contour!(axCoarseθy, xSSH, ySSH, SSH; color=:black, levels = ETA_CONTOUR);
xlims!(axCoarseθy, 1330, 2130);
ylims!(axCoarseθy, 150, 950);;

save(output_path, fig)
println("Wrote ", output_path)