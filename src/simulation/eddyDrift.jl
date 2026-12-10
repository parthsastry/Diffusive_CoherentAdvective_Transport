using Oceananigans
using Oceananigans.Units: kilometers, minutes, hours, days, seconds
using Printf
using Statistics
using CUDA

"""
    eddyDrift.jl

An idealized, continuously stratified beta-plane experiment for the
thickness-tracer trapping velocity diagnostics.

    C_trap(z) = <h' u' theta'> / <h' theta'>.

`h` is the thickness field of an isopycnal layer represented on the z grid:
`h = ∂z/∂b`. The artificial tracer `theta` is a passive
origin tracer, representing the meridional position of the water parcel.

The angular brackets denote a temporal average, the time period of which is
currently a tunable parameter.

Primes denote anomalies from the mean state of the water.

The JLD2 output contains these anomalies, the layer thickness,
and the eddy propagation velocity estimated from the position of the
eddy.

Run from the repository root (GPU node; see src/slurm/eddy_drift_sim.sbatch):

    julia --project=src/simulation src/simulation/eddyDrift.jl

Output (fields.jld2, turbulentFields.jld2) is written to
\$EDDYDIFF_SIM_OUT, default <repo>/data/simulation/. fields.jld2 is used for
Fig. 5 (src/figures/fig5_eddy_drift.jl).
"""

const OUTPUT_DIR = get(ENV, "EDDYDIFF_SIM_OUT",
                       joinpath(@__DIR__, "..", "..", "data", "simulation"));
mkpath(OUTPUT_DIR);

const Nx, Ny, Nz = 512, 256, 64;
const Lx, Ly, Lz = 2560kilometers, 1280kilometers, 2kilometers;
const δ = Lx / Lz;

# =============================== #
#      Background parameters      #
# =============================== #

const g = 9.807;                   # m s⁻² gravity
const ρ₀ = 1020.5;                 # kg m⁻³ reference surface density
const N² = 2.0e-5;                 # s⁻² background stratification

coriolis = BetaPlane(rotation_rate = 7.292115e-5, latitude = 18.0)

f₀ = coriolis.f₀;

# =============================== #
#        Eddy parameters          #
# =============================== #

const L = 75kilometers; # Half-eddy length scale
const H = 500;          # Half-eddy depth scales

# Eddy amplitude at center (roughly maximum possible for non-negative center surface buoyancy)
# N̄² - 2gη/H² > 0 for stable stratification in center
const η = 0.1;                     # m

const P₀ = ρ₀*g*η;                 # reference pressure

const x₀, y₀ = 0.75Lx, 0.6Ly;        # Eddy center

grid = RectilinearGrid(
    GPU();
    size = (Nx, Ny, Nz),
    x = (0, Lx),
    y = (0, Ly),
    z = (-Lz, 0),
    topology = (Periodic, Periodic, Bounded)
)
    
function initial_conditions(x, y, z)
    dx = x - x₀;
    dy = y - y₀;
    rnorm = sqrt(dx^2 + dy^2) / L;
    znorm = z / H;

    χ = exp((-rnorm^2) + (-znorm^2)); # 3D Gaussian
    P = P₀ * χ;                          # pressure field
    ϕ = angle(dx + im*dy);              # azimuthal angle

    # Mahdinia vortex

    Vᵩ = f₀ * rnorm * L / 2 * (-1 + sqrt.(1 - 8 * P /(ρ₀ * f₀^2 * L^2))); # azimuthal velocity
    b_anom = -2 * P * znorm^2 / (ρ₀ * z); # buoyancy anomaly field

    u = -real(Vᵩ * sin(ϕ));
    v = real(Vᵩ * cos(ϕ));

    b = -g + N² * z + b_anom;

    return u, v, b
end

# =============================== #
#    Forcing terms @ boundary     #
# =============================== #

# damping timescale (taken from maximum time step - τ = 20Δt)
const tau = 20minutes;
const damp_rate = 1/tau;

const Lx_sponge = 0.05*Lx;          # sponge layer distance from boundary
const Ly_sponge = 0.05*Ly;          # sponge layer distance from boundary
const Lz_sponge = 0.9*Lz;           # sponge layer depth

const Lwidth_sponge = 0.01*Lx;      # sponge layer horizontal width
const Zwidth_sponge = 0.01*Lz;      # sponge layer z width

@inline mask_2D(x, y, z) = 0.5 .* (tanh.((x .- Lx_sponge) ./ Lwidth_sponge) .- tanh.((x .- (Lx - Lx_sponge)) ./ Lwidth_sponge)) .* 0.5 .* (tanh.((y .- Ly_sponge) ./ Lwidth_sponge) .- tanh.((y .- (Ly - Ly_sponge)) ./ Lwidth_sponge));
@inline mask_Z(x, y, z) = 0.5 .* (tanh.((z .+ Lz_sponge) ./ Zwidth_sponge) .- tanh.((z .- Lz_sponge) ./ Zwidth_sponge));
@inline mask_net(x, y, z) = 1 - mask_2D(x, y, z) .* mask_Z(x, y, z);

const target_uvw = 0.0;                         # m s⁻¹
@inline target_b(x, y, z, t) = -g + N² * z;

uvw_sponge = Relaxation(
    rate = damp_rate,
    mask = mask_net,
    target = target_uvw
);
b_sponge = Relaxation(
    rate = damp_rate,
    mask = mask_net,
    target = target_b
);

# ================================= #
#         Turbulent Closure         #
# ================================= #

# Anisotropic Diffusivity

const κₕ = 2.0;            # m² s⁻¹ horizontal diffusivity
const νₕ = 2.0;            # m² s⁻¹ horizontal viscosity
const κᵥ = (1.0/δ) * κₕ * 0.001;  # m² s⁻¹ vertical diffusivity
const νᵥ = (1.0/δ) * νₕ * 0.001;  # m² s⁻¹ vertical viscosity

horizontal_diff_closure = HorizontalScalarDiffusivity(
    ν = νₕ,
    κ = κₕ
);
vertical_diff_closure = VerticalScalarDiffusivity(
    VerticallyImplicitTimeDiscretization(),
    ν = νᵥ,
    κ = κᵥ
);

closure = (
    horizontal_diff_closure,
    vertical_diff_closure
);

model = HydrostaticFreeSurfaceModel(grid;
    momentum_advection = WENO(order = 5),
    tracer_advection = WENO(order = 5),
    timestepper = :QuasiAdamsBashforth2,
    coriolis = coriolis,
    forcing = (u = uvw_sponge, v = uvw_sponge, b = b_sponge),
    buoyancy = BuoyancyTracer(),
    tracers = (:b, :θx, :θy),
    closure = closure,
    free_surface = ImplicitFreeSurface()
);

u_initial(x, y, z) = initial_conditions(x, y, z)[1];
v_initial(x, y, z) = initial_conditions(x, y, z)[2];
b_initial(x, y, z) = initial_conditions(x, y, z)[3];
θx_initial(x, y, z) = x;
θy_initial(x, y, z) = y;

set!(model, u = u_initial, v = v_initial, b = b_initial, θx = θx_initial, θy = θy_initial);

const stop_time = 360days;

simulation = Simulation(model, Δt = 10seconds, stop_time = stop_time);
wizard = TimeStepWizard(
    cfl = 0.3,
    max_change = 1.2,
    max_Δt = 2minutes
);
simulation.callbacks[:wizard] = Callback(wizard, IterationInterval(10));

function progress(simulation)
    u, v, w = simulation.model.velocities

    @info @sprintf("i: %04d, t: %s, Δt: %s, umax = (%.1e, %.1e, %.1e) m s⁻¹, wall time: %s",
                   iteration(simulation),
                   prettytime(simulation),
                   prettytime(simulation.Δt),
                   maximum(abs, u), maximum(abs, v), maximum(abs, w),
                   prettytime(simulation.run_wall_time))

    return nothing
end

add_callback!(simulation, progress, IterationInterval(20));

const output_interval = 2hours;

u, v, w = model.velocities;
b = model.tracers.b;
θx = model.tracers.θx;
θy = model.tracers.θy;
SSH = model.free_surface.displacement;

# Thickness field of the isopycnal layer represented on the z grid: h = ∂z/∂b
h = @at((Center, Center, Center), (1 / ∂z(b)));

simulation.output_writers[:fields] = JLD2Writer(
    model,
    (; b = b,
       θx = θx,
       θy = θy,
       u = u,
       v = v,
       w = w,
       SSH = SSH,
       h = h);
    filename = joinpath(OUTPUT_DIR, "fields.jld2"),
    schedule = TimeInterval(output_interval),
    overwrite_files = true,
    with_halos = false,
)

# Pre-allocate coordinates as operational fields
X = CenterField(grid)
Y = CenterField(grid)
Z = CenterField(grid)

# Use identity functions to populate them with their respective spatial locations
set!(X, (x, y, z) -> x)
set!(Y, (x, y, z) -> y)
set!(Z, (x, y, z) -> z)

hPrime = h - 1 / N²;
bPrime = b + g - N² * Z;
θxPrime = θx - X;
θyPrime = θy - Y;

huθx = @at((Center, Center, Center), hPrime * u * θxPrime);
huθy = @at((Center, Center, Center), hPrime * u * θyPrime);
hvθx = @at((Center, Center, Center), hPrime * v * θxPrime);
hvθy = @at((Center, Center, Center), hPrime * v * θyPrime);
hθx = @at((Center, Center, Center), hPrime * θxPrime);
hθy = @at((Center, Center, Center), hPrime * θyPrime);

simulation.output_writers[:turbulent_fields] = JLD2Writer(
    model,
    (; huθx = huθx, huθy = huθy, hvθx = hvθx, hvθy = hvθy, hθx = hθx, hθy = hθy);
    filename = joinpath(OUTPUT_DIR, "turbulentFields.jld2"),
    schedule = TimeInterval(output_interval),
    overwrite_files = true,
    with_halos = false,
)

run!(simulation)
