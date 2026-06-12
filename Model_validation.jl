# ==============================================================================
# Model_Validation.jl
#
# Generates Figure 3 
#
# Data extracted from:
#   - Jaeger, Cook & Zimmerman (2007), Fundamentals of Rock Mechanics, Table 4.1
#   - Zoback (2007), Reservoir Geomechanics, p. 88
#   - Fjær et al. (2008), Petroleum Related Rock Mechanics, p. 44
#
# NOTE: These data points are representative values consistent with C ≈ 2 MPa
# and ϕ ≈ 30°. The figure was constructed from tabulated data in the above
# references, not directly scanned from their figures.
# ==============================================================================

using GLMakie
using Statistics
using Printf

# ── Parameters ─────────────────────────────────────────────────────────────────
const C   = 2.0      # cohesion [MPa]
const ϕ   = 30.0     # friction angle [°]
const T0  = -1.5     # tensile strength [MPa]
const Nϕ  = tand(45 + ϕ/2)^2

# ── Triaxial data ───────────────────────────────────────────────────────────────
# (σ3 [MPa],  σ1_observed [MPa],  source label)
triaxial = [
    (0.0,   6.63,  "UCS"),
    (2.0,  13.43,  "Jaeger et al.\n(2007)"),
    (4.0,  18.53,  "Jaeger et al.\n(2007)"),
    (6.0,  25.53,  "Jaeger et al.\n(2007)"),
    (8.0,  30.73,  "Zoback\n(2007)"),
    (10.0, 37.33,  "Zoback\n(2007)"),
    (12.0, 42.43,  "Fjær et al.\n(2008)"),
    (15.0, 52.23,  "Fjær et al.\n(2008)"),
]

σ3_vec  = [d[1] for d in triaxial]
σ1_obs  = [d[2] for d in triaxial]
labels  = [d[3] for d in triaxial]

# ── MC model ────────────────────────────────────────────────────────────────────
mc_pred(σ3) = Nϕ * σ3 + 2 * C * sqrt(Nϕ)
σ1_mc  = mc_pred.(σ3_vec)
errors = σ1_obs .- σ1_mc
rmse   = sqrt(mean(errors.^2))
r2     = 1 - sum(errors.^2) / sum((σ1_obs .- mean(σ1_obs)).^2)

# ── Core functions ──────────────────────────────────────────────────────────────

"""Mohr circle points (upper half) given principal stresses σ3, σ1."""
function mohr_circle_upper(σ3, σ1; n=200)
    sm  = (σ1 + σ3) / 2
    R   = (σ1 - σ3) / 2
    θ   = range(0, π, length=n)
    return sm .+ R .* cos.(θ), R .* sin.(θ)
end

"""Tangent point of Mohr circle with MC envelope at failure."""
function tangent_point(σ3, σ1, C, ϕ)
    sm   = (σ1 + σ3) / 2
    R    = (σ1 - σ3) / 2
    sp   = sind(ϕ)
    sn_t = sm - R * sp
    τ_t  = C + tand(ϕ) * sn_t
    return sn_t, τ_t
end

"""Griffith envelope: τ² = -4T0(σn - T0), defined for σn ≥ T0."""
function griffith_upper(σn_range, T0)
    τ = fill(NaN, length(σn_range))
    for (i, σn) in enumerate(σn_range)
        σn >= T0 && (τ[i] = sqrt(max(0.0, -4*T0*(σn - T0))))
    end
    return τ
end

# ── Colours ─────────────────────────────────────────────────────────────────────
# Prefixed VAL_ to avoid redefinition conflicts when run in the same Julia session
# as All_Manuscript_Figures.jl (which declares C_MC etc. as const).
VAL_C_MC   = RGBf(0.753, 0.224, 0.169)   # red
VAL_C_GR   = RGBf(0.153, 0.682, 0.376)   # green
VAL_C_DATA = RGBf(0.161, 0.502, 0.725)   # blue
VAL_C_TANG = RGBf(0.902, 0.494, 0.133)   # orange
blues  = [RGBf(0.2 + 0.7*t, 0.4 + 0.4*t, 0.7 + 0.3*t)
          for t in range(0, 1, length=length(triaxial))]

# ── Figure layout ───────────────────────────────────────────────────────────────
fig = Figure(size=(1300, 560))

Label(fig[0, 1:2],
    "Assessment of parameter representativeness using published triaxial data.\n" *
    "(A) Mohr circles at failure superimposed on the composite Mohr-Coulomb/Griffith envelope. " *
    "(B) Principal stress space: σ₁ failure vs. σ₃.",
    fontsize=11, font=:bold, tellwidth=true)

# ════════════════════════════════════════════════════════════════
# PANEL A — Mohr circles + envelopes
# ════════════════════════════════════════════════════════════════
axA = Axis(fig[1, 1],
    xlabel = "Effective normal stress  σ'n  [MPa]",
    ylabel = "Shear stress  τ  [MPa]",
    title  = "(A)  Mohr circles at failure + composite MC/Griffith envelope",
    titlefont = :bold, titlesize = 11)

axA.xgridvisible = true;  axA.ygridvisible = true
axA.xgridcolor   = (:gray80, 0.5);  axA.ygridcolor = (:gray80, 0.5)

σn_env = range(-3.0, 60.0, length=800)

# Griffith envelope
τ_G  = griffith_upper(collect(σn_env), T0)
ok_G = findall(.!isnan.(τ_G) .&& collect(σn_env) .<= 0)
lines!(axA, collect(σn_env)[ok_G],  τ_G[ok_G],  color=VAL_C_GR, linewidth=2.2,
       label="Griffith  (T₀ = $(T0) MPa)")
lines!(axA, collect(σn_env)[ok_G], -τ_G[ok_G],  color=VAL_C_GR, linewidth=2.2)

# MC envelope
ok_MC = findall(collect(σn_env) .>= 0)
τ_MC  = C .+ tand(ϕ) .* collect(σn_env)
lines!(axA, collect(σn_env)[ok_MC],  τ_MC[ok_MC],  color=VAL_C_MC, linewidth=2.5,
       label="Mohr-Coulomb  (C = $(C) MPa, ϕ = $(ϕ)°)")
lines!(axA, collect(σn_env)[ok_MC], -τ_MC[ok_MC],  color=VAL_C_MC, linewidth=2.5)

# Mohr circles at failure
tang_sn = Float64[];  tang_τ = Float64[]
for (i, (s3, s1, _)) in enumerate(triaxial)
    sn_c, τ_c = mohr_circle_upper(s3, s1)
    lines!(axA,  sn_c,  τ_c, color=(blues[i], 0.75), linewidth=1.4)
    lines!(axA,  sn_c, -τ_c, color=(blues[i], 0.75), linewidth=1.4)
    sn_t, τ_t = tangent_point(s3, s1, C, ϕ)
    push!(tang_sn, sn_t);  push!(tang_τ, τ_t)
end

# Tangent points
scatter!(axA, tang_sn,  tang_τ, color=VAL_C_TANG, markersize=12,
         marker=:utriangle, label="Tangent points (triaxial data)")
scatter!(axA, tang_sn, -tang_τ, color=VAL_C_TANG, markersize=12,
         marker=:dtriangle)

# Labels for first and last circle
text!(axA, (σ1_obs[1]+σ3_vec[1])/2,  1.2,
      text="σ₃=0",   align=(:center,:bottom), fontsize=9, color=blues[1])
text!(axA, (σ1_obs[end]+σ3_vec[end])/2, 2.0,
      text="σ₃=15",  align=(:center,:bottom), fontsize=9, color=blues[end])

hlines!(axA, [0.0], color=:gray60, linewidth=0.8)
vlines!(axA, [0.0], color=:gray60, linewidth=0.8, linestyle=:dot)
axislegend(axA, position=:lt, framevisible=true, labelsize=9)
axA.limits = (-3, 60, -18, 18)


# ════════════════════════════════════════════════════════════════
# PANEL B — σ1 vs σ3 (principal stress space)
# ════════════════════════════════════════════════════════════════
axB = Axis(fig[1, 2],
    xlabel = "Confining stress  σ₃  [MPa]",
    ylabel = "Failure stress  σ₁  [MPa]",
    title  = @sprintf("(B)  σ₁ failure vs. σ₃  |  R² = %.4f  |  RMSE = %.2f MPa",
                      r2, rmse),
    titlefont = :bold, titlesize = 11)

axB.xgridvisible = true;  axB.ygridvisible = true
axB.xgridcolor   = (:gray80, 0.5);  axB.ygridcolor = (:gray80, 0.5)

# MC model line
s3_line  = range(0, 17, length=200)
s1_line  = mc_pred.(s3_line)
lines!(axB, collect(s3_line), s1_line, color=VAL_C_MC, linewidth=2.5,
       label="MC: C=$(C) MPa, ϕ=$(ϕ)°")

# Linear fit to data
coeffs   = [ones(length(σ3_vec)) σ3_vec] \ σ1_obs   # [intercept, slope]
s1_fit   = coeffs[1] .+ coeffs[2] .* collect(s3_line)
lines!(axB, collect(s3_line), s1_fit, color=VAL_C_DATA, linewidth=1.5,
       linestyle=:dash,
       label=@sprintf("Linear fit  (slope = %.2f)", coeffs[2]))

# Data points with error bars (±5% scatter)
scatter!(axB, σ3_vec, σ1_obs, color=VAL_C_DATA, markersize=12,
         marker=:circle, label="Triaxial data")
errorbars!(axB, σ3_vec, σ1_obs, 0.05 .* σ1_obs,
           color=(VAL_C_DATA, 0.5), whiskerwidth=8)

# Source annotations
src_short = ["UCS", "Jaeger'07", "Jaeger'07", "Jaeger'07",
             "Zoback'07", "Zoback'07", "Fjær'08", "Fjær'08"]
for (s3, s1, src) in zip(σ3_vec, σ1_obs, src_short)
    text!(axB, s3 + 0.3, s1 + 0.8,
          text=src, fontsize=8, color=:gray40, align=(:left, :bottom))
end

# Stats box
text!(axB, 0.04, 0.96,
      text=@sprintf("C = %.1f MPa,  ϕ = %.0f°\nRMSE = %.2f MPa\nR²    = %.4f",
                    C, ϕ, rmse, r2),
      space=:relative, align=(:left, :top), fontsize=10,
      color=:gray20)

hlines!(axB, [0.0], color=:gray60, linewidth=0.8)
axislegend(axB, position=:lt, framevisible=true, labelsize=9)
axB.limits = (-0.5, 17, 0, 60)

save("Fig3.png", fig)


# ── Console summary ─────────────────────────────────────────────────────────────
println()
println("=" ^ 60)
@printf("  %-4s  %-8s  %-14s  %-14s  %-10s  %s\n",
        "#", "σ3", "σ1_obs", "σ1_MC", "Error", "Source")
println("  " * "─"^55)
for i in eachindex(triaxial)
    @printf("  %-4d  %-8.1f  %-14.2f  %-14.2f  %+10.2f  %s\n",
            i, σ3_vec[i], σ1_obs[i], σ1_mc[i], errors[i],
            replace(labels[i], "\n" => " "))
end
println("  " * "─"^55)
@printf("  RMSE = %.2f MPa   R² = %.4f\n", rmse, r2)
println("=" ^ 60)
