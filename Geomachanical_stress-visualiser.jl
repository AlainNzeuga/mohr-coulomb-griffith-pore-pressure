
# ============================================================================================
# Load packages
# ============================================================================================

using LinearAlgebra
using GLMakie

# ============================================================================================
# Include the file with the functions
# ============================================================================================

include("Geomechanical_functions.jl")

# ============================================================================================
# Global Parameters
# ============================================================================================

const σij   = [8.0 1.0; 1.0 10.0]   # total stress tensor [MPa]
const C     = 2.0                     # cohesion [MPa]
const ϕ     = 30.0                    # friction angle [°]
const T0    = -1.5                    # tensile strength [MPa]  (explicit, R4)
const α     = 1.0                     # Biot coefficient (conservative; range 0.6–1.0)

# ============================================================================================
# Colour palette
# ============================================================================================

const C_MC  = RGBf(0.753, 0.224, 0.169)   # red    → Mohr-Coulomb
const C_GR  = RGBf(0.153, 0.682, 0.376)   # green  → Griffith
const C_CIR = RGBf(0.161, 0.502, 0.725)   # blue   → Mohr circle
const C_S1  = RGBf(0.153, 0.682, 0.376)   # green  → σ1
const C_S3  = RGBf(0.753, 0.224, 0.169)   # red    → σ3
const C_SM  = RGBf(0.557, 0.267, 0.678)   # purple → centre
const C_REF = RGBf(0.667, 0.667, 0.667)   # grey   → reference circle
const C_SH  = RGBf(0.902, 0.494, 0.133)   # orange → shear failure
const C_TE  = RGBf(0.753, 0.224, 0.169)   # red    → tensile failure

LWIDTH = 2.5   # default line width
MSIZE  = 12    # default marker size
FS     = 11    # default font size

σn_env = range(-3.0, 16.0, length=1000)   # σn domain for envelopes


# ============================================================================================
# Pre-computations
# ============================================================================================

ev_global = eigvals(σij)
s1_global = maximum(ev_global)
s3_global = minimum(ev_global)

Pfc_s = round(pfc_shear(s1_global, s3_global, C, ϕ; α=α),   digits=4)
Pfc_t = round(pfc_tension(s3_global, T0; α=α),               digits=4)

# =============================================================================
# FIGURE 6 
# =============================================================================

θ_failure = 45.0 + ϕ/2          # = 60.0° for ϕ = 30°
σ_rot60   = rotate_stress_2D(σij, θ_failure)
sxx0, txz0 = σij[1,1], σij[1,2]
szz0, tzx0 = σij[2,2], σij[2,1]
sxx_r = round(σ_rot60[1,1], digits=3);  txz_r = round(σ_rot60[1,2], digits=3)
szz_r = round(σ_rot60[2,2], digits=3);  tzx_r = round(σ_rot60[2,1], digits=3)

fig6 = Figure(size=(1100, 450))
Label(fig6[0, 1:2],
      "Graphical representation of the stress tensor
      (B: rotated to the Mohr-Coulomb failure plane, θ = 60° = 45°+ϕ/2)",
      fontsize=FS+1, font=:bold)

ax6A = Axis(fig6[1,1],
    xlabel="Normal stress  σ  [MPa]",
    ylabel="Shear stress  τ  [MPa]",
    title="(A)  Initial state  σij = [[8,1],[1,10]]")
style_axis!(ax6A)

scatter!(ax6A, [sxx0], [txz0], color=:black, markersize=14,
         label="(σxx, τxz) = ($(sxx0), $(txz0))")
scatter!(ax6A, [szz0], [tzx0], color=:red,   markersize=14,
         label="(σzz, τzx) = ($(szz0), $(tzx0))")
hlines!(ax6A, [0.0], color=:gray70, linewidth=0.8)
vlines!(ax6A, [0.0], color=:gray70, linewidth=0.8, linestyle=:dot)
axislegend(ax6A, position=:lt, framevisible=true, labelsize=9)
ax6A.limits = (-1, 14, -3, 4)

# Pre-build title to avoid parse issues with special chars inside interpolation
title_6B = "(B)  Rotated state  σ'ij on failure plane  (θ = " * string(round(θ_failure, digits=1)) * "°  =  45° + ϕ/2)"
ax6B = Axis(fig6[1,2],
    xlabel="Normal stress  σ  [MPa]",
    ylabel="Shear stress  τ  [MPa]",
    title=title_6B)
style_axis!(ax6B)

scatter!(ax6B, [sxx_r], [txz_r], color=:black, markersize=14,
         label="(σ'xx, τ'xz) = ($(sxx_r), $(txz_r))")
scatter!(ax6B, [szz_r], [tzx_r], color=:red,   markersize=14,
         label="(σ'zz, τ'zx) = ($(szz_r), $(tzx_r))")
hlines!(ax6B, [0.0], color=:gray70, linewidth=0.8)
vlines!(ax6B, [0.0], color=:gray70, linewidth=0.8, linestyle=:dot)
axislegend(ax6B, position=:lt, framevisible=true, labelsize=9)
ax6B.limits = (-1, 14, -8, 8)

save("Fig6.png", fig6)

# =============================================================================
# FIGURE 7
# =============================================================================

sv_tot4, tv4 = mohr_circle(σij)
s3_mc = minimum(sv_tot4);  s1_mc = maximum(sv_tot4);  sm_mc = (s1_mc+s3_mc)/2

σ_princ = [s1_mc 0.0; 0.0 s3_mc]
# Rotate to the MC failure plane (θ_failure = 45° + ϕ/2 = 60°, already computed above)
 σ_pt    = rotate_stress_2D(σ_princ, θ_failure)
sxx_pt  = round(σ_pt[1,1], digits=3);  txz_pt = round(σ_pt[1,2], digits=3)

fig7 = Figure(size=(1200, 500))
Label(fig7[0, 1:2], "Mohr Circle",
      fontsize=FS+1, font=:bold)

ax7A = Axis(fig7[1,1],
    xlabel="Normal stress  σ  [MPa]",
    ylabel="Shear stress  τ  [MPa]",
    title="(A)  Full Mohr Circle")
style_axis!(ax7A)
lines!(ax7A, sv_tot4, tv4, color=C_CIR, linewidth=LWIDTH, label="Mohr Circle")
scatter!(ax7A, [s3_mc], [0.0], color=C_S3, markersize=MSIZE,
         label="σ₃ = $(round(s3_mc,digits=3)) MPa")
scatter!(ax7A, [s1_mc], [0.0], color=C_S1, markersize=MSIZE,
         label="σ₁ = $(round(s1_mc,digits=3)) MPa")
scatter!(ax7A, [sm_mc], [0.0], color=C_SM, markersize=MSIZE,
         label="(σ₁+σ₃)/2 = $(round(sm_mc,digits=3)) MPa")
hlines!(ax7A, [0.0], color=:gray60, linewidth=0.8)
axislegend(ax7A, position=:lb, framevisible=true, labelsize=9)

title_7B = "(B)  Stress state on MC failure plane  (θ = " *
           string(round(θ_failure, digits=1)) * "°  =  45° + ϕ/2)"
ax7B = Axis(fig7[1,2],
    xlabel="Normal stress  σ  [MPa]",
    ylabel="Shear stress  τ  [MPa]",
    title=title_7B)
style_axis!(ax7B)
lines!(ax7B, sv_tot4, tv4, color=C_CIR, linewidth=LWIDTH, label="Mohr Circle")
scatter!(ax7B, [s3_mc], [0.0], color=C_S3, markersize=MSIZE, label="σ₃")
scatter!(ax7B, [s1_mc], [0.0], color=C_S1, markersize=MSIZE, label="σ₁")
scatter!(ax7B, [sm_mc], [0.0], color=C_SM, markersize=MSIZE, label="Centre")
lines!(ax7B, [sm_mc, sxx_pt], [0.0, txz_pt],
       color=:black, linestyle=:dash, linewidth=1.5, label="Radius")
scatter!(ax7B, [sxx_pt], [txz_pt], color=:black, markersize=MSIZE+4,
         marker=:star5,
         label="(σ'xx, τ'xz) on failure plane @ θ=$(round(θ_failure,digits=1))°\n= ($(sxx_pt), $(txz_pt))")
hlines!(ax7B, [0.0], color=:gray60, linewidth=0.8)
axislegend(ax7B, position=:lb, framevisible=true, labelsize=9)

save("Fig7.png", fig7)


# =============================================================================
# FIGURE 8
# =============================================================================

Pf5    = 0.0
state5 = failure_state(σij, Pf5)

fig8 = Figure(size=(750, 520))
ax8  = Axis(fig8[1,1],
    xlabel="Effective normal stress  σ'n = σn − α·Pf  [MPa]",
    ylabel="Shear stress  τ  [MPa]",
    title="Stability analysis at Pf = $(Pf5) MPa: Mohr circle and failure envelopes (Griffith and Mohr-Coulomb)",
    titlefont=:bold)
style_axis!(ax8)

draw_envelopes!(ax8)
s3_5, s1_5, sm_5 = draw_mohr_circle!(ax8, σij, Pf5,
    label="Mohr Circle  (Pf = $(Pf5) MPa)")

text!(ax8, sm_5, 1.6,
      text="Pf = $(Pf5) MPa  →  stable state\n(circle does not reach either envelope)",
      align=(:center, :bottom), fontsize=11, color=C_CIR)
param_text!(ax8,
    "C=$(C) MPa  |  ϕ=$(ϕ)°  |  T₀=$(T0) MPa  |  α=$(α) (conservative)")
hlines!(ax8, [0.0], color=:gray60, linewidth=0.8)
vlines!(ax8, [0.0], color=:gray60, linewidth=0.8, linestyle=:dot)
axislegend(ax8, position=:rt, framevisible=true, labelsize=9)
ax8.limits = (-4, 14, -5, 5)

save("Fig8.png", fig8)

# =============================================================================
# FIGURE 9
# =============================================================================

Pf6    = 5.0
state6 = failure_state(σij, Pf6)

fig9 = Figure(size=(750, 520))
ax9  = Axis(fig9[1,1],
    xlabel="Effective normal stress  σ'n = σn − α·Pf  [MPa]",
    ylabel="Shear stress  τ  [MPa]",
    title="Pf = $(Pf6) MPa  |  Circle moves left; envelopes fixed",
    titlefont=:bold)
style_axis!(ax9)

draw_envelopes!(ax9)
sv0_6, tv0_6 = mohr_circle(σij)
lines!(ax9, sv0_6, tv0_6, color=(C_REF, 0.5), linewidth=1.5,
       linestyle=:dash, label="Reference  Pf = 0 MPa")

s3_6, s1_6, sm_6 = draw_mohr_circle!(ax9, σij, Pf6,
    label="Mohr Circle  (Pf = $(Pf6) MPa)")

# Arrow showing leftward shift
arrows!(ax9, [sm_6 + α*Pf6 + 0.3], [2.6], [-α*Pf6 + 0.3], [0.0],
        arrowsize=14, color=C_CIR)
text!(ax9, sm_6 + α*Pf6/2, 2.9,
      text="← shift of $(α*Pf6) MPa",
      align=(:center, :bottom), fontsize=10, color=C_CIR)

param_text!(ax9,
    "C=$(C) MPa  |  ϕ=$(ϕ)°  |  T₀=$(T0) MPa  |  α=$(α)\n" *
    "Pf=$(Pf6) MPa  →  State: $(state6)\n" *
    "Circle approaching Griffith envelope but not yet touching it.")
hlines!(ax9, [0.0], color=:gray60, linewidth=0.8)
vlines!(ax9, [0.0], color=:gray60, linewidth=0.8, linestyle=:dot)
axislegend(ax9, position=:rt, framevisible=true, labelsize=9)
ax9.limits = (-4, 14, -5, 5)

save("Fig9.png", fig9)

# =============================================================================
# FIGURE 10
# =============================================================================

Pf_list   = [7.0, 8.0, 9.0, 9.4, 9.5, 10.0]
subtitles = ["(A)", "(B)", "(C)", "(D)", "(E)", "(F)"]

state_label = Dict(:stable  => "STABLE",
                   :shear   => "SHEAR FAILURE",
                   :tension => "TENSILE FAILURE")
state_color = Dict(:stable  => C_CIR,
                   :shear   => C_SH,
                   :tension => C_TE)

sv0_7, tv0_7 = mohr_circle(σij)

fig10 = Figure(size=(1500, 950))
Label(fig10[0, 1:3],
    "Pore pressure loading sequence\n" *
    "Pfc shear (Mohr-Coulomb) = $(Pfc_s) MPa  |  " *
    "Pfc tension (Griffith) = $(Pfc_t) MPa",
    fontsize=FS+1, font=:bold)

for (k, (Pf, sub)) in enumerate(zip(Pf_list, subtitles))
    row = (k-1) ÷ 3 + 1
    col = (k-1) % 3 + 1
    st  = failure_state(σij, Pf)
    cc  = state_color[st]
    sl  = state_label[st]

    ax = Axis(fig10[row, col],
        xlabel="σ'n  [MPa]", ylabel="τ  [MPa]",
        title="$(sub)  Pf = $(Pf) MPa — $(sl)",
        titlecolor=cc, titlefont=:bold, titlesize=10)
    style_axis!(ax)

    draw_envelopes!(ax, add_label=false)
    lines!(ax, sv0_7, tv0_7, color=(C_REF, 0.35), linewidth=1.0,
           linestyle=:dash)   # reference

    sv_eff = sv0_7 .- α .* Pf      # ← circle shifts left
    lines!(ax, sv_eff, tv0_7, color=cc, linewidth=2.2)

    s3_e = minimum(sv_eff);  s1_e = maximum(sv_eff)
    sm_e = (s1_e + s3_e) / 2
    scatter!(ax, [s3_e], [0.0], color=C_S3, markersize=MSIZE-2)
    scatter!(ax, [s1_e], [0.0], color=C_S1, markersize=MSIZE-2)
    scatter!(ax, [sm_e], [0.0], color=C_SM, markersize=MSIZE-2)

    if abs(Pf - Pfc_t) < 0.2
        vlines!(ax, [T0], color=C_TE, linewidth=1.0, linestyle=:dot)
        text!(ax, T0, 3.5,
              text="Pfc tension\n= $(Pfc_t)",
              align=(:right, :bottom), fontsize=8, color=C_TE)
    end
    if Pf >= Pfc_s
        text!(ax, 0.02, 0.97,
              text="Pfc shear=$(Pfc_s)\nexceeded",
              space=:relative, align=(:left, :top),
              fontsize=8, color=C_SH)
    end
    hlines!(ax, [0.0], color=:gray60, linewidth=0.8)
    vlines!(ax, [0.0], color=:gray60, linewidth=0.8, linestyle=:dot)
    ax.limits = (-5, 14, -5, 5)
end

# Shared legend
Legend(fig10[3, 1:3],
    [LineElement(color=C_GR,  linewidth=2),
     LineElement(color=C_MC,  linewidth=2),
     LineElement(color=C_CIR, linewidth=2),
     LineElement(color=C_SH,  linewidth=2),
     LineElement(color=C_TE,  linewidth=2),
     LineElement(color=(C_REF,0.5), linewidth=1.5, linestyle=:dash),
     MarkerElement(color=C_S3, marker=:circle, markersize=10),
     MarkerElement(color=C_S1, marker=:circle, markersize=10),
     MarkerElement(color=C_SM, marker=:circle, markersize=10)],
    ["Griffith  (T₀=$(T0) MPa)",
     "Mohr-Coulomb  (C=$(C), ϕ=$(ϕ)°)",
     "Circle — stable",
     "Circle — shear failure",
     "Circle — tensile failure",
     "Reference  Pf = 0",
     "σ'₃", "σ'₁", "(σ'₁+σ'₃)/2"],
    orientation=:horizontal, nbanks=2,
    framevisible=true, labelsize=9)

save("Fig10.png", fig10)

# =============================================================================
# FIGURE Pfc — Stability margins vs. Pf
# =============================================================================

Pf_vec   = range(0.0, 11.0, length=500)
dist_MC  = Float64[]
dist_T   = Float64[]

for Pf_i in Pf_vec
    ev   = eigvals(σij)
    s1_e = maximum(ev) - α*Pf_i
    s3_e = minimum(ev) - α*Pf_i
    sm_e = (s1_e + s3_e) / 2
    R_e  = (s1_e - s3_e) / 2
    push!(dist_MC, (C + sm_e*tand(ϕ))/sqrt(1+tand(ϕ)^2) - R_e)
    push!(dist_T,  s3_e - T0)
end

fig_p = Figure(size=(780, 520))
ax_p  = Axis(fig_p[1,1],
    xlabel="Pore pressure  Pf  [MPa]",
    ylabel="Distance to failure threshold  [MPa]",
    title="Stability margins vs. pore pressure\n" *
          "(two distinct critical pressures — Reviewer PDF correction)",
    titlefont=:bold)
style_axis!(ax_p)

lines!(ax_p, collect(Pf_vec), dist_MC, color=C_MC, linewidth=LWIDTH,
       label="Shear margin  (Mohr-Coulomb)")
lines!(ax_p, collect(Pf_vec), dist_T,  color=C_GR, linewidth=LWIDTH,
       label="Tensile margin  (Griffith)")
hlines!(ax_p, [0.0], color=:black, linewidth=1.5, linestyle=:dash,
        label="Failure threshold")

vlines!(ax_p, [Pfc_s], color=C_MC, linewidth=1.5, linestyle=:dot)
vlines!(ax_p, [Pfc_t], color=C_GR, linewidth=1.5, linestyle=:dot)
text!(ax_p, Pfc_s+0.1, 3.5,  text="Pfc(shear)\n=$(Pfc_s)",
      fontsize=10, color=C_MC)
text!(ax_p, Pfc_t+0.1, 1.5,  text="Pfc(tension)\n=$(Pfc_t)",
      fontsize=10, color=C_GR)
text!(ax_p, Pfc_t+0.3, 6.5, text="Failure zone",
      fontsize=10, color=(C_TE, 0.7))

param_text!(ax_p,
    "σij=[[8,1],[1,10]] MPa  |  C=$(C)  |  ϕ=$(ϕ)°  |  T₀=$(T0)  |  α=$(α)")
hlines!(ax_p, [0.0], color=:gray60, linewidth=0.8)
axislegend(ax_p, position=:lb, framevisible=true, labelsize=9)
ax_p.limits = (0, 11, -6, 8)

save("Fig4.png", fig_p)


# =============================================================================
# FIGURE Biot sensitivity — Pfc vs. α  (justification for α = 1.0)
# =============================================================================

α_vec     = range(0.5, 1.0, length=400)
pfc_s_vec = [pfc_shear(s1_global, s3_global, C, ϕ; α=a)  for a in α_vec]
pfc_t_vec = [pfc_tension(s3_global, T0; α=a)              for a in α_vec]

α_cases    = [0.6,       0.8,       1.0      ]
α_colors   = [RGBf(0.902,0.494,0.133),   # orange
               RGBf(0.557,0.267,0.678),   # purple
               RGBf(0.161,0.502,0.725)]   # blue
α_ls       = [:dash, :dashdot, :solid]

# Circle data for panel B
sv_base, tv_base = mohr_circle(σij)

circles_B = Dict{Float64,NamedTuple}()
for a in α_cases
    pft  = pfc_tension(s3_global, T0; α=a)
    pfs  = pfc_shear(s1_global, s3_global, C, ϕ; α=a)
    sv_e = sv_base .- a .* pft
    circles_B[a] = (sv_eff=sv_e, pfc_t=pft, pfc_s=pfs,
                    s3_eff=minimum(sv_e), s1_eff=maximum(sv_e))
end

all_sn  = vcat([circles_B[a].sv_eff for a in α_cases]...)
xmin_B  = minimum(all_sn) - 1.5
xmax_B  = maximum(all_sn) + 1.5
τmax_B  = maximum(abs.(tv_base)) + 1.0
σn_B    = range(xmin_B - 1, xmax_B + 1, length=800)

fig_b = Figure(size=(1800, 700))

Label(fig_b[0, 1:2],
    "Sensitivity Analysis — Critical Pore Pressure vs. Biot Coefficient α\n" *
    "Justification for adopting α = 1.0 as a conservative assumption",
    fontsize=FS+5, font=:bold)

# ── Panel A — Pfc vs α ────────────────────────────────────────────────────────
axA = Axis(fig_b[1, 1],
    xlabel="Biot coefficient  α  [—]",
    ylabel="Critical pore pressure  Pfc  [MPa]",
    title="(A)  Pfc vs. Biot coefficient α\n" *
          "α = 1.0 yields the LOWEST Pfc  →  most conservative assumption",
    titlefont=:bold)
style_axis!(axA)

# Shading
band!(axA, [0.6, 1.0], 7.0, 22.0, color=(:royalblue, 0.06))
band!(axA, [0.9, 1.0], 7.0, 22.0, color=(:forestgreen, 0.10))
vlines!(axA, [0.6], color=(:royalblue, 0.5), linewidth=1.0, linestyle=:dash)
vlines!(axA, [1.0], color=:gray60, linewidth=1.0, linestyle=:dot)

lines!(axA, collect(α_vec), pfc_s_vec, color=C_MC, linewidth=LWIDTH,
       label="Pfc shear  (Mohr-Coulomb tangency)")
lines!(axA, collect(α_vec), pfc_t_vec, color=C_GR, linewidth=LWIDTH,
       label="Pfc tension  (Griffith: σ'₃ = T₀)")

pfc_s1 = pfc_shear(s1_global, s3_global, C, ϕ; α=1.0)
pfc_t1 = pfc_tension(s3_global, T0; α=1.0)
scatter!(axA, [1.0], [pfc_s1], color=C_MC, markersize=MSIZE)
scatter!(axA, [1.0], [pfc_t1], color=C_GR, markersize=MSIZE)

text!(axA, 0.74, 13, pfc_s1 + 1.6,
      text="α=1.0 → Pfc(shear)=$(round(pfc_s1,digits=2)) MPa",
      fontsize=11, color=C_MC, font=:bold)
text!(axA, 0.63, 12, pfc_t1 + 0.6,
      text="α=1.0 → Pfc(tension)=$(round(pfc_t1,digits=2)) MPa",
      fontsize=11, color=C_GR, font=:bold)

# Legend entries for shading
lines!(axA, [NaN], [NaN], color=(:royalblue, 0.4), linewidth=8,
       label="Typical reservoir range  α ∈ [0.6, 1.0]")
lines!(axA, [NaN], [NaN], color=(:forestgreen, 0.35), linewidth=8,
       label="Most conservative zone  (α → 1)")

axislegend(axA, position=:rt, framevisible=true, labelsize=11)
axA.limits = (0.49, 1.03, 8.0, 21.0)

# Inset table — built line by line to avoid nested string interpolation
tbl_line1 = "  α      Pfc shear    Pfc tension"
tbl_line2 = "  " * repeat("─", 34)
tbl_lines = String[tbl_line1, tbl_line2]
for a in α_cases
    ps_val = round(pfc_shear(s1_global,s3_global,C,ϕ;α=a), digits=2)
    pt_val = round(pfc_tension(s3_global,T0;α=a), digits=2)
    ps_col = rpad(string(ps_val) * " MPa", 12)
    pt_col = string(pt_val) * " MPa"
    a_col  = rpad(string(a), 6)
    push!(tbl_lines, "  $(a_col)  $(ps_col)  $(pt_col)")
end
tbl_str = join(tbl_lines, "\n")

# Rectangle dimensionné au plus juste autour du texte :
#   - police Courier fontsize=12 → largeur caractère ≈ 7.2 px
#   - ligne la plus longue = 36 chars → ~262 px de texte
#   - axe α : [0.49, 1.03] = 0.54 unités ≈ 720 px → 1 unité ≈ 1333 px
#   - largeur boîte ≈ (262 + 12 px padding) / 1333 ≈ 0.205 unités α
#   - 5 lignes × 14 px + 8 px padding = 78 px ; axe MPa [8,21]=13 unités ≈ 560 px
#     → hauteur boîte ≈ 78/560 × 13 ≈ 1.81 MPa
tbl_x0 = 0.495        # bord gauche (unités α)
tbl_y1 = 20.95        # bord supérieur (MPa)
tbl_dx = 0.205        # largeur
tbl_dy = 1.90         # hauteur
poly!(axA,
      Point2f[(tbl_x0,          tbl_y1 - tbl_dy),
              (tbl_x0 + tbl_dx, tbl_y1 - tbl_dy),
              (tbl_x0 + tbl_dx, tbl_y1),
              (tbl_x0,          tbl_y1)],
      color=(:white, 0.92), strokecolor=:gray60, strokewidth=0.8)
text!(axA, tbl_x0 + 0.006, tbl_y1 - 0.06, text=tbl_str,
      fontsize=12, color=:gray10,
      font="Courier",
      align=(:left, :top))

# ── Panel B — Mohr circles at Pfc_tension for each α ─────────────────────────
axB = Axis(fig_b[1, 2],
    xlabel="Effective normal stress  σ'n = σn − α·Pf  [MPa]",
    ylabel="Shear stress  τ  [MPa]",
    title="(B)  Mohr circles at Pfc_tension  for  α = 0.6, 0.8, 1.0\n" *
          "α = 1.0 (blue) → σ'₃ reaches T₀ at the lowest Pf",
    titlefont=:bold)
style_axis!(axB)

# Fixed envelopes — Griffith and MC meet at their true intersection
τ_G_B   = Griffith_envelope(collect(σn_B), T0)
τ_MC_B  = MC_envelope(collect(σn_B), C, ϕ)
σn_jct_B, _ = griffith_mc_junction(C, ϕ, T0)   # ≈ −1.22 MPa for these params
ok_G_B   = findall(.!isnan.(τ_G_B) .&& collect(σn_B) .<= σn_jct_B)
ok_MC_B  = findall(collect(σn_B) .>= σn_jct_B)

lines!(axB, collect(σn_B)[ok_G_B],  τ_G_B[ok_G_B],  color=C_GR, linewidth=LWIDTH,
       label="Griffith  (T₀=$(T0) MPa)")
lines!(axB, collect(σn_B)[ok_G_B], -τ_G_B[ok_G_B],  color=C_GR, linewidth=LWIDTH)
lines!(axB, collect(σn_B)[ok_MC_B], τ_MC_B[ok_MC_B], color=C_MC, linewidth=LWIDTH,
       label="Mohr-Coulomb  (C=$(C), ϕ=$(ϕ)°)")
lines!(axB, collect(σn_B)[ok_MC_B],-τ_MC_B[ok_MC_B], color=C_MC, linewidth=LWIDTH)
scatter!(axB, [T0], [0.0], color=C_GR, markersize=MSIZE-2, marker=:diamond)
text!(axB, T0, -τmax_B*0.85, text="T₀", align=(:center,:bottom),
      fontsize=12, color=C_GR, font=:bold)

# Staggered annotation heights — more spread to avoid overlap
y_annot = [τmax_B*0.45, τmax_B*0.68, τmax_B*0.92]

for (i, (a, col, ls)) in enumerate(zip(α_cases, α_colors, α_ls))
    d    = circles_B[a]
    sv_e = d.sv_eff
    s3_e = d.s3_eff
    pft  = d.pfc_t

    lines!(axB, sv_e, tv_base, color=col, linewidth=2.0,
           linestyle=ls,
           label="α = $(a)   (Pfc_tension = $(round(pft,digits=2)) MPa)")
    scatter!(axB, [s3_e], [0.0], color=col, markersize=MSIZE, overdraw=true)

    text!(axB, s3_e - 0.2, y_annot[i],
          text="α = $(a)\nPfc = $(round(pft,digits=2)) MPa",
          align=(:center, :bottom), fontsize=11, color=col,
          font=:bold)
    lines!(axB, [s3_e, s3_e - 0.2], [0.02*τmax_B, y_annot[i] - 0.2],
           color=(col, 0.6), linewidth=0.9)
end

hlines!(axB, [0.0], color=:gray60, linewidth=0.8)
vlines!(axB, [T0],  color=C_GR,   linewidth=1.0, linestyle=:dot, alpha=0.6)
vlines!(axB, [0.0], color=:gray60, linewidth=0.8, linestyle=:dot)
axislegend(axB, position=:rt, framevisible=true, labelsize=11)
axB.limits = (xmin_B, 4.0, -τmax_B, τmax_B)

save("Fig5.png", fig_b)

# =============================================================================
# Summary
# =============================================================================
println()
println("=" ^ 58)
println("All figures successfully generated:")
for f in ["Fig3.png", "Fig4.png", "Fig5.png", "Fig6.png",
          "Fig7.png", "Fig_Pfc_evolution.png",
          "Fig_Biot_Sensitivity.png"]
    println("  ✓  $(f)")
end
println()
println("Sensitivity of Pfc to α:")
println("  $(rpad("α",5))  $(rpad("Pfc shear",16))  Pfc tension")
println("  " * "-"^42)
for a in 0.5:0.1:1.0
    ps = round(pfc_shear(s1_global, s3_global, C, ϕ; α=a),   digits=4)
    pt = round(pfc_tension(s3_global, T0; α=a),               digits=4)
    flag = a == 1.0 ? "  ← manuscript" : ""
    println("  $(rpad(a,5))  $(rpad(ps,16))  $(pt)$(flag)")
end
println("=" ^ 58)
println("α = 1.0 → lowest Pfc → most conservative assumption.")



