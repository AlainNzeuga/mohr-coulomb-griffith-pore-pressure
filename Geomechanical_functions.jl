

"""
Rotate 2D stress tensor σij counter-clockwise by θ [degrees].
"""
function rotate_stress_2D(σij, θ)
    R = [cosd(θ) -sind(θ); sind(θ) cosd(θ)]
    return R * σij * R'
end

"""
Compute Mohr circle (total stresses).
Returns (σn_vec, τ_vec). Subtract α·Pf from σn_vec to get effective stresses.
"""
function mohr_circle(σij; n=361)
    angles = range(0.0, 360.0, length=n)
    σvec   = zeros(n)
    τvec   = zeros(n)
    for (i, a) in enumerate(angles)
        S         = rotate_stress_2D(σij, a)
        σvec[i]   = S[1, 1]
        τvec[i]   = S[1, 2]
    end
    return σvec, τvec
end

"""
Mohr-Coulomb failure envelope (effective stresses, Pf=0): τ = C + σ'n·tan(ϕ)
"""
function MC_envelope(σn, C, ϕ)
    return C .+ tand(ϕ) .* σn
end

"""
Griffith failure envelope (effective stresses, Pf=0):
τ² = -4·T0·(σ'n - T0),  valid for σ'n ≥ T0
"""
function Griffith_envelope(σn, T0)
    τ      = fill(NaN, length(σn))
    ok     = findall(σn .>= T0)
    τ[ok]  = sqrt.(max.(0.0, -4 .* T0 .* (σn[ok] .- T0)))
    return τ
end

"""
Critical pore pressure — SHEAR failure (Mohr-Coulomb tangency condition).
  Nϕ = tan²(45+ϕ/2)
  Pfc_shear = (σ1 − σ3·Nϕ − 2C·√Nϕ) / (α·(1−Nϕ))
"""
function pfc_shear(σ1, σ3, C, ϕ; α=1.0)
    Nϕ = tand(45 + ϕ/2)^2
    return (σ1 - σ3*Nϕ - 2*C*sqrt(Nϕ)) / (α*(1 - Nϕ))
end

"""
Critical pore pressure — TENSILE failure (Griffith condition).
  σ'3 = σ3 − α·Pf = T0  ⟹  Pfc_tension = (σ3 − T0) / α
"""
function pfc_tension(σ3, T0; α=1.0)
    return (σ3 - T0) / α
end

"""
Return failure state: :stable, :shear, or :tension.
"""
function failure_state(σij, Pf; C=C, ϕ=ϕ, T0=T0, α=α)
    ev     = eigvals(σij)
    s1_eff = maximum(ev) - α*Pf
    s3_eff = minimum(ev) - α*Pf
    sm_eff = (s1_eff + s3_eff) / 2
    R_eff  = (s1_eff - s3_eff) / 2
    dist   = (C + sm_eff*tand(ϕ)) / sqrt(1 + tand(ϕ)^2) - R_eff
    s3_eff <= T0   && return :tension
    dist   <= 0.0  && return a:shear
    return :stable
end

"""
Draw fixed Griffith + Mohr-Coulomb envelopes on axis ax.
"""
function draw_envelopes!(ax, σn=σn_env; C=C, ϕ=ϕ, T0=T0, add_label=true)
    sn   = collect(σn)
    τ_G  = Griffith_envelope(sn, T0)
    τ_MC = MC_envelope(sn, C, ϕ)

    # ── Compute Griffith-MC junction point ──────────────────────────────────
    # Solve: tp²·σn² + (2C·tp + 4T0)·σn + (C² - 4T0²) = 0
    tp  = tand(ϕ)
    a_q = tp^2
    b_q = 2*C*tp + 4*T0
    c_q = C^2 - 4*T0^2
    Δ   = b_q^2 - 4*a_q*c_q
    σn_jct = (-b_q - sqrt(Δ)) / (2*a_q)   # negative (tensile-side) root
    τ_jct  = C + tp * σn_jct

    # ── Griffith parabolic branch: T0 ≤ σn ≤ σn_jct ────────────────────────
    ok_G = findall(.!isnan.(τ_G) .&& sn .>= T0 .&& sn .<= σn_jct)
    lG   = add_label ? "Griffith  (T₀ = $(T0) MPa)" : ""
    lines!(ax, sn[ok_G],  τ_G[ok_G],  color=C_GR, linewidth=LWIDTH, label=lG)
    lines!(ax, sn[ok_G], -τ_G[ok_G],  color=C_GR, linewidth=LWIDTH)

    # ── Mohr-Coulomb linear branch: σn ≥ σn_jct ────────────────────────────
    ok_MC = findall(sn .>= σn_jct)
    lMC   = add_label ? "Mohr-Coulomb  (C=$(C) MPa, ϕ=$(ϕ)°)" : ""
    lines!(ax, sn[ok_MC],  τ_MC[ok_MC],  color=C_MC, linewidth=LWIDTH, label=lMC)
    lines!(ax, sn[ok_MC], -τ_MC[ok_MC],  color=C_MC, linewidth=LWIDTH)

    # ── Junction point marker ───────────────────────────────────────────────
    scatter!(ax, [σn_jct],  [τ_jct],  color=:black, markersize=MSIZE-3,
             marker=:circle)
    scatter!(ax, [σn_jct], [-τ_jct],  color=:black, markersize=MSIZE-3,
             marker=:circle)

    # ── T0 marker ───────────────────────────────────────────────────────────
    scatter!(ax, [T0], [0.0], color=C_GR, markersize=MSIZE-2,
             marker=:diamond, label=add_label ? "T₀" : "")
end

"""
Draw Mohr circle in EFFECTIVE stresses on axis ax.
"""
function draw_mohr_circle!(ax, σij, Pf;
                            α=α, color=C_CIR,
                            label="", ref_circle=false)
    sv_tot, τv = mohr_circle(σij)
    sv_eff     = sv_tot .- α .* Pf          # ← circle shifts, not envelopes

    if ref_circle
        lines!(ax, sv_tot, τv, color=(C_REF, 0.5), linewidth=1.5,
               linestyle=:dash, label="Reference  Pf = 0 MPa")
    end
    lines!(ax, sv_eff, τv, color=color, linewidth=LWIDTH, label=label)

    s3_e = minimum(sv_eff)
    s1_e = maximum(sv_eff)
    sm_e = (s1_e + s3_e) / 2
    scatter!(ax, [s3_e], [0.0], color=C_S3, markersize=MSIZE)
    scatter!(ax, [s1_e], [0.0], color=C_S1, markersize=MSIZE)
    scatter!(ax, [sm_e], [0.0], color=C_SM, markersize=MSIZE)
    return s3_e, s1_e, sm_e
end

"""
Style axis with grid lines and labels.
"""
function style_axis!(ax)
    ax.xgridvisible = true;  ax.ygridvisible = true
    ax.xgridcolor   = (:gray80, 0.5)
    ax.ygridcolor   = (:gray80, 0.5)
    ax.xlabelsize   = FS;  ax.ylabelsize = FS
    ax.titlesize    = FS
end

"""
Small parameter annotation box (upper-left corner of axis).
"""
function param_text!(ax, txt)
    text!(ax, 0.02, 0.97, text=txt,
          space=:relative, align=(:left, :top),
          fontsize=9,
          color=:gray30)
end
