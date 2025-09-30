include("abstract_material.jl")

struct CapModel <: AbstractMaterial
    E::Float64
    ν::Float64
    α::Float64  # DP shear param
    k::Float64  # DP shear param
    R::Float64  # Cap eccentricity
    p_a::Float64 # Cap hardening param
    λ::Float64
    μ::Float64
    function CapModel(E, ν, α, k, R, p_a)
        λ, μ = lame_parameters(E, ν)
        new(E, ν, α, k, R, p_a, λ, μ)
    end
end

function stress_update(mat::CapModel, state::MaterialState, dstrain::SymmetricTensor{2,3,Float64}, dt::Float64)
    dσ_e = mat.λ * trace(dstrain) * one(SymmetricTensor{2,3}) + 2 * mat.μ * dstrain
    σ_trial = state.σ + dσ_e
    p = -trace(σ_trial)/3
    q = sqrt(3/2 * dev(σ_trial) ⊡ dev(σ_trial))
    pc = hardening(state.α, mat.p_a)  # Define hardening function
    f_shear = q + mat.α * p - mat.k
    f_cap = sqrt((p - pc)^2 + (q / mat.R)^2) - (pc - p)  # Elliptic cap
    # Check intersections
    if f_shear ≤ 0 && f_cap ≤ 0
        state.σ = σ_trial
    else
        # Multi-surface return: Activate shear, cap, or corner
        # Use Sandler algorithm for correction
        # Placeholder: Compute Δλ_shear, Δλ_cap; update σ
        Δλ = max(f_shear, f_cap) / denom  # Simplified
        state.σ = σ_trial - Δλ * flow_dir
        state.α += update_hardening(Δλ)
    end
    return state.σ
end