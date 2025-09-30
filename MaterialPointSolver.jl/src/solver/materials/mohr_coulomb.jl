include("abstract_material.jl")

struct MohrCoulomb <: AbstractMaterial
    E::Float64
    ν::Float64
    c::Float64
    ϕ::Float64
    ψ::Float64
    λ::Float64
    μ::Float64
    function MohrCoulomb(E, ν, c, ϕ, ψ)
        λ, μ = lame_parameters(E, ν)
        new(E, ν, c, ϕ, ψ, λ, μ)
    end
end

function stress_update(mat::MohrCoulomb, state::MaterialState, dstrain::SymmetricTensor{2,3,Float64}, dt::Float64)
    dσ_e = mat.λ * trace(dstrain) * one(SymmetricTensor{2,3}) + 2 * mat.μ * dstrain
    σ_trial = state.σ + dσ_e
    eig = eigen(σ_trial)
    σ1, σ2, σ3 = sort(eig.values, rev=true)
    f = σ1 - σ3 + (σ1 + σ3) * sin(mat.ϕ) - 2 * mat.c * cos(mat.ϕ)
    if f ≤ 0
        state.σ = σ_trial
    else
        # Multi-surface return: Check apex, edges
        # Simplified: Δλ = f / denominator with G, K
        denom = mat.μ * (1 + sin(mat.ϕ)) + mat.λ * (sin(mat.ϕ) + sin(mat.ψ))  # Approx
        Δλ = f / denom
        # Update principals or use flow direction
        # Full: Use Chen & Han method for correction
        state.σ = σ_trial - Δλ * (partial_f_partial_σ * elastic_stiffness)
        state.ε_p += Δλ * partial_g_partial_σ  # g with ψ
    end
    return state.σ
end