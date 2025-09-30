include("abstract_material.jl")

struct DruckerPrager <: AbstractMaterial
    E::Float64
    ν::Float64
    ϕ::Float64  # Friction angle
    c::Float64  # Cohesion
    ψ::Float64  # Dilation angle
    # Precomputed constants if any
end

function stress_update(mat::DruckerPrager, state::MaterialState, dstrain::SymmetricTensor{2,3,Float64}, dt::Float64)
    λ, μ = lame_parameters(mat.E, mat.ν)
    σ_trial = state.σ + λ * trace(dstrain) * one(SymmetricTensor{2,3}) + 2μ * dstrain  # Elastic predictor

    p = -trace(σ_trial)/3
    s = dev(σ_trial)
    q = sqrt(3/2 * s ⊡ s)
    
    α_ϕ = 2 * sin(mat.ϕ) / (sqrt(3) * (3 - sin(mat.ϕ)))  # Example for 3D
    k = 6 * mat.c * cos(mat.ϕ) / (sqrt(3) * (3 - sin(mat.ϕ)))
    f = q + α_ϕ * p - k  # Yield function (simplified, adjust for hardening)
    
    if f ≤ 0
        state.σ = σ_trial
    else
        # Plastic corrector: Compute Δλ, update σ, ε_p, α
        α_ψ = 2 * sin(mat.ψ) / (sqrt(3) * (3 - sin(mat.ψ)))  # For non-associative
        Δλ = f / (3 * α_ϕ * α_ψ * λ + 2 * μ)  # Simplified; use full formula
        state.σ = σ_trial - Δλ * (3 * α_ψ * λ * one(SymmetricTensor{2,3}) + (sqrt(3/2) / q) * 2μ * s)
        state.ε_p += Δλ * partial_g_partial_σ  # Update plastic strain
        # Update α if hardening
    end
    return state.σ
end