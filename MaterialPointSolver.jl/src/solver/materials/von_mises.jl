include("abstract_material.jl")

struct VonMises <: AbstractMaterial
    E::Float64
    ν::Float64
    σ_y::Float64  # Initial yield
    H::Float64    # Isotropic hardening modulus
    λ::Float64
    μ::Float64
    function VonMises(E, ν, σ_y, H)
        λ, μ = lame_parameters(E, ν)
        new(E, ν, σ_y, H, λ, μ)
    end
end

function stress_update(mat::VonMises, state::MaterialState, dstrain::SymmetricTensor{2,3,Float64}, dt::Float64)
    dσ_e = mat.λ * trace(dstrain) * one(SymmetricTensor{2,3}) + 2 * mat.μ * dstrain
    σ_trial = state.σ + dσ_e
    s_trial = dev(σ_trial)
    q_trial = sqrt(3/2 * s_trial ⊡ s_trial)
    σ_y = mat.σ_y + mat.H * state.α
    f = q_trial - σ_y
    if f ≤ 0
        state.σ = σ_trial
    else
        Δγ = f / (3 * mat.μ + mat.H)
        state.σ = σ_trial - Δγ * (3/2) * (1 / q_trial) * 3 * mat.μ * s_trial  # Note: Associative flow
        state.ε_p += Δγ * (3/2) * (1 / q_trial) * s_trial
        state.α += Δγ
    end
    return state.σ
end