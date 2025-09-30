include("abstract_material.jl")

struct ModifiedCamClay <: AbstractMaterial
    λ_cc::Float64  # Compression index (note: λ to avoid conflict)
    κ::Float64     # Swelling index
    M::Float64     # Critical state slope
    p0::Float64    # Initial preconsolidation pressure
    ν::Float64     # Poisson (for elastic)
end

function stress_update(mat::ModifiedCamClay, state::MaterialState, dstrain::SymmetricTensor{2,3,Float64}, dt::Float64)
    # Elastic: Use hypoelastic with K = p / κ * v, G from ν
    p = -trace(state.σ)/3
    K = p * (1 + mat.ν) / mat.κ  # Approx
    G = 3K * (1 - 2mat.ν) / (2 * (1 + mat.ν))
    dσ_e = K * trace(dstrain) * one(SymmetricTensor{2,3}) + 2G * dev(dstrain)
    σ_trial = state.σ + dσ_e
    p_tr = -trace(σ_trial)/3
    q_tr = sqrt(3/2 * dev(σ_trial) ⊡ dev(σ_trial))
    pc = mat.p0 * exp(state.α / (mat.λ_cc - mat.κ))  # Hardening on vol plastic strain α = ε_v^p
    f = (q_tr / mat.M)^2 + p_tr * (p_tr - pc)
    if f ≤ 0
        state.σ = σ_trial
    else
        # Closest-point: Solve for Δλ using Newton
        # Approx: Δλ = f / (denom with ∂f/∂σ : C : ∂g/∂σ + hardening)
        # Update p_c = pc * exp(Δλ * trace(partial_g) / (mat.λ_cc - mat.κ))
        Δλ = f / (2 * (q_tr / mat.M)^2 * (something))  # Full Newton in production
        state.σ = σ_trial - Δλ * (partial_f * C)
        state.α += Δλ * (2 * p_tr - pc)  # Vol part
    end
    return state.σ
end