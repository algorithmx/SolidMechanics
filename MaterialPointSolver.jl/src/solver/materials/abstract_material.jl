# using Tensors  # Assuming Tensors.jl for tensor operations; adjust if different package is used

abstract type AbstractMaterial end

# MaterialState: Holds state variables for each material point
mutable struct MaterialState
    σ::SymmetricTensor{2,3,Float64}  # Current stress
    F::Tensor{2,3,Float64}           # Deformation gradient
    ε_p::SymmetricTensor{2,3,Float64} # Plastic strain (for small-strain) or other internals
    α::Float64                       # Hardening variable (scalar for isotropic)
    # Add more as needed, e.g., backstress for kinematic hardening
end

# Default constructor for MaterialState
MaterialState() = MaterialState(zeros(SymmetricTensor{2,3}), one(Tensor{2,3}), zeros(SymmetricTensor{2,3}), 0.0)

# Key function to override: Updates stress and state given strain increment
function stress_update(mat::AbstractMaterial, state::MaterialState, dstrain::SymmetricTensor{2,3,Float64}, dt::Float64)
    error("stress_update not implemented for $(typeof(mat))")
end

# Helper functions (can be shared)
function lame_parameters(E::Float64, ν::Float64)
    λ = E * ν / ((1 + ν) * (1 - 2ν))
    μ = E / (2 * (1 + ν))
    return λ, μ
end

function yield_function(mat::AbstractMaterial, σ::SymmetricTensor{2,3,Float64}, α::Float64)
    error("yield_function not implemented for $(typeof(mat))")
end

# ... Add more helpers like plastic_potential, return_mapping if needed