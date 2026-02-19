# [1] Taheri, Ehsan, and John L. Junkins. "Generic smoothing for optimal bang-off-bang spacecraft maneuvers." Journal of Guidance, Control, and Dynamics 41, no. 11 (2018): 2470-2475.

using BoundaryValueDiffEq, Plots, JLD2, CSV, DataFrames

function f!(du, chi, p, t)
    # Extract global parameters (pass these via p or define as globals if necessary)
    global T, rho, uMax

    # Compute the right-hand side of the system
    tau   = 1/(1 + exp(-chi[9]))
    du[1] = T * tau * chi[2]
    # du[2] = T * tau * ((1 - chi[1]^2) * chi[2] - chi[1] + uMax * sign(chi[4]))
    du[3] = T * tau * (2 * chi[1] * chi[2] + 1) * chi[4]
    du[4] = T * tau * (-chi[3] + (chi[1]^2 - 1) * chi[4])
    du[5] = -T * (1 - tau) * chi[6]
    # du[6] = -T * (1 - tau) * ((1 - chi[5]^2) * chi[6] - chi[5] - uMax * sign(chi[8]))
    du[7] = -T * (1 - tau) * (2 * chi[5] * chi[6] + 1) * chi[8]
    du[8] = -T * (1 - tau) * (-chi[7] + (chi[5]^2 - 1) * chi[8])
    du[9] = 0 # For unknwon parameter tau

    # See [1] for the numerical technique (smoothing) applied below.
    du[2] = T * tau * ((1 - chi[1]^2) * chi[2] - chi[1] + uMax * tanh(chi[4] / rho))
    du[6] = -T * (1 - tau) * ((1 - chi[5]^2) * chi[6] - chi[5] - uMax * tanh(chi[8] / rho))
end

# Define boundary conditions
function bc!(resid, sol, p, t)
    solₜ₁ = sol(0.0)
    solₜ₂ = sol(1.0)
    resid[1] = solₜ₁[1] - xi[1]
    resid[2] = solₜ₁[2] - xi[2]
    resid[3] = solₜ₁[5] - xf[1]
    # resid[4] = solₜ₁[6] - xf[2] # Free/Fixed x2f
    resid[5] = solₜ₂[1] - solₜ₂[5]
    resid[6] = solₜ₂[2] - solₜ₂[6]

    resid[7] = solₜ₁[3]^2 + solₜ₁[4]^2 - 1
    resid[8] = solₜ₁[7]^2 + solₜ₁[8]^2 - 1
end


# Define parameters
global T, xi, xf, rho, uMax
uMax = 1.0
T = 4.0
xi = [2, 2]
xf = [0.0, 0.0]
# xf = [0.6, -0.9]

# T = 1.0
# xi = [1.5, 1.5]
# xf = [0.0, 0.0]

# rho = 0.01 # fixed xf
# rho = 0.03 # free x2f; x1f = 0.6
rho = 0.04 # free x2f; x1f = 0.0

xspan = (0.0, 1.0)
u_guess = ones(9)

prob = BVProblem(BVPFunction(f!, bc!; bcresid_prototype = zeros(9)), u_guess, xspan)
sol = solve(prob, MIRK4(), dt = 0.01)


# Save data
ts = sol.t
us = hcat(sol.u...)
df = DataFrame(:t => ts)
for j in 1:size(us, 1) 
    df[!, "u$j"] = us[j, :]
end
mkpath("results/data")
CSV.write("results/data/VDP_origin_free_x2_rho=0.04.csv", df)

# Plot
vars_to_plot = [1, 2, 3, 4, 5, 6, 7, 8]  # Choose indices (e.g., u₁, u₃, u₅)

p = plot()
for i in vars_to_plot
    ui = [u[i] for u in sol.u]
    plot!(ts, ui, label="u$i")
end

display(sol)
display(p)
println("Press Enter to exit...")
readline()