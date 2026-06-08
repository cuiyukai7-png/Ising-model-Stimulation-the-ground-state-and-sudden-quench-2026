using ITensors, ITensorMPS
using Plots

let
  N = 100
  c = div(N, 2)
  tau = 0.05
  ttotal = 10.0
  cutoff = 1E-8
  
  # 1. Define the Pre-Quench State (The Old Universe)
  s = siteinds("Qubit", N; conserve_qns=false)
  
  # We start perfectly in the ground state of J=0, h=1.
  # All spins are pointing in the +X direction.
  psi = MPS(s, n -> "+") 
  
  # 2. Define the Post-Quench Hamiltonian (The New Universe)
  # We instantly teleport the system to a strong interaction regime
  J_final = 2.0
  h_final = 1.0
  
  println("Building static Trotter gates...")
  
  # 3. Build Trotter Gates OUTSIDE the time loop!
  gates = ITensor[]
  for j in 1:(N - 1)
    s1 = s[j]
    s2 = s[j + 1]
    
    coef1 = (j == 1) ? h_final : h_final / 2.0
    coef2 = (j == N - 1) ? h_final : h_final / 2.0
    
    # The Hamiltonian uses the static J_final
    hj = -J_final * op("Z", s1) * op("Z", s2) - 
         coef1 * op("X", s1) * op("Id", s2) - 
         coef2 * op("Id", s1) * op("X", s2)
         
    push!(gates, exp(-im * tau / 2.0 * hj))
  end
  append!(gates, reverse(gates))
  
  t_data = Float64[]
  z_data = Float64[]
  
  println("Running time evolution... Please wait.")
  
  # 4. The Time-Evolution Loop
  for t in 0.0:tau:ttotal
    # Measure the magnetization
    sigma_z = expect(psi, "Z"; sites=c)
    push!(t_data, t)
    push!(z_data, sigma_z)
    
    # Evolve the system using the pre-built, static gates
    psi = apply(gates, psi; cutoff)
    normalize!(psi)
  end
  
  println("Evolution complete! Generating plot...")
  
  # 5. Plot the result (Publication Formatting)
  p = plot(t_data, z_data,
           title = "Sudden Quench Dynamics",
           xlabel = "Time (t)",
           ylabel = "Magnetization ⟨σᶻ⟩",
           linewidth = 3,
           linecolor = "#E63946",
           framestyle = :box,
           grid = true,
           gridalpha = 0.3,
           fontfamily = "Computer Modern",
           legend = false)
           
  display(p)
end