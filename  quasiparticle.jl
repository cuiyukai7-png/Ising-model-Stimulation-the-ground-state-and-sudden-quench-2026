using ITensors, ITensorMPS
using DelimitedFiles

let
  N = 20
  c = div(N, 2) 
  s = siteinds("Qubit", N; conserve_qns=false)
  
  # --- Step 1: State Preparation (The "Before") ---
  println("Step 1: Finding initial ground state...")
  h = 1.0 
  J1_initial = 0.5
  
  os_init = OpSum()
  for j in 1:(N - 1)
    os_init += -J1_initial, "Z", j, "Z", j + 1
  end
  for j in 1:N
    os_init += -h, "X", j
  end
  os_init += -1E-6, "Z", 1 
  
  H_initial = MPO(os_init, s)
  
  psi0 = randomMPS(s)
  nsweeps = 5
  maxdim_dmrg = [10, 20, 100, 200, 200]
  cutoff = 1E-8
  
  _, psi = dmrg(H_initial, psi0; nsweeps, maxdim=maxdim_dmrg, cutoff, outputlevel=0)
  
  
  # --- Step 2: The Quench (The "Sudden Change") ---
  println("Step 2: Constructing the quench Hamiltonian...")
  J1_final = 0.5
  J2_final = 0.9  
  
  os_final = OpSum()
  for j in 1:(N - 1)
    os_final += -J1_final, "Z", j, "Z", j + 1
  end
  for j in 1:(N - 2)
    os_final += -J2_final, "Z", j, "Z", j + 2
  end
  for j in 1:N
    os_final += -h, "X", j
  end
  
  H_final = MPO(os_final, s)
  
  
  # --- Step 3: Time Evolution (TDVP) ---
  println("Step 3: Running TDVP time evolution...")
  
  dt = 0.05           
  t_max = 5.0         
  n_steps = Int(t_max / dt)
  
  t_data = Float64[]
  obs_data = Float64[] # Changed from z_data to obs_data for clarity
  
  # Calculate initial t=0 Entanglement Entropy
  orthogonalize!(psi, c)
  U, S_mat, V = svd(psi[c], (linkind(psi, c-1), siteind(psi, c)))
  SvN_init = 0.0
  for n in 1:dim(S_mat, 1)
      p = S_mat[n, n]^2
      if p > 1E-12
          SvN_init -= p * log(p)
      end
  end
  
  push!(t_data, 0.0)
  push!(obs_data, SvN_init)
  
  # Loop over time
  for step in 1:n_steps
    psi = tdvp(H_final, -im * dt, psi; maxdim=200, cutoff=1E-8, outputlevel=0)
    
    current_time = step * dt
    
    # --- CORRECTION: Entanglement Entropy via SVD ---
    orthogonalize!(psi, c)
    l_link = linkind(psi, c-1)
    s_site = siteind(psi, c)
    U, S_mat, V = svd(psi[c], (l_link, s_site))
    
    SvN = 0.0
    for n in 1:dim(S_mat, 1)
        p = S_mat[n, n]^2
        if p > 1E-12
            SvN -= p * log(p)
        end
    end
    
    push!(t_data, current_time)
    push!(obs_data, SvN) 
    
    if step % 10 == 0
      println("  Evolved to t = ", round(current_time, digits=2), " | S = ", round(SvN, digits=4))
    end
  end
  
  println("Quench complete! Saving data to disk...")
  
  data_matrix = hcat(t_data, obs_data)
  save_path = "/Users/cuiyukai/Desktop/Scientific Research Training/Data/DMRG/quench_dynamics_data.csv"
  writedlm(save_path, data_matrix, ',')
  
  println("Data successfully saved to: \n", save_path)
end