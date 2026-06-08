using ITensors, ITensorMPS
using DelimitedFiles

let
  # Run all 5 cases in one go
  N_values = [50, 100, 150, 200, 250]
  
  base_path = "/Users/cuiyukai/Desktop/Scientific Research Training/Data/DMRG/"
  
  h = 1.0 
  J_values = 0.0:0.005:2.0
  
  # DMRG parameters
  nsweeps = 5
  maxdim = [10, 20, 100, 200, 200]
  cutoff = [1E-8]
  
  for N in N_values
    println("\n========================================")
    println("Starting DMRG for N = $N...")
    
    c = div(N, 2) 
    s = siteinds("Qubit", N; conserve_qns=false)
    psi0 = randomMPS(s)
    
    x_data = Float64[]
    y_data = Float64[]
    
    for J in J_values
      os = OpSum()
      
      # 1. The main Z-Z interaction
      for j in 1:(N - 1)
        os += -J, "Z", j, "Z", j + 1
      end
      
      # 2. The Transverse X field
      for j in 1:N
        os += -h, "X", j
      end
      
      # 3. THE NEW FIX: Edge Pinning
      # A tiny field applied ONLY to the first site
      os += -1E-6, "Z", 1
      
      H = MPO(os, s) 
      
      # Run DMRG to find ground state
      energy, psi = dmrg(H, psi0; nsweeps, maxdim, cutoff, outputlevel=0)
      
      # Measure <Z> at the center site
      sigma_z = expect(psi, "Z"; sites=c)
      
      push!(x_data, J/h)
      push!(y_data, abs(sigma_z))
      
      # Warm start
      psi0 = psi 
    end
    
    # Save the corrected data directly into your folder with the new 2nd-edition name
    data_matrix = hcat(x_data, y_data)
    save_path = base_path * "DMRG 2nd-edition of Ising model with N=" * string(N) * ".txt"
    writedlm(save_path, data_matrix, ',')
    
    println("Saved corrected data to: ", save_path)
  end
  
  println("\nAll simulations complete! You can now rerun the scaling analysis with the 2nd-edition data.")
end