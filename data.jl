using ITensors, ITensorMPS
using DelimitedFiles

let
  # Run all 5 cases
  N_values = [50, 100, 150, 200, 250]
  
  # Your new target directory 
  base_path = "/Users/cuiyukai/Desktop/Scientific Research Training/Data/Entanglement entropy/DMRG data/"
  
  h = 1.0 
  J_values = 0.0:0.005:2.0
  
  # DMRG parameters
  nsweeps = 5
  maxdim = [10, 20, 100, 200, 200]
  cutoff = [1E-8]
  
  for N in N_values
    println("\n========================================")
    println("Starting DMRG (Entropy) for N = $N...")
    
    c = div(N, 2) # The center site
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
      
      # PINNING FIELD HAS BEEN COMPLETELY REMOVED!
      
      H = MPO(os, s) 
      
      # Run DMRG to find the ground state
      energy, psi = dmrg(H, psi0; nsweeps, maxdim, cutoff, outputlevel=0)
      
      # --- CALCULATE ENTANGLEMENT ENTROPY ---
      
      # 1. Shift the orthogonality center to the middle site
      orthogonalize!(psi, c)
      
      # 2. Perform SVD to cut the bond between the left and right halves
      U, S, V = svd(psi[c], uniqueinds(psi[c], psi[c+1]))
      
      # 3. Extract the singular values
      u_ind = commonind(S, U)
      v_ind = commonind(S, V)
      
      SvN = 0.0
      for n in 1:dim(u_ind)
        p = S[u_ind=>n, v_ind=>n]^2  # The probability is the singular value squared
        if p > 1e-12                 # Prevent log(0) errors for near-zero values
          SvN -= p * log(p)
        end
      end
      
      # Save the J/h and Entropy values
      push!(x_data, J/h)
      push!(y_data, SvN)
      
      # Warm start
      psi0 = psi 
    end
    
    # Save the entropy data directly into your folder
    data_matrix = hcat(x_data, y_data)
    save_path = base_path * "DMRG Entropy of Ising model with N=" * string(N) * ".txt"
    writedlm(save_path, data_matrix, ',')
    
    println("Saved entropy data to: ", save_path)
  end
  
  println("\nAll entropy simulations complete!")
end