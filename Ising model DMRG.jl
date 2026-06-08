using ITensors, ITensorMPS
using Plots

let
  N = 100
  c = div(N, 2) 
  s = siteinds("Qubit", N; conserve_qns=false)
  
  h = 1.0 
  # Finer steps (0.01) makes the final line much smoother near the critical point
  J_values = -2.0:0.01:2.0
  
  # DMRG parameters
  nsweeps = 5
  maxdim = [10, 20, 100, 200, 200]
  cutoff = [1E-8]
  
  psi0 = randomMPS(s)
  
  # Create empty arrays to hold our plot data
  x_data = Float64[]
  y_data = Float64[]
  
  println("Running DMRG parameter sweep... Please wait.")
  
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
    
    # 3. THE FIX: The tiny Z-direction Pinning Field to break symmetry
    for j in 1:N
      os += -1E-8, "Z", j 
    end
    
    H = MPO(os, s) 
    
    # Run DMRG to find ground state
    energy, psi = dmrg(H, psi0; nsweeps, maxdim, cutoff, outputlevel=0)
    
    # Measure <Z> at the center site
    sigma_z = expect(psi, "Z"; sites=c)
    
    # Save the results into our arrays
    push!(x_data, J/h)
    push!(y_data, abs(sigma_z))
    
    # Pass the current state to the next step as a guess (warm start)
    psi0 = psi 
  end
  

println("Sweep complete! Generating publication-ready plot...")
  
  # 3. Create the "Publication-Ready" plot
  p = plot(x_data, y_data, 
           title = "1D Ising Model Phase Diagram",
           xlabel = "Interaction Strength (J/h)",
           ylabel = "Magnetization ⟨z⟩",
           
           # Line aesthetics
           linewidth = 3, 
           linecolor = "#E63946",   # A vibrant, professional crimson red
           
           # Frame and Grid setup
           framestyle = :box,       # Draws a full box around the graph
           grid = true,
           gridalpha = 0.3,         # Makes the grid semi-transparent
           gridstyle = :dash,
           
           # Typography
           fontfamily = "Computer Modern", 
           tickfontsize = 10,       # Numbers on the axes
           guidefontsize = 12,      # Axis labels
           titlefontsize = 14,      # Main title
           
           # Export Quality
           dpi = 300,               # High resolution (300 dots per inch)
           margin = 5Plots.mm,      # Gives the edges some breathing room
           legend = false)
           
  # 4. Display the plot in your editor
  display(p)
  
  # Optional: Save the beautiful plot directly to your computer!
  # savefig(p, "Ising_Phase_Diagram_HighRes.png")
end