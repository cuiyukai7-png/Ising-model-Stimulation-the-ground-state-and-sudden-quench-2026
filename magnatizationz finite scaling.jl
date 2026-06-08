using DelimitedFiles
using Plots

let
  # 1. Define your system sizes and the folder path
  N_values = [50, 100, 150, 200, 250]
  base_path = "/Users/cuiyukai/Desktop/Scientific Research Training/Data/DMRG/"
  
  # 2. Define our custom, achromat-friendly crimson gradient
  # Brightness strictly decreases so it is perfectly readable in grayscale
  custom_colors = [
      "#F5A3A9", # N=50  (Lightest)
      "#EE6D75", # N=100 (Light)
      "#E63946", # N=150 (Our original base crimson)
      "#A02731", # N=200 (Dark)
      "#5A161C"  # N=250 (Darkest/Almost black)
  ]
  
  println("Generating multi-size accessible plot...")

  # 3. Initialize the EMPTY plot
  # Note: I removed 'palette' since we are feeding colors manually now
  p = plot(title = "Phase Diagram of 1D Ising Model",
           xlabel = "Interaction Strength (J/h)",
           ylabel = "Magnetization ⟨Z⟩",
           framestyle = :box, 
           grid = true, gridalpha = 0.3, gridstyle = :dash,
           fontfamily = "Computer Modern", 
           tickfontsize = 10, guidefontsize = 12, titlefontsize = 14,
           dpi = 300, margin = 5Plots.mm, 
           legend = :topleft)           

  # 4. Loop through using enumerate() to get both the index (i) and the value (N)
  for (i, N) in enumerate(N_values)
    
    # Construct the exact file name
    filename = base_path * "DMRG of Ising model with N=" * string(N) * ".txt"
    
    # Load the data
    loaded_data = readdlm(filename, ',') 
    x_data = loaded_data[:, 1]
    y_data = loaded_data[:, 2]
    
    # ADD to the existing plot
    # We assign linecolor using our custom array and the current loop index 'i'
    plot!(p, x_data, y_data, 
          label = "N = $N", 
          linewidth = 2.5, 
          linecolor = custom_colors[i]) 
    
  end

  # 5. Display the final combined picture
  display(p)
  
  # Optional: Save the combined plot to your DMRG folder
  # savefig(p, base_path * "Finite_Size_Scaling_Plot.png")
  println("Plotting complete!")
end
