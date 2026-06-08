using DelimitedFiles
using Plots

let
  # 1. Setup paths and parameters
  N_values = [50, 100, 150, 200, 250]
  inv_N = 1.0 ./ N_values # X-axis for scaling plot
  
  # Your target directory
  base_path = "/Users/cuiyukai/Desktop/Scientific Research Training/Data/Entanglement entropy/DMRG data/"
  
  # Achromat-friendly crimson gradient
  custom_colors = ["#F5A3A9", "#EE6D75", "#E63946", "#A02731", "#5A161C"]
  plot_font = "Computer Modern"
  
  println("Processing entropy data for scaling analysis...\n")

  # 2. Setup the empty plots for multi-panel display
  
  # --- P1: Phase Picture (S vs J/h) ---
  p1 = plot(title = "(a) Entanglement Entropy Phase Diagram",
            xlabel = "Interaction Strength (J/h)",
            ylabel = "Entanglement Entropy (S)",
            framestyle = :box, grid = true, gridalpha = 0.3, gridstyle = :dash,
            fontfamily = plot_font, tickfontsize = 10, guidefontsize = 12, 
            titlefontsize = 13, dpi = 300, margin = 5Plots.mm,
            legend = :topleft)

  # --- P2: Finite-Size Scaling (Peak locations vs 1/N) ---
  p2 = plot(title = "(b) Finite-Size Scaling",
            xlabel = "Inverse System Size (1/N)",
            ylabel = "Numerical Critical Point Jc(N)",
            framestyle = :box, grid = true, gridalpha = 0.3, gridstyle = :dash,
            fontfamily = plot_font, tickfontsize = 10, guidefontsize = 12, 
            titlefontsize = 13, dpi = 300, margin = 5Plots.mm,
            xlims = (0.0, maximum(inv_N) * 1.15), # Slightly widened to fit the text labels
            legend = :bottomright) # Moved legend so it doesn't cover the N=50 label

  # Array to store the extracted x-coordinates of the entropy peaks
  entropy_peak_locations = Float64[]

  # 3. Loop through and process each dataset
  for (i, N) in enumerate(N_values)
    filename = base_path * "DMRG Entropy of Ising model with N=" * string(N) * ".txt"
    
    loaded_data = readdlm(filename, ',')
    x_data = loaded_data[:, 1]
    y_data = loaded_data[:, 2] 
    
    # --- Action for Picture 1: Add raw lines ---
    plot!(p1, x_data, y_data, 
          label = "N = $N", 
          linewidth = 2.5, 
          linecolor = custom_colors[i])

    # --- Action for Picture 2: Find the peak location ---
    peak_idx = argmax(y_data)
    push!(entropy_peak_locations, x_data[peak_idx])
  end

  # 4. Perform Linear Regression for Picture 2 (A \ y)
  A = hcat(ones(length(inv_N)), inv_N) 
  fit_results = A \ entropy_peak_locations
  intercept_critical_point = fit_results[1]
  slope = fit_results[2]

  # 5. Build Picture 2 (Finite-Size Scaling Plot)
  
  # Plot the fitted regression line
  x_line = range(0.0, maximum(inv_N) * 1.15, length=100)
  y_line = intercept_critical_point .+ slope .* x_line
  plot!(p2, x_line, y_line, 
        label = "Linear Fit", linewidth = 2, 
        linecolor = "#E63946", linestyle = :dash)
        
  # Plot the extrapolated thermodynamic limit (Star at x=0)
  scatter!(p2, [0.0], [intercept_critical_point], 
           label = "Jc(∞) ≈ $(round(intercept_critical_point, digits=4))", 
           markershape = :star5, markersize = 10, 
           markercolor = "#E63946", markerstrokewidth=0)
           
  # Plot the actual data points (Circles)
  scatter!(p2, inv_N, entropy_peak_locations, 
           label = "Entropy Peaks", 
           markershape = :circle, markersize = 6, 
           markercolor = :white, markerstrokewidth=2, 
           markerstrokecolor = "#E63946")

  # --- NEW: Add the N labels next to each point ---
  for (i, N) in enumerate(N_values)
    # We add a tiny offset to the Y coordinate so the text floats above the circle
    # The `:bottom` alignment anchors the bottom of the text to the coordinate
    y_offset = 0.002 
    annotate!(p2, inv_N[i], entropy_peak_locations[i] + y_offset, 
              text("N=$N", 9, :bottom, plot_font, :black))
  end

  # 6. Combine and display both pictures side-by-side
  final_plot = plot(p1, p2, layout = (1, 2), size = (1200, 500))
  display(final_plot)
  
  println("\nPlotting complete! Labels added successfully.")
end