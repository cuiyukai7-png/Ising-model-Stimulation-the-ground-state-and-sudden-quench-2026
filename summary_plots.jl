using Plots
using DelimitedFiles

# 1. Define the base directory where your 2rd_data is stored
base_dir = "/Users/cuiyukai/Desktop/Scientific Research Training/Data/TEBD/2rd_data/"

# 2. Define your global styles
crimson_gradient = ["#FAD0D2" "#F4A5A8" "#ED6F75" "#E63946" "#A31A24"]
custom_arrows = [arrow(:open, 1.0) arrow(:closed, 1.5) arrow(:open, 2.0) arrow(:closed, 2.5) arrow(:closed, 3.0)]
alpha_labels = ["α = 0.2" "α = 0.9" "α = 1.0" "α = 1.1" "α = 5.0"]

println("Building the 4 subplots...")

# 3. Create a helper function to draw the arrowed plots for any given file
function create_subplot(filename, plot_title, show_legend)
    data = readdlm(base_dir * filename)
    t_data = data[:, 1]
    z_lines = data[:, 2:6] 
    
    mid_idx = div(length(t_data), 2)
    
    # First half (with arrows)
    p = plot(t_data[1:mid_idx], z_lines[1:mid_idx, :], 
             labels = show_legend ? alpha_labels : "", # Only show legend if requested
             title = plot_title,
             xlabel = "Time (t)",
             ylabel = "Magnetization ⟨Z⟩",
             linewidth = 2.5, 
             linecolor = crimson_gradient, 
             arrow = custom_arrows,
             framestyle = :box,
             grid = true,
             gridalpha = 0.3,
             fontfamily = "Computer Modern",
             legend = show_legend ? :bottomleft : false) 
             
    # Second half (without arrows)
    plot!(p, t_data[mid_idx:end], z_lines[mid_idx:end, :],
          label = "", 
          linewidth = 2.5,
          linecolor = crimson_gradient)
          
    return p
end

# 4. Generate the 4 individual plots
# We only turn the legend 'true' for the first plot to keep the final grid uncluttered
p1 = create_subplot("quench_results_J1<1,J2<1.txt", "TEBD Quench Dynamics(J1<1 J2<1)", true)
p2 = create_subplot("quench_results_J1>1,J2<1.txt", "TEBD Quench Dynamics(J1>1 J2<1)", false)
p3 = create_subplot("quench_results_J1<1,J2>1.txt", "TEBD Quench Dynamics(J1<1 J2>1)", false)
p4 = create_subplot("quench_results_J1>1,J2>1.txt", "TEBD Quench Dynamics(J1>1 J2>1)", false)

println("Stitching into a 2x2 grid...")

# 5. Combine them into the final master layout
master_plot = plot(p1, p2, p3, p4, 
                   layout = (2, 2), 
                   size = (1200, 1000), # Large canvas for high resolution
                   dpi = 300,
                   margin = 5Plots.mm)

display(master_plot)

# 6. Save the master picture
save_path = base_dir * "Master_TEBD_Quench_Grid.png"
savefig(master_plot, save_path)
println("Master picture saved successfully to: ", save_path)