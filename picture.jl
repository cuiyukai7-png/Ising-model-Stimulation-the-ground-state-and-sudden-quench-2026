using Plots
using DelimitedFiles

# 1. Tell Julia exactly where your saved data is
data_address = "/Users/cuiyukai/Desktop/Scientific Research Training/Data/TEBD/quench_results_J1=5.0,J2=1.5-4.5.txt"
println("Loading data from hard drive...")
data = readdlm(data_address)

# 2. Extract the columns
t_data = data[:, 1]
z_lines = data[:, 2:5] 

println("Generating customized beautiful plot with middle arrows...")

# Find the exact middle index of your time array
mid_idx = div(length(t_data), 2)

# Define our custom crimson gradient (Lightest to Darkest)
crimson_gradient = ["#F4A5A8" "#ED6F75" "#E63946" "#A31A24"]

# Define 4 different arrow styles (Note the spaces between them to make a row vector!)
custom_arrows = [arrow(:open, 1.5) arrow(:closed, 1.5) arrow(:open, 2.5) arrow(:closed, 2.5)]

# 3. Draw the FIRST HALF of the picture (WITH arrows)
p = plot(t_data[1:mid_idx], z_lines[1:mid_idx, :], 
         
         labels = ["J = 1.0" "J = 2.0" "J = 3.0" "J = 4.0"],
         
         title = "Sudden Quench Dynamics (Starting at J = 5.0)",
         xlabel = "Time (t)",
         ylabel = "Magnetization ⟨z⟩",
         linewidth = 2.5, 
         
         # Apply our custom crimson red colors
         linecolor = crimson_gradient, 
         
         # Apply our custom arrows!
         arrow = custom_arrows,
         
         framestyle = :box,
         grid = true,
         gridalpha = 0.3,
         fontfamily = "Computer Modern",
         
         legend = :topleft, 
         
         dpi = 300) 

# 4. Draw the SECOND HALF of the picture (WITHOUT arrows)
# We use `plot!` to add this to the existing canvas.
# Setting `label = ""` ensures these line segments don't create duplicate legend entries.
plot!(p, t_data[mid_idx:end], z_lines[mid_idx:end, :],
      label = "", 
      linewidth = 2.5,
      linecolor = crimson_gradient)
         
# 5. Display the plot in VS Code
display(p)

# 6. Save the final picture
picture_address = "/Users/cuiyukai/Desktop/Scientific Research Training/Data/TEBD/Quench_Graph_J1=5.0,J2>1.png"
savefig(p, picture_address)
println("Picture saved successfully to your folder!")
