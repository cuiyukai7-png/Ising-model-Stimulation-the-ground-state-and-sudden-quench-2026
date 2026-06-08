using ITensors, ITensorMPS
using DelimitedFiles

# Put everything inside a 'let' block to fix the scope error!
let 
    # ---------------------------------------------------------
    # 1. SETUP & DMRG (Run exactly ONCE)
    # ---------------------------------------------------------
    N = 100
    c = div(N, 2) 
    s = siteinds("Qubit", N; conserve_qns=false)

    h = 1.0 
    J_initial = 1.10
    h_pin = 0.001

    println("Preparing the single initial ground state (J = $J_initial)...")

    os = OpSum()
    for j in 1:(N - 1)
      os += -J_initial, "Z", j, "Z", j + 1
    end
    for j in 1:N
      os += -h, "X", j
      os += -h_pin, "Z", j 
    end
    H_init = MPO(os, s) 

    psi_ground = randomMPS(s)
    energy, psi_ground = dmrg(H_init, psi_ground; nsweeps=5, maxdim=[10, 20, 100, 200], cutoff=1E-8, outputlevel=0)

    println("Initial state frozen! Starting magnetization: ", round(expect(psi_ground, "Z"; sites=c), digits=4))

    # ---------------------------------------------------------
    # 2. EXPERIMENT SETUP
    # ---------------------------------------------------------
    J_final_cases = [0.98, 0.91, 0.90, 0.89, 0.50]
    tau = 0.02
    ttotal = 5.0
    cutoff_tebd = 1E-8

    t_array = collect(0.0:tau:ttotal)
    master_data = reshape(t_array, length(t_array), 1)

    # ---------------------------------------------------------
    # 3. RUN QUENCHES & COLLECT DATA
    # ---------------------------------------------------------
    for J_final in J_final_cases
        println("Running quench for target universe J = $J_final...")
        
        psi_current = copy(psi_ground)
        
        gates = ITensor[]
        for j in 1:(N - 1)
            s1 = s[j]
            s2 = s[j + 1]
            
            coef_X1 = (j == 1) ? h : h / 2.0
            coef_X2 = (j == N - 1) ? h : h / 2.0
            
            coef_Z1 = (j == 1) ? h_pin : h_pin / 2.0
            coef_Z2 = (j == N - 1) ? h_pin : h_pin / 2.0
            
            hj = -J_final * op("Z", s1) * op("Z", s2) - 
                 coef_X1 * op("X", s1) * op("Id", s2) - 
                 coef_X2 * op("Id", s1) * op("X", s2) -
                 coef_Z1 * op("Z", s1) * op("Id", s2) - 
                 coef_Z2 * op("Id", s1) * op("Z", s2)
                 
            push!(gates, exp(-im * tau / 2.0 * hj))
        end
        append!(gates, reverse(gates))
        
        z_data = Float64[]
        for t in t_array
            push!(z_data, expect(psi_current, "Z"; sites=c))
            
            psi_current = apply(gates, psi_current; cutoff=cutoff_tebd)
            normalize!(psi_current)
        end
        
        # Adding to master_data also caused an error without the 'let' block!
        master_data = hcat(master_data, z_data)
    end

    # ---------------------------------------------------------
    # 4. SAVE TO MAC HARD DRIVE
    # ---------------------------------------------------------
    println("Physics complete! Building directories and saving file...")

    folder_address = "/Users/cuiyukai/Desktop/Scientific Research Training/Data/TEBD"
    mkpath(folder_address)
    
    data_address = folder_address * "/quench_results:J1>1,J2<1.txt"
    writedlm(data_address, master_data)

    println("Success! Data safely saved to: ", data_address)
    
end 