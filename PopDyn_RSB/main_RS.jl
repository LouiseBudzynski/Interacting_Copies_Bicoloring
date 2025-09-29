include("functions_forallcodes.jl")
include("functions_RS.jl")
include("functions_RSB.jl")

function main(args)
    arg_Y = parse(Int64, args[1])
    arg_alpha = parse(Float64, args[2])
    arg_gamma = parse(Float64, args[3])
    arg_sp = parse(Int64, args[4])
    arg_damp_rs = parse(Float64, args[5])

    #set parameters:
    Y=arg_Y
    K=5
    α=arg_alpha
    two2Y=2^Y
    GAMMA=arg_gamma

    sp=arg_sp
    POPSIZE = 10^sp
    DAMP_RS = arg_damp_rs
    MAXITER = 500
    THCONV = 1e-9
    
    param=[Y, K, α, two2Y, GAMMA, POPSIZE, DAMP_RS, MAXITER, THCONV]
    namefile="run_RS_K"*string(K)*"_Y"*string(Y)*"_N1e"*string(sp)*"_alpha"*string(α)*"_gam"*string(GAMMA)*"_damprs"*string(DAMP_RS)*".txt"
    open(namefile, "w") do io
        writedlm(io, ["#param=[Y, K, α, two2Y, GAMMA, POPSIZE, DAMP_RS, MAXITER, THCONV]"])
        writedlm(io, [param])
    end

    #run RS code:
    println("#RS code: \n#1.iter 2.diff 3.q0 4.av_mess[0] 5.std_mess[0]")
    aveta_RS = zeros(two2Y);
    stdeta_RS = zeros(two2Y);
    pop_eta_RS_fill=init_pop(POPSIZE,Y,0.0)

    pop_eta_RS, etahat_incoming, difflist_RS, q0list_RS = RS_onepop(α,K,Y,GAMMA,POPSIZE,DAMP_RS,MAXITER,THCONV,copy(pop_eta_RS_fill),verbose=true)
    moms_mess_popu!(aveta_RS,stdeta_RS,pop_eta_RS)
    open(namefile, "a") do io
        writedlm(io, ["#aveta_RS"])
        writedlm(io, aveta_RS)
        writedlm(io, ["#stdeta_RS"])
        writedlm(io, stdeta_RS)
    end
        
    #run RS without damping:
    println("\n\n#RS code damping removed: \n#1.iter 2.diff 3.q0 4.av_mess[0] 5.std_mess[0]")

    pop_eta_RS, etahat_incoming, difflist_RS, q0list_RS = RS_onepop(α,K,Y,GAMMA,POPSIZE,0.0,MAXITER,THCONV,pop_eta_RS,verbose=true)
    moms_mess_popu!(aveta_RS,stdeta_RS,pop_eta_RS)
    open(namefile, "a") do io
        writedlm(io, ["#aveta_RS (damping removed)"])
        writedlm(io, aveta_RS)
        writedlm(io, ["#stdeta_RS (damping removed)"])
        writedlm(io, stdeta_RS)
    end
   return 0 
end
main(ARGS)