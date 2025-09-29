include("functions_forallcodes.jl")
include("functions_RS.jl")
include("functions_RSB.jl")

function main(args)
    arg_Y = parse(Int64, args[1])
    arg_alpha = parse(Float64, args[2])
    arg_gamma = parse(Float64, args[3])
    arg_sp = parse(Int64, args[4])
    arg_EPS = parse(Float64, args[5])
    arg_damp_rs = parse(Float64, args[6])
    arg_damp_rsb = parse(Float64, args[7])
    arg_nb_iter_rs = parse(Int64, args[8])
    arg_nb_iter_rsb = parse(Int64, args[9])

    #set parameters:
    Y=arg_Y
    K=5
    α=arg_alpha
    two2Y=2^Y
    GAMMA=arg_gamma

    EPS=arg_EPS
    sp=arg_sp
    POPSIZE = 10^sp
    DAMP_RS = arg_damp_rs
    DAMP_RSB = arg_damp_rsb
    MAXITER_RS = arg_nb_iter_rs
    MAXITER_RSB = arg_nb_iter_rsb
    THCONV = 1e-9
    
    param=[Y, K, α, two2Y, GAMMA, EPS, POPSIZE, DAMP_RS, DAMP_RSB, MAXITER_RS, MAXITER_RSB, THCONV]
    namefile="run_RSB_K"*string(K)*"_Y"*string(Y)*"_N1e"*string(sp)*"_alpha"*string(α)*"_gam"*string(GAMMA)*"_damprs"*string(DAMP_RS)*"_damprsb"*string(DAMP_RSB)*".txt"
    if EPS<1.0
        namefile="run_RSB_K"*string(K)*"_Y"*string(Y)*"_N1e"*string(sp)*"_alpha"*string(α)*"_gam"*string(GAMMA)*"_damprs"*string(DAMP_RS)*"_damprsb"*string(DAMP_RSB)*"_init"*string(EPS)*".txt"
    end

    open(namefile, "w") do io
        writedlm(io, ["#param=[Y, K, α, two2Y, GAMMA, EPS, POPSIZE, DAMP_RS, DAMP_RSB, MAXITER_RS, MAXITER_RSB, THCONV]"])
        writedlm(io, [param])
    end

    #run RS code:
    println("#RS code: \n#1.iter 2.diff 3.q0 4.av_mess[0] 5.std_mess[0]")
    aveta_RS = zeros(two2Y);
    stdeta_RS = zeros(two2Y);
    pop_eta_RS_fill=init_pop(POPSIZE,Y,0.0)

    pop_eta_RS, etahat_incoming, difflist_RS, q0list_RS = RS_onepop(α,K,Y,GAMMA,POPSIZE,DAMP_RS,MAXITER_RS,THCONV,copy(pop_eta_RS_fill),verbose=true)
    moms_mess_popu!(aveta_RS,stdeta_RS,pop_eta_RS)
    open(namefile, "a") do io
        writedlm(io, ["#aveta_RS"])
        writedlm(io, aveta_RS)
        writedlm(io, ["#stdeta_RS"])
        writedlm(io, stdeta_RS)
    end
        
    #run RSB code:
    println("\n\n#RSB code: \n#1.iter 2.diff 3.q0 4.av_messRS[0] 5.std_messRS[0] 6.q1 7.av_mess[0,0] 8.std_mess[0,0]")
    aveta = zeros(two2Y,Y+2);
    stdeta = zeros(two2Y,Y+2);
    pop_eta_fill=init_pop_rsb(pop_eta_RS,Y,EPS)

    pop_eta, etahat_incoming, difflist, q0list, q1list = RSB_onepop(α,K,Y,GAMMA,POPSIZE,DAMP_RSB,MAXITER_RSB,THCONV,copy(pop_eta_fill),verbose=true)
    moms_mess_popu_alln!(aveta,stdeta,pop_eta)
    open(namefile, "a") do io
        writedlm(io, ["#aveta"])
        writedlm(io, aveta)
        writedlm(io, ["#stdeta"])
        writedlm(io, stdeta)
    end
    if DAMP_RSB > 0
        println("\n\n#RSB code damping removed: \n#1.iter 2.diff 3.q0 4.av_messRS[0] 5.std_messRS[0] 6.q1 7.av_mess[0,0] 8.std_mess[0,0]")
        pop_eta, etahat_incoming, difflist, q0list, q1list = RSB_onepop(α,K,Y,GAMMA,POPSIZE,0.0,MAXITER_RSB,THCONV,pop_eta,verbose=true)
        moms_mess_popu_alln!(aveta,stdeta,pop_eta)
        open(namefile, "a") do io
            writedlm(io, ["#aveta (damping removed)"])
            writedlm(io, aveta)
            writedlm(io, ["#stdeta (damping removed)"])
            writedlm(io, stdeta)
        end
    end
   return 0 
end
main(ARGS)