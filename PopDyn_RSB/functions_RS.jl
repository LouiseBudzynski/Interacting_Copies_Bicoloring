#------------------------------#------------------------------#------------------------------#------------------------------#
#functions for RS cavity update on any graphs
#update eta
function update_eta_RS!(newarr::Vector{Float64},
    incom_etahat::Matrix{Float64},
    d::Int64,
    y::Int64,
    twotoy::Int64,
    gamma::Float64, 
    valn::Vector{Int64}; 
    verbose=false)

    newarr .= 0.0
    for val in 0:twotoy-1
        tmp = Phi(val, gamma, y, valn, verbose=verbose)
        for i in 1:d
            tmp *= incom_etahat[i,val+1]*twotoy
        end
        if (verbose) @show val, tmp end
        newarr[val+1]=tmp
    end
    newarr ./=sum(newarr)
    return 0
end
#update etahat slow version
function update_etahat_RS_slow!(newarr::Vector{Float64}, 
    incom_eta::Matrix{Float64},
    sumarray::Vector{Int64}, 
    k::Int64,
    y::Int64,
    twotoy::Int64;
    verbose=false)

    newarr .=0.0
    for tval in Iterators.product(fill(0:twotoy-1,k)...)
        if bicol_clause_slow(tval,sumarray, k, y)
            tmp = 1.0
            for deg=1:(k-1)
                tmp*=incom_eta[deg,tval[deg]+1]
            end
            newarr[tval[k]+1]+=tmp
            if (verbose) @show tval, tmp end
        end
    end
    newarr ./=sum(newarr)
    return 0
end
#update etahat with convolutions (faster)
function conv_OR_permut!(newarr::Vector{Float64}, 
    arr1::Vector{Float64}, 
    arr2::Vector{Float64}, X::Int64)

    newarr .= 0.0
    l = length(newarr)
    if ((l != length(arr1)) || l != length(arr2)) error("wrong size arrays in convolution") end
    for i1 in 1:l
        val1 = i1-1
        val1 = val1 ⊻ X
        for i2 in 1:l
            val2 = i2-1
            z = val1 | val2
            newarr[z+1] += arr1[i1]*arr2[i2]
        end
    end
    return 0
end
function update_etahat_RS!(newarr::Vector{Float64},
    tmparr::Vector{Float64},
    convarr::Vector{Float64},
    incom_eta::Matrix{Float64},
    neutconv::Vector{Float64},
    twotoy::Int64,
    k::Int64;
    verbose=false)
    for ind in 1:twotoy
        X = ind - 1
        copyarr!(convarr,neutconv,twotoy)
        for i in 1:(k-1)
            conv_OR_permut!(tmparr,incom_eta[i,:],convarr,X)
            copyarr!(convarr,tmparr,twotoy)
        end
        newarr[ind]=tmparr[twotoy]
    end
    newarr ./=sum(newarr)
    return 0
end
#compute moments
function moms_mess_popu!(avmess::Vector{Float64}, 
    stdmess::Vector{Float64}, 
    popu::Matrix{Float64})

    (sp, tY)=size(popu)
    for i=1:tY
        avmess[i]=0.0
        stdmess[i]=0.0
        for j=1:sp
            avmess[i]+=popu[j,i]
            stdmess[i]+=popu[j,i]^2
        end
        avmess[i]/=sp
        stdmess[i]/=sp
        stdmess[i]= sqrt(abs(stdmess[i]-avmess[i]^2))
    end
    return 0
end
#compute inter-state overlap (just need the RS population)
function compute_RS_overlap(popu::Matrix{Float64},val::Int64,y::Int64)
    (sp, tY)=size(popu)
    if (val>y-1 || val<0) error("val should be 0<=val<=y-1") end
    localMask=1<<val
    res=0.0
    for i in 1:sp
        tmp=0.0
        for conf in 0:tY-1
            sgn = (conf & localMask != 0) ? 1 : -1
            tmp += sgn*popu[i,conf+1]
        end
        res+=tmp*tmp
    end
    return res/sp
end

#compute meanPR
function posBiased(val::Int64, arr::Vector{Float64})
    localMask = 1<<val
    tY = length(arr)
    #@show localMask, tY
    posProb=0.0
    for conf in 0:tY-1
        if (conf & localMask != 0)
            #@show (conf & localMask != 0)
            posProb += arr[conf+1]
        end
    end
    return posProb
end
function compute_meanPR(popu::Matrix{Float64}, y::Int64)
    (sp, tY)=size(popu)
    meanPR=0.0
    for i=1:sp
        for j=0:y-1
            pProb=posBiased(j,popu[i,:])
            #@show i, j, pProb
            meanPR += pProb*pProb + (1.0-pProb)*(1.0-pProb)
        end
    end
    return meanPR/(sp*y)
end
function init_pop(popsize::Int64,y::Int64,w::Float64)
    two2Y=1<<y
    #init population: 
    pop = rand(popsize,two2Y).*w.+0.5
    pop = pop ./ sum(pop, dims=2)
    return pop
end

#RS update
function RS_onepop(alpha::Float64, 
    k::Int64,
    y::Int64,
    gamma::Float64,
    popsize::Int64,
    damp::Float64,
    maxiter::Int64,
    thconv::Float64, 
    pop_eta::Matrix{Float64};
    verbose=false)
    
    two2Y=1<<y
    distdeg=Poisson(alpha*k)

    #init arrays:
    maxdeg=200
    etahat_incoming=zeros(maxdeg,two2Y)
    old_pop=zeros(popsize,two2Y)

    #valn gives nb of ones in bit representation of X
    valn = Int64.(zeros(two2Y))
    for X in 0:two2Y-1
        valn[X+1]=nb_ones(X)
    end
    #arrays for convolution in update eta_hat
    tmpmess = zeros(two2Y);
    neutralconv = zeros(two2Y)
    neutralconv[1]=1.0;
    conv1 = zeros(two2Y);
    conv2 = zeros(two2Y);
    #tmpYarray = zeros(Int64, Y);

    #init lists results
    difflist = Float64[];
    q0list = Float64[];
    aveta = zeros(two2Y);
    oldaveta = zeros(two2Y)
    stdeta = zeros(two2Y);
    moms_mess_popu!(oldaveta, stdeta, pop_eta)

    #iterations
    diff = Inf
    iter = 0
    while (diff>thconv && iter<maxiter)
        iter += 1

        old_pop.=copy(pop_eta)
        for ifill=1:popsize
            #update element ifill in pop_eta
            etahat_incoming.=0.0
            d=rand(distdeg) #d=2 (check with regular graphs)
            if (d>maxdeg) error("maxdeg too small") end
            for neig in 1:d
                inds = rand(1:popsize,k-1)
                update_etahat_RS!(tmpmess, conv1, conv2, pop_eta[inds,:], neutralconv, two2Y, k; verbose=false)
                #update_etahat_RS_slow!(tmpmess, old_pop[inds,:], tmpYarray, k, y, two2Y; verbose=false)
                etahat_incoming[neig,:].=tmpmess
            end
            update_eta_RS!(tmpmess, etahat_incoming[1:d,:], d,y,two2Y,gamma,valn; verbose=false)
            pop_eta[ifill,:].=(1.0-damp).*copy(tmpmess) .+ damp.*copy(pop_eta[ifill,:]);
        end
        #compute RS overlap
        q0=0.0
        for val in 0:y-1
            q0+=compute_RS_overlap(pop_eta,val,y)
        end
        q0/=y
        push!(q0list, q0)
        #compute average message and std
        moms_mess_popu!(aveta, stdeta, pop_eta)
        #compute convergence crit
        diff=sum(sqrt.((aveta .- oldaveta).*(aveta .- oldaveta)))
        #diff=maximum(abs.(aveta .- oldaveta))
        push!(difflist,diff)

        copyarr!(oldaveta,aveta,two2Y) 
        if verbose
            println(iter, "\t", diff, "\t", q0, "\t", aveta[1], "\t", stdeta[1])
        end
        flush(stdout)
    end
    return pop_eta, etahat_incoming, difflist, q0list
end

### RS update with two pops (pb: oscillates)
# function RS(alpha::Float64, 
#     k::Int64,
#     y::Int64,
#     gamma::Float64,
#     popsize::Int64,
#     damp::Float64,
#     maxiter::Int64,
#     thconv::Float64, 
#     pop_eta::Matrix{Float64},
#     pop_etahat::Matrix{Float64}; 
#     verbose=false)
    
#     two2Y=1<<y
#     distdeg=Poisson(alpha*k)

#     #init arrays:
#     #valn gives nb of ones in bit representation of X
#     valn = Int64.(zeros(two2Y))
#     for X in 0:two2Y-1
#         valn[X+1]=nb_ones(X)
#     end
#     #arrays for convolution in update eta_hat
#     tmpmess = zeros(two2Y);
#     neutralconv = zeros(two2Y)
#     neutralconv[1]=1.0;
#     conv1 = zeros(two2Y);
#     conv2 = zeros(two2Y);
#     #tmpYarray = zeros(Int64, Y);

#     #init lists results
#     difflist = Float64[];
#     q0list = Float64[];
#     aveta = zeros(two2Y);
#     oldaveta = zeros(two2Y)
#     stdeta = zeros(two2Y);
#     moms_mess_popu!(oldaveta, stdeta, pop_eta)

#     #iterations
#     diff = Inf
#     iter = 0
#     while (diff>thconv && iter<maxiter)
#         iter += 1

#         for ifill=shuffle(1:popsize)
#             #update element ifill in pop_eta
#             d=rand(distdeg) #d=2 (check with regular graphs)
#             #choose d elements
#             inds = rand(1:popsize,d)
#             update_eta_RS!(tmpmess, pop_etahat[inds,:], d,y,two2Y,gamma,valn; verbose=false)
#             pop_eta[ifill,:].=(1.0-damp).*copy(tmpmess) .+ damp.*copy(pop_eta[ifill,:]);

#             #update element ifill in pop_etahat
#             #choose k-1 elements
#             inds = rand(1:popsize,k-1)
#             update_etahat_RS!(tmpmess, conv1, conv2, pop_eta[inds,:], neutralconv, two2Y, k; verbose=false)
#             #update_etahat_RS_slow!(tmpmess, pop_eta[inds,:], tmpYarray, k, y, two2Y; verbose=false)
#             pop_etahat[ifill,:].=(1.0-damp).*copy(tmpmess) .+ damp.*copy(pop_etahat[ifill,:]);
#         end
#         #compute RS overlap
#         q0=0.0
#         for val in 0:y-1
#             q0+=compute_RS_overlap(pop_eta,val,y)
#         end
#         q0/=y
#         push!(q0list, q0)
#         #compute average message and std
#         moms_mess_popu!(aveta, stdeta, pop_eta)
#         #compute convergence crit
#         diff=sum(sqrt.((aveta .- oldaveta).*(aveta .- oldaveta)))
#         #diff=maximum(abs.(aveta .- oldaveta))
#         push!(difflist,diff)

#         copyarr!(oldaveta,aveta,two2Y) 
#         if verbose
#             println(iter, "\t", diff, "\t", q0, "\t", aveta[1], "\t", stdeta[1])
#         end
#         flush(stdout)
#     end
#     return pop_eta, pop_etahat, difflist, q0list
# end

