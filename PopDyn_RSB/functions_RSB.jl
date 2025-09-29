# build vx: vector for permutation of bits going from a given X (eg 101101) to conf with all ones on the right (001111)
function build_Bitpermutation!(vx::Vector{Int64}, x::Int64, y::Int64, valn::Vector{Int64})
    nx=valn[x+1]
    i0=nx
    i1=0
    for i in 0:y-1
        localMask=1<<i
        if (localMask & x !=0)
            i1+=1
            #@show i, i1
            vx[i1]=i+1
        else
            i0+=1
            #@show i, i0
            vx[i0]=i+1
        end
    end
    return 0
end 

# build arrperm: vector for permutation of 1:2^Y applying the permutation to the bit reprez of each integer
function build_permutation!(arrperm::Vector{Int64}, vperm::Vector{Int64}, wperm::BitVector, xperm::BitVector)
    l2y = length(arrperm)
    ly = length(vperm)
    for val=0:l2y-1
        convBits!(wperm,val,ly)
        #permute!(wperm,vperm)
        mpermut_bit!(xperm,wperm,vperm) 
        valperm = reverseBits(xperm)
        arrperm[val+1]=valperm+1
    end
    return 0
end
function build_permutation_slow!(arrperm::Vector{Int64}, vperm::Vector{Int64}, two2y::Int64)
    p=BitPermutation{UInt64}(vx)
    arrperm .= Int64.(p.(0:two2y-1)).+1
    return 0
end

#update etahat RS and store arrays in 'arrays_sampler' for sampling the k-1 numbers needed in the 1RSB equation
function update_etahat_RS_storearrays!(arrays_sampler::Array{Float64, 3},
    newarr::Vector{Float64},
    ones_allright::Vector{Int64},
    tmparr::Vector{Float64},
    convarr::Vector{Float64},
    incom_eta::Matrix{Float64},
    neutconv::Vector{Float64},
    twotoy::Int64,
    k::Int64;
    verbose=false)

    ifillsampler=0
    for ind in 1:twotoy
        X = ind - 1
        copyarr!(convarr,neutconv,twotoy)
        if (X in ones_allright) 
            ifillsampler +=1
            arrays_sampler[ifillsampler,:,1].=convarr 
        end 
        for v in 1:(k-1)
            conv_OR_permut!(tmparr,incom_eta[v,:],convarr,X)
            copyarr!(convarr,tmparr,twotoy)
            if (X in ones_allright) 
                arrays_sampler[ifillsampler,:,v+1].=convarr 
            end 
        end
        newarr[ind]=tmparr[twotoy]
    end
    newarr ./=sum(newarr)
    return 0
end

#sample the k-1 number needed in the 1RSB equation
function sample_tuple!(mytup::Vector{Int64},
    arrays_sampler::Matrix{Float64},
    mess_incom::Matrix{Float64},
    Xtarget::Int64,
    arr1::Vector{Float64},
    arr2::Vector{Float64},
    twotoy::Int64,
    k::Int64;
    verbose=false)

    arr1 .= 0.0
    copyarr!(arr2,arrays_sampler[:,k],twotoy)
    indsampled = twotoy
    valWstored = 0
    for indtup in 1:k-1
        arr1 .=0.0
        for i1 in 1:twotoy
            val1 = i1-1
            val1 = val1 ⊻ Xtarget
            val1 = val1 | valWstored
            for i2 in 1:twotoy
                val2 = i2-1
                if val1 | val2 == twotoy-1
                    arr1[i1]+=arrays_sampler[i2,k-indtup]
                end
            end
        end
        #@assert abs(sum(mess_incom[k-indtup,:].*arr1)-arr2[indsampled])<10^-6
        wν = weights(mess_incom[k-indtup,:].*arr1./arr2[indsampled])
        indsampled = sample(eachindex(arr1), wν)
        if (verbose) 
            @show wν, indsampled
        end
        valsampled = indsampled-1
        valsampled = valsampled ⊻ Xtarget
        valWstored = valsampled | valWstored
        mytup[k-indtup]=indsampled
        copyarr!(arr2,arr1,twotoy)
    end
end
#compute moments
function moms_mess_popu_alln!(avmess::Matrix{Float64}, 
    stdmess::Matrix{Float64}, 
    popu::Array{Float64, 3})

    (sp, tY, nY)=size(popu)
    for no=1:nY
        for i=1:tY
            avmess[i,no]=0.0
            stdmess[i,no]=0.0
            for j=1:sp
                avmess[i,no]+=popu[j,i,no]
                stdmess[i,no]+=popu[j,i,no]^2
            end
            avmess[i,no]/=sp
            stdmess[i,no]/=sp
            stdmess[i,no]= sqrt(abs(stdmess[i,no]-avmess[i,no]^2)) 
        end
    end
    return 0
end
#init population
function init_pop_rsb(pop_RS::Matrix{Float64},y::Int64,eps::Float64)
    (popsiz, t2Y)=size(pop_RS)
    pop = zeros(popsiz,t2Y,y+2);
    i=1
    X=0
    #@show (i,X)
    for s=1:popsiz
        rd=rand()
        if rd<eps
            pop[s,X+1,i]=1.0
        else
            rs=rand(1:popsiz)
            pop[s,:,i].=pop_RS[rs,:]
        end
    end
    for n=0:y-1
        i+=1
        X = 1<<n | X
        #@show (i,X)
        for s=1:popsiz
            rd=rand()
            if rd<eps
                pop[s,X+1,i]=1.0
            else
                rs=rand(1:popsiz)
                pop[s,:,i].=pop_RS[rs,:]
            end
        end
    end
    pop[:,:,y+2].=pop_RS
    pop = pop ./ sum(pop, dims=2)
    return pop
end

#compute overlap
function compute_intra_overlap(val::Int64, popu::Array{Float64,3},
    valn::Vector{Int64},
    vx::Vector{Int64}, 
    ax::Vector{Int64}, 
    wx::BitVector, 
    xx::BitVector, 
    arrayperm::Vector{Float64})

    y=length(vx)
    if (val>y-1 || val<0) error("val should be 0<=val<=y-1") end
    (sp, tY, yp2)=size(popu)
    localMask=1<<val
    res=0.0
    for i in 1:sp
        for confRS in 0:tY-1
            sgnRS=(confRS & localMask != 0) ? 1 : -1
            #@show val, confRS, sgnRS
            tmpRS=sgnRS*popu[i,confRS+1,yp2]
            nRS=valn[confRS+1]
            #@show confRS, nRS
            build_Bitpermutation!(vx,confRS,y,valn)
            #@show confRS, vx
            build_permutation!(ax,vx,wx,xx)
            #@show confRS, ax
            mpermut_flt!(arrayperm,popu[i,:,nRS+1],ax)
            #println(popu[i,:,nRS+1])
            #println(arrayperm)
            #println("\n")
            tmp=0.0
            for conf in 0:tY-1
                sgn=(conf & localMask != 0) ? 1 : -1
                tmp+=sgn*arrayperm[conf+1]
            end
            res += tmpRS*tmp
        end
    end
    return res/sp
end

function update_newelt_etahat!(new_element::Matrix{Float64},
    popfill::Array{Float64, 3}, 
    conv1::Vector{Float64}, 
    conv2::Vector{Float64},
    tmpmess::Vector{Float64}, 
    neutralconv::Vector{Float64}, 
    a_samp::Array{Float64, 3}, 
    ones_allright::Vector{Int64}, 
    valn::Vector{Int64},
    myTup::Vector{Int64}, 
    vx::Vector{Int64}, 
    ax::Vector{Int64}, 
    wx::BitVector, 
    xx::BitVector, 
    arrayperm::Matrix{Int64}, 
    arrfill::Vector{Float64}, 
    arrfillp::Vector{Float64},
    arr_incom_perm::Matrix{Float64},
    k::Int64, popsize::Int64, y::Int64, two2Y::Int64, damp::Float64)
    
    #choose k-1 elements
    inds = rand(1:popsize,k-1)
    #update the RS element (at index y+2)
    update_etahat_RS_storearrays!(a_samp, tmpmess, ones_allright, conv1, conv2, popfill[inds,:,y+2], neutralconv, two2Y, k)
    new_element[:,y+2].=copy(tmpmess)
    #fill populations with nb of ones = no-1
    for no in 1:y+1
        Xtar = ones_allright[no]
        #sample the K-1 number
        sample_tuple!(myTup, a_samp[no,:,:], popfill[inds,:,y+2], Xtar, conv1, conv2, two2Y, k)
        #build permutations
        for j in 1:k-1
            xpermut=myTup[j]-1
            build_Bitpermutation!(vx,xpermut,y,valn)
            build_permutation!(ax,vx,wx,xx)
            arrayperm[j,:] .= copy(ax)
        end
        #fill incoming messages (after being permutated) in arr_incom_perm
        for j in 1:k-1
            copyarr!(arrfill,popfill[inds[j],:,valn[myTup[j]]+1],two2Y)
            mpermut_flt!(arrfillp,arrfill,arrayperm[j,:])
            arr_incom_perm[j,:].=copy(arrfillp)
        end
        #build new message
        update_etahat_RS!(tmpmess, conv1, conv2, arr_incom_perm, neutralconv, two2Y, k)
        new_element[:,no].=copy(tmpmess)
    end
    return 0
end
#RSB update
function RSB_onepop(alpha::Float64, 
    k::Int64,
    y::Int64,
    gamma::Float64,
    popsize::Int64,
    damp::Float64,
    maxiter::Int64,
    thconv::Float64,
    pop_eta::Array{Float64, 3};
    verbose=false)
    
    two2Y=1<<y
    distdeg=Poisson(alpha*k)

    #init arrays:
    newelt_etahat=zeros(two2Y,y+2);
    maxdeg=200
    etahat_incoming=zeros(maxdeg,two2Y,y+2)
    old_pop=zeros(popsize, two2Y, y+2);

    #valn gives nb of ones in bit representation of X
    valn = Int64.(zeros(two2Y))
    for X in 0:two2Y-1
        valn[X+1]=nb_ones(X)
    end
    #ones_allright stores values of X with all ones on the right (in their bit representation)
    ones_allright = [0]
    for n in 0:y-1
        X = 1<<n
        X = X | ones_allright[end]
        push!(ones_allright,X)
    end
    #arrays for convolution in update eta_hat
    tmpmess = zeros(two2Y);
    neutralconv = zeros(two2Y)
    neutralconv[1]=1.0;
    conv1 = zeros(two2Y);
    conv2 = zeros(two2Y);

    #arrays for building permutations
    a_samp = zeros(y+1,two2Y,k);
    myTup = Int64.(zeros(k-1));
    arrayperm=Int64.(zeros(k-1,two2Y))
    ax = Int64.(zeros(two2Y));
    vx = Int64.(zeros(y));
    wx = Bool.(zeros(y));
    xx = Bool.(zeros(y));
    arrfill=zeros(two2Y);
    arrfillp=zeros(two2Y);
    arr_incom_perm = zeros(k-1,two2Y);
    
    #init lists and arrays to store results
    difflist = Float64[];
    q0list = Float64[];
    q1list = Float64[];
    oldaveta = zeros(two2Y,y+2)
    aveta = zeros(two2Y,y+2)
    stdeta = zeros(two2Y,y+2)

    #iterations
    #update populations: y+2 populations -> popu with nb of ones from 0 to y at index 1 to y+1, RS popu at index y+2
    diff = Inf
    iter = 0

    q0=0.0
    q1=0.0
    for val in 0:y-1
        q0+=compute_RS_overlap(pop_eta[:,:,y+2],val,y)
        q1+=compute_intra_overlap(val,pop_eta,valn,vx,ax,wx,xx,arrfillp)
    end
    q0/=y
    q1/=y
    if verbose
        println(iter, "\t", q0, "\t", q1)
    end
    while (diff>thconv && iter<maxiter)
        iter += 1

        old_pop.=copy(pop_eta)            
        for ifill=shuffle(1:popsize)
            #update element ifill in pop_eta
            d=rand(distdeg) #d=2 (check with regular graphs)
            if (d>maxdeg) error("maxdeg too small") end
            for neig in 1:d
                update_newelt_etahat!(newelt_etahat, pop_eta, conv1, conv2, tmpmess, neutralconv, a_samp, ones_allright, 
                valn, myTup, vx, ax, wx, xx, arrayperm, arrfill, arrfillp, arr_incom_perm, k, popsize, y, two2Y, damp)
                etahat_incoming[neig,:,:].=copy(newelt_etahat)
            end
            for n=1:y+2
                update_eta_RS!(tmpmess, etahat_incoming[1:d,:,n], d,y,two2Y,gamma,valn; verbose=false)
                pop_eta[ifill,:,n].=(1.0-damp).*copy(tmpmess) .+ damp.*copy(pop_eta[ifill,:,n]);
            end
        end
        #compute inter-state and intra-state overlaps
        q0=0.0
        q1=0.0
        for val in 0:y-1
            q0+=compute_RS_overlap(pop_eta[:,:,y+2],val,y)
            q1+=compute_intra_overlap(val,pop_eta,valn,vx,ax,wx,xx,arrfillp)
        end
        q0/=y
        q1/=y
        push!(q0list, q0)
        push!(q1list, q1)
        #compute average message and std
        moms_mess_popu_alln!(aveta,stdeta, pop_eta)
        #compute convergence crit
        diff=maximum(abs.(aveta .- oldaveta))
        #diff=sum(sqrt.((aveta .- oldaveta).*(aveta .- oldaveta)))/(two2Y*(y+2))
        push!(difflist,diff)

        copyarr2!(oldaveta,aveta)
        if verbose
            println(iter, "\t", diff, "\t", q0, "\t", aveta[1,y+2], "\t", stdeta[1,y+2], "\t", q1, "\t", aveta[1,1], "\t", stdeta[1,1])
        end
        flush(stdout)
    end
    return pop_eta, etahat_incoming, difflist, q0list, q1list
end

### RSB update with two pops (pb: oscillates)
# function RSB(alpha::Float64, 
#     k::Int64,
#     y::Int64,
#     gamma::Float64,
#     popsize::Int64,
#     damp::Float64,
#     maxiter::Int64,
#     thconv::Float64,
#     pop_eta::Array{Float64, 3},
#     pop_etahat::Array{Float64, 3}; 
#     verbose=false)
    
#     two2Y=1<<y
#     distdeg=Poisson(alpha*k)

#     #init arrays:
#     newelt_etahat=zeros(two2Y,y+2);
#     #valn gives nb of ones in bit representation of X
#     valn = Int64.(zeros(two2Y))
#     for X in 0:two2Y-1
#         valn[X+1]=nb_ones(X)
#     end
#     #ones_allright stores values of X with all ones on the right (in their bit representation)
#     ones_allright = [0]
#     for n in 0:y-1
#         X = 1<<n
#         X = X | ones_allright[end]
#         push!(ones_allright,X)
#     end
#     #arrays for convolution in update eta_hat
#     tmpmess = zeros(two2Y);
#     neutralconv = zeros(two2Y)
#     neutralconv[1]=1.0;
#     conv1 = zeros(two2Y);
#     conv2 = zeros(two2Y);

#     #arrays for building permutations
#     a_samp = zeros(y+1,two2Y,k);
#     myTup = Int64.(zeros(k-1));
#     arrayperm=Int64.(zeros(k-1,two2Y))
#     ax = Int64.(zeros(two2Y));
#     vx = Int64.(zeros(y));
#     wx = Bool.(zeros(y));
#     xx = Bool.(zeros(y));
#     arrfill=zeros(two2Y);
#     arrfillp=zeros(two2Y);
#     arr_incom_perm = zeros(k-1,two2Y);
    
#     #init lists and arrays to store results
#     difflist = Float64[];
#     q0list = Float64[];
#     q1list = Float64[];
#     oldaveta = zeros(two2Y,y+2)
#     aveta = zeros(two2Y,y+2)
#     stdeta = zeros(two2Y,y+2)

#     #iterations
#     for ifill=1:popsize
#         #update element ifill in pop_etahat
#         update_newelt_etahat!(newelt_etahat, pop_eta, conv1, conv2, tmpmess, neutralconv, a_samp, ones_allright, 
#         valn, myTup, vx, ax, wx, xx, arrayperm, arrfill, arrfillp, arr_incom_perm, k, popsize, y, two2Y, damp)
#         pop_etahat[ifill,:,:].=(1.0-damp).*copy(newelt_etahat) .+ damp.*copy(pop_etahat[ifill,:,:]);
#     end
#     #update populations: y+2 populations -> popu with nb of ones from 0 to y at index 1 to y+1, RS popu at index y+2
#     diff = Inf
#     iter = 0
#     while (diff>thconv && iter<maxiter)
#         iter += 1

#         for ifill=shuffle(1:popsize)
#             #update element ifill in pop_eta
#             d=rand(distdeg) #d=2 (check with regular graphs)
#             inds = rand(1:popsize,d)
#             for n=1:y+2
#                 update_eta_RS!(tmpmess, pop_etahat[inds,:,n], d,y,two2Y,gamma,valn; verbose=false)
#                 pop_eta[ifill,:,n].=(1.0-damp).*copy(tmpmess) .+ damp.*copy(pop_eta[ifill,:,n]);
#             end
        
#             #update element ifill in pop_etahat
#             update_newelt_etahat!(newelt_etahat, pop_eta, conv1, conv2, tmpmess, neutralconv, a_samp, ones_allright, 
#             valn, myTup, vx, ax, wx, xx, arrayperm, arrfill, arrfillp, arr_incom_perm, k, popsize, y, two2Y, damp)
#             pop_etahat[ifill,:,:].=(1.0-damp).*copy(newelt_etahat) .+ damp.*copy(pop_etahat[ifill,:,:]);
#         end
#         #compute inter-state and intra-state overlaps
#         q0=0.0
#         q1=0.0
#         for val in 0:y-1
#             q0+=compute_RS_overlap(pop_eta[:,:,y+2],val,y)
#             q1+=compute_intra_overlap(val,pop_eta,valn,vx,ax,wx,xx,arrfillp)
#         end
#         q0/=y
#         q1/=y
#         push!(q0list, q0)
#         push!(q1list, q1)
#         #compute average message and std
#         moms_mess_popu_alln!(aveta,stdeta, pop_eta)
#         #compute convergence crit
#         diff=maximum(abs.(aveta .- oldaveta))
#         #diff=sum(sqrt.((aveta .- oldaveta).*(aveta .- oldaveta)))/(two2Y*(y+2))
#         push!(difflist,diff)

#         copyarr2!(oldaveta,aveta)
#         if verbose
#             println(iter, "\t", diff, "\t", q0, "\t", aveta[1,y+2], "\t", stdeta[1,y+2], "\t", q1, "\t", aveta[1,1], "\t", stdeta[1,1])
#         end
#         flush(stdout)
#     end
#     return pop_eta, pop_etahat, difflist, q0list, q1list
# end

