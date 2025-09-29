#using Plots, DelimitedFiles, LinearAlgebra, ProgressMeter, Distributions, Random, StatsBase, BitPermutations
using DelimitedFiles, Distributions, Random, StatsBase, BitPermutations
#------------------------------#------------------------------#------------------------------#------------------------------#
function reverseBits(v::BitVector)
    l=length(v)
    res=Int64(0)
    for i=1:l
        res+=(1<<(i-1))*v[i]
    end
    return res
end

function convBits!(v::BitVector,X::Int64,siz::Int64)
    for i=1:siz
        localMask=1<<(i-1)
        assign=(X & localMask != 0)
        v[i]=assign
    end
end

function copyarr!(newarr::Vector{Float64},oldarr::Vector{Float64},len::Int64)
    for i in 1:len
        newarr[i]=oldarr[i]
    end
end
function copyarr2!(newarr::Matrix{Float64},oldarr::Matrix{Float64})
    (l1,l2)=size(newarr)
    for i in 1:l1
        for j in 1:l2
            newarr[i,j]=oldarr[i,j]
        end
    end
end

nb_ones(X::Int64)=sum(Bits(X)) #counts number of ones in the local conf of y variables

function mpermut_bit!(arrperm::BitArray, arr::BitArray,perm::Vector{Int64})
    l=length(arr)
    for i=1:l
        arrperm[i]=arr[perm[i]]
    end
end
function mpermut_flt!(arrperm::Vector{Float64}, arr::Vector{Float64},perm::Vector{Int64})
    l=length(arr)
    for i=1:l
        arrperm[i]=arr[perm[i]]
    end
end
# energetic term (coupling copies)
function Phi(X::Int64,gamma::Float64,y::Int64,valn::Vector{Int64}; verbose=false)
    n = valn[X+1]
    en = gamma*(2.0*n-y)*(2.0*n-y)/(2.0*y)
    if verbose
        @show digits(X, base=2, pad=y)
        @show n, (2*n-y)
        @show en
    end
    res = exp(en)
end

# bicoloring clause 
function bicol_clause_slow(mynums::Tuple, sumarray::Vector{Int64}, k::Int64, y::Int64; verbose=false)
    if (length(mynums) != k) error("wrong size tuple mynums") end
    if (length(sumarray) != y) error("wrong size array sumarray") end
    sumarray .= 0.0
    for X in mynums
        sumarray .+= digits(X, base=2, pad=y)# |> reverse
        if verbose
            @show X, sumarray
        end
    end
    sum(sumarray .== k) == 0 && sum(sumarray .== 0) == 0
end
function bicol_clause(mynums::Tuple, k::Int64, y::Int64)
    W = Int64.(0)
    Z = Int64.(0)
    for X in mynums
        W = X ⊻ mynums[1]
        Z = Z | W
    end
    Z == 2^Y-1
end

