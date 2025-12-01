using LinearAlgebra
using HCubature
using SparseArrays
using Arpack
using StaticArrays
using KrylovKit

using Plots
using LaTeXStrings
using ProgressMeter
using FileIO

# Helpful functions

# checking how many threads
# print( Threads.nthreads() )

# progress meter window closed
ProgressMeter.ijulia_behavior(:clear)

# parametric of a circle
ox(R)      = R*cos.(0:0.1:2π+0.1)
oy(R)      = R*sin.(0:0.1:2π+0.1)
ox0(R, x0) = [ ox(R)[i] + x0 for i in 1:length(ox(R)) ]
oy0(R, y0) = [ oy(R)[i] + y0 for i in 1:length(oy(R)) ]

;

# Hartree atomic units (H.au)

const e2ε0 = 10^4/55.3        # eV Å

const ϵg   = 3.9*2            # eV  
const t    = 3.1              # eV   
const a0   = 1.42*sqrt(3)     # Å 
;

# defined at the middle of the gap

ϵA = +ϵg / 2  
ϵB = -ϵg / 2 
;

# real space lattice vectors
a1 = a0/2 * SA[1.0, √3]
a2 = a0/2 * SA[-1.0, √3]

# real space 1st neighbour hopping vectors 
δ1 = a0/sqrt(3) * SA[0.0, 1.0]
δ2 = a0/sqrt(3) * 1/2 * SA[-sqrt(3), -1.0]
δ3 = a0/sqrt(3) * 1/2 * SA[+sqrt(3), -1.0]

# real space sublattice positions
sA  = SA[0.0,0.0]
sB  = δ1
sAB = SA[sA, sB] 
;

# area of the crystal in real space
a13D = a0/2 * SA[1.0, √3, 0.0]
a23D = a0/2 * SA[-1.0, √3, 0.0]
Aws  = norm( cross(a13D, a23D) ) # Wigner-Seitz cell

Acry(Nkpts) = Aws * Nkpts        # Crystal

# reciprocal basis vectors

#print( dot(a1, b1)/(2π), " ", dot(a2, b2)/(2π) ) 
b1 = ( (2π) / (sqrt(3)*a0) ) * SA[ sqrt(3), 1.0 ]
b2 = ( (2π) / (sqrt(3)*a0) ) * SA[ -sqrt(3), 1.0 ]

G(n1, n2) = n1*b1 + n2*b2

# high simmetry points
Γ = SA[0.0, 0.0]
M  = b1 / 2
K  = SA[ (4π)/(3*a0), 0.0]
;

# small energy radius
SE_kcut = norm(M - K) / 2 ;

sqrtN(Nkpts) = Int(floor( sqrt(Nkpts) ))

# for a tiny 1BZ
tinyb1(Nkpts) = b1/sqrtN(Nkpts)
tinyb2(Nkpts) = b2/sqrtN(Nkpts)

function Rgrid(NRpts, a1, a2, s)  
    
    NRpts = Int( (sqrt(NRpts)-1)/2 )
    
    Rpts = Vector{Float64}[]
    
    for n1 in -NRpts:NRpts
        for n2 in -NRpts:NRpts
            
            R = ( n1*a1 + n2*a2 ) + s
            
            push!(Rpts, R)
            
        end
    end
    
    return Rpts
end

function kgrid(Nkpts, b1, b2)  
    
    kpts = Vector{Float64}[]
    
    for j in 1:sqrtN(Nkpts)
        for i in 1:sqrtN(Nkpts)
            
            # where k is defined in the mean points
            k = (2*i - sqrtN(Nkpts) - 1)/(2*sqrtN(Nkpts)) * b1 + (2*j - sqrtN(Nkpts) - 1)/(2*sqrtN(Nkpts)) * b2
            
            push!(kpts, k)
            
        end
    end
    
    return kpts
end

# building a grid of Qpts along the symmetry path Γ → K → M → Γ

function Qsympath(NQpts)
    
    Qtot = norm(K) + norm(M-K) + norm(M)
    ΔQ   = Qtot / NQpts
    
    function solopath(k1, k2)
    
        Nin = Int(floor( NQpts * norm(k2-k1) / Qtot ))
        ΔQd = ΔQ * (k2-k1)/norm(k2-k1)
        
        k1tok2 = [k1 + ΔQd * nQ  for nQ in 1:Nin]
        ticks  = [norm(ΔQd * nQ) for nQ in 1:Nin]
        
        return k1tok2, ticks
        
    end
    
    ΓtoK, tΓK = solopath(Γ, K)
    KtoM, tKM = solopath(K, M)
    MtoΓ, tMΓ = solopath(M, Γ)
    
    Qpts   = vcat([Γ], ΓtoK, [K], KtoM, [M], MtoΓ, [Γ])
    Qticks = vcat(0, tΓK, norm(K), norm(K).+tKM, norm(K)+norm(M-K), ( norm(K)+norm(M-K) ).+tMΓ, Qtot)
    
    return Qpts, Qticks
    
end

# building circular grids centered in ±K with some chosen radius R for the low-energy approximation

kptscirc(kpts, pm, R) = filter( k -> norm( k - pm*K ) < abs(R), kpts )

# extracting only the kx or ky components

kxpts(kpts) = [k[1] for k in kpts]
kypts(kpts) = [k[2] for k in kpts] ;

# finding the position of a given k in kpts

posk(k, kpts) = findfirst(x -> x==k, kpts)

bs_hBN(k) = sqrt( (ϵg/2)^2 + t^2 * ( 3 + 2*cos(a0*k[1]) + 4*cos(a0*sqrt(3)/2*k[2])*cos(a0/2*k[1]) ) )

function DoS(Nkpts, b1, b2, ΔE, bs)

    kpts = kgrid(Nkpts, b1, b2)  
    bs_k = [bs(k) for k in kpts]
    
    Emax = maximum(bs_k)+1
    
    DoS = []
    for E in -Emax:ΔE:Emax
        
        c = 0
        for (ik, k) in enumerate(kpts)
            if E - ΔE/2 < bs_k[ik] < E + ΔE/2
                c += 1
            end
        end  
        
        push!(DoS, c)
        
    end
    
    return DoS
    
end

function Htb_hBN(k)
    
    γ(k) = exp( im*dot(k,δ1) ) + exp( im*dot(k,δ2) ) + exp( im*dot(k,δ3) )
    
    Hsp(k) = [ϵA -t*γ(k); -t*conj(γ(k)) ϵB]
    
    return Hsp(k)
    
end

function eigtb(kpts, Htb_Generic)
    
    Etb = Vector{Float64}[]
    φtb = Matrix{ComplexF64}[]
    
    for k in kpts
        
        E, φ = eigen( Htb_Generic(k) )
        push!(Etb, E)
        push!(φtb, φ)
    
    end
    
    return Etb, φtb
    
end 

# Coulomb Potential

V(k, r0, d, W0, sW0) = e2ε0/2 * 1/norm(k)

# Rytova-Keldysh Potential

function W(k, r0, d, W0, sW0)
    
    if iszero(k)
        return W0
    else
        return e2ε0/2 * 1/norm(k) * 1/( 1+r0*norm(k) )
    end   
    
end

# renormalization of the W divergence
function reg_W0(Nkpts, r0)
    
    # working with the tiny 1BZ: n -> tiny n and k -> tiny k with Ro → tiny analitical circle
    nlims = [1, 1] ./ sqrtN(Nkpts)                                 
    Ro = tinyb1(Nkpts)[1] * tinyb1(Nkpts)[2] / norm( tinyb1(Nkpts) ) 
    tk(n1, n2) = n1*b1 + n2*b2

    ∫Win = 2π * e2ε0/2 * log(r0*Ro+1)/r0
    
    function Wout(n1, n2)
        if norm( tk(n1, n2) ) > Ro
            return W( tk(n1, n2), r0, 0, 0, 0)
        else  
            return 0.0 
        end
    end 

    ∫Wout = hcubature( n -> Wout(n[1], n[2]), -nlims, nlims; rtol = 1e-3 )[1]

    W0 = 1/(2π)^2 * ( ∫Win + ∫Wout ) * Nkpts
    
    return W0 
end

# Screened Coulomb Potential

function sV(k, r0, d, W0, sW0) 
    
    sV = e2ε0/2 * 1/norm(k) * ( 1/2* exp( norm(k)*d )/sinh( norm(k)*d ) )^(-1) 

    # for d → ∞
    if isnan(sV)
        sV = V(k, r0, d, W0, sW0)
    end
    
    return sV
end

# Screened Rytova-Keldysh Potential

function sW(k, r0, d, W0, sW0) 
        
    if iszero(k)
        sW = sW0
    else
        
        sW = e2ε0/2 * 1/norm(k) * ( r0*norm(k) + 1/2* exp( norm(k)*d )/sinh( norm(k)*d ) )^(-1) 
        
        # for d → ∞
        if isnan(sW)
            sW = W(k, r0, d, W0, sW0)
        end
        
    end
    
    return sW
    
end

# renormalization of the sW divergence
function reg_sW0(Nkpts, r0, d)
    
    # working with the tiny 1BZ: n -> tiny n and k -> tiny k with Ro → tiny analitical circle
    nlims = [1, 1] ./ sqrtN(Nkpts)                                 
    Ro = tinyb1(Nkpts)[1] * tinyb1(Nkpts)[2] / norm( tinyb1(Nkpts) ) 
    tk(n1, n2) = n1*b1 + n2*b2
    
    function sWin(n1, n2)  
        if norm( tk(n1, n2) ) < Ro
            return norm( tk(n1, n2) ) * sW( tk(n1, n2), r0, d, 0, 0)
        else  
            return 0.0 
        end
    end 
    
    function sWout(n1, n2)   
        if norm( tk(n1, n2) ) > Ro
            return sW( tk(n1, n2), r0, d, 0, 0)
        else  
            return 0.0 
        end
    end 
    
    ∫sWin  = hcubature( n -> sWin(n[1], n[2]), -nlims, nlims; rtol = 1e-3 )[1]

    ∫sWout = hcubature( n -> sWout(n[1], n[2]), -nlims, nlims; rtol = 1e-3 )[1]

    sW0 = 1/(2π)^2 * ( ∫sWin + ∫sWout ) * Nkpts
    
    return sW0 
end

function nUmklapp(n)
    return n-ceil(n-0.5)
end

function Umklapp(k)
    
    n1 = dot(a1, k) /(2π)
    n2 = dot(a2, k) /(2π)

    Uk = nUmklapp(n1)*b1 + nUmklapp(n2)*b2
    
    return Uk
    
end

function Gnmax(b1, kcut, kpts)
    
    k0 = kpts[length(kpts)][2]
    omax = k0 + kcut
    
    n = 0
    for nℓ in 1:5
        
        # maximum radius of a circle enclosed in a losang
        axis = b1 + G(2*nℓ,0)
        oR = (axis[1] * axis[2]) / norm( axis )

        if oR > omax
            n = nℓ
            if n > 5
                @warn("Beware of computational power, too many neighbouring 1BZ")    
            end
            return n
        end
            
    end
        
end   

function FreeParticles(Etb, UEtb, ik)
    
    ϵkv  = Etb[ik][1]   # valence = 1
    Uϵkc = UEtb[ik][2]  # conduction = 2
        
    return Uϵkc - ϵkv
    
end

function precalculations(b1, b2, grid, Nkpts, Htb_Generic, kcut, r0, d)
    
    kpts = kgrid(Nkpts, b1, b2)
    N    = Nkpts
    
    if grid=="LowEnergy" 
        kpts  = kptscirc(kpts, +1, SE_kcut)
        N     = length(kpts)
    end 
    
    Etb, φtb = eigtb(kpts, Htb_Generic)
    nu       = Gnmax(b1, kcut, kpts)

    A  = Acry(Nkpts)
    
    R  = zeros(ComplexF64, N, N)
    C  = zeros(ComplexF64, N, N)
    
    W0  = reg_W0(Nkpts, r0)
    sW0 = reg_sW0(Nkpts, r0, d)
    
    return Nkpts, kpts, W0, sW0, Etb, φtb, nu, A, R, C
    
end

function ResonantHartree(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VH, W0, sW0, r0, d)
    
    if norm(Q + G) <= kcut   
                        
        if iszero(G) && iszero(Q)   
            return 0.0im    
        else 
            
            UkQ  = Ukpts[ik]
            UkℓQ = Ukpts[ikℓ]
            
            φ_UkQ_c  = Uφtb[ik][:,2]
            φ_k_v    = φtb[ik][:,1]             
            φ_kℓ_v   = φtb[ikℓ][:,1]                        
            φ_UkℓQ_c = Uφtb[ikℓ][:,2]

            ϕϱ_Hp = k - UkQ    + ( Q + G ) 
            ϕϱ_Hm = UkℓQ - kℓ  - ( Q + G )

            ϱ_RHp, ϱ_RHm = 0.0im, 0.0im
            for ς in 1:2

                ϱ_RHp += exp( im*dot( ϕϱ_Hp, sAB[ς] ) ) * conj( φ_UkQ_c[ς] ) * φ_k_v[ς]
                ϱ_RHm += exp( im*dot( ϕϱ_Hm, sAB[ς] ) ) * conj( φ_kℓ_v[ς] )  * φ_UkℓQ_c[ς]

            end
            
            return 1/A * VH(Q+G, r0, d, W0, sW0) * ϱ_RHp * ϱ_RHm
            
        end
                     
    else
        return 0.0im
    end
        
end

function ResonantFock(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VF, W0, sW0, r0, d)
        
    UkQ  = Ukpts[ik]
    UkℓQ = Ukpts[ikℓ]
    Ukkℓ = Umklapp(k - kℓ)
    
    φ_UkQ_c  = Uφtb[ik][:,2]  
    φ_UkℓQ_c = Uφtb[ikℓ][:,2]
    φ_kℓ_v   = φtb[ikℓ][:,1]
    φ_k_v    = φtb[ik][:,1]   
      
    if norm(Ukkℓ + G) <= kcut   
                    
        ϕϱ_Fp = UkℓQ - UkQ + ( Ukkℓ + G )
        ϕϱ_Fm = k - kℓ     - ( Ukkℓ + G )
                    
        ϱ_RFp, ϱ_RFm = 0.0im, 0.0im
        for ς in 1:2

            ϱ_RFp += exp( im*dot( ϕϱ_Fp, sAB[ς] ) ) * conj( φ_UkQ_c[ς] ) * φ_UkℓQ_c[ς] 
            ϱ_RFm += exp( im*dot( ϕϱ_Fm, sAB[ς] ) ) * conj( φ_kℓ_v[ς] )  * φ_k_v[ς]

        end

        return 1/A * ϱ_RFp * ϱ_RFm * VF(Ukkℓ + G, r0, d, W0, sW0)

    else
        return 0.0im
    end
    
end

function CouplingHartree(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VH, W0, sW0, r0, d)
    
    if norm(Q + G) <= kcut   
                        
        if iszero(G) && iszero(Q)   
            return 0.0im    
        else 
            
            UkQ  = Ukpts[ik]
            UkℓQ = Ukpts[ikℓ]
            
            φ_UkQ_c  = Uφtb[ik][:,2]
            φ_k_v    = φtb[ik][:,1]             
            φ_kℓ_c   = φtb[ikℓ][:,2]                        
            φ_UkℓQ_v = Uφtb[ikℓ][:,1]

            ϕϱ_Hp = k - UkQ    + ( Q + G ) 
            ϕϱ_Hm = UkℓQ - kℓ  - ( Q + G )

            ϱ_RHp, ϱ_RHm = 0.0im, 0.0im
            for ς in 1:2

                ϱ_RHp += exp( im*dot( ϕϱ_Hp, sAB[ς] ) ) * conj( φ_UkQ_c[ς] ) * φ_k_v[ς]
                ϱ_RHm += exp( im*dot( ϕϱ_Hm, sAB[ς] ) ) * conj( φ_kℓ_c[ς] )  * φ_UkℓQ_v[ς]

            end
            
            return 1/A * ϱ_RHp * ϱ_RHm * VH(Q+G, r0, d, W0, sW0)
            
        end
                     
    else
        return 0.0im
    end
    
end

function CouplingFock(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VF, W0, sW0, r0, d)

    UkQ  = Ukpts[ik]
    UkℓQ = Ukpts[ikℓ]
    Ukkℓ = Umklapp(k - kℓ)
    
    φ_UkQ_c  = Uφtb[ik][:,2]  
    φ_UkℓQ_v = Uφtb[ikℓ][:,1]
    φ_kℓ_c   = φtb[ikℓ][:,2]
    φ_k_v    = φtb[ik][:,1]   
      
    if norm(Ukkℓ + G) <= kcut   
                    
        ϕϱ_Fp = UkℓQ - UkQ + ( Ukkℓ + G )
        ϕϱ_Fm = k - kℓ     - ( Ukkℓ + G )
                    
        ϱ_RFp, ϱ_RFm = 0.0im, 0.0im
        for ς in 1:2

            ϱ_RFp += exp( im*dot( ϕϱ_Fp, sAB[ς] ) ) * conj( φ_UkQ_c[ς] ) * φ_UkℓQ_v[ς] 
            ϱ_RFm += exp( im*dot( ϕϱ_Fm, sAB[ς] ) ) * conj( φ_kℓ_c[ς] )  * φ_k_v[ς]

        end

        return 1/A * ϱ_RFp * ϱ_RFm * VF(Ukkℓ + G, r0, d, W0, sW0)

    else
        return 0.0im
    end
    
end

function Heh_TDAs(Htb_Generic, VH, VF, W0, sW0, r0, d, Nkpts, kpts, Etb, φtb, Q, kcut, nu, A, R, C) 
    
    fill!(R,0)
    C  = 0  # só para desalocar memória na RAM
    
    Ukpts = [ Umklapp(k + Q) for k in kpts ]
    UEtb, Uφtb = eigtb(Ukpts, Htb_Generic)
        
    for (ikℓ, kℓ) in enumerate(kpts)
        
        R[ikℓ, ikℓ] = FreeParticles(Etb, UEtb, ikℓ)
        
        for (ik, k) in enumerate(kpts) 
            for n1 in -nu:nu
                for n2 in -nu:nu   
                    G = n1*b1 + n2*b2 
                    
                    RF = ResonantFock(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VF, W0, sW0, r0, d)
                    RH = ResonantHartree(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VH, W0, sW0, r0, d)
                    
                    R[ik, ikℓ] += 2*RH - RF 

                end
            end
        end
    end
    
    return Hermitian(R)

end

function Heh_TDAt(Htb_Generic, VH, VF, W0, sW0, r0, d, Nkpts, kpts, Etb, φtb, Q, kcut, nu, A, R, C) 

    fill!(R,0)
    C  = 0  # só para desalocar memória na RAM
    
    Ukpts = [ Umklapp(k + Q) for k in kpts ]
    UEtb, Uφtb = eigtb(Ukpts, Htb_Generic)
        
    for (ikℓ, kℓ) in enumerate(kpts)
        
        R[ikℓ, ikℓ] = FreeParticles(Etb, UEtb, ikℓ)
        
        for (ik, k) in enumerate(kpts) 
            for n1 in -nu:nu
                for n2 in -nu:nu   
                    G = n1*b1 + n2*b2 
                    
                    R[ik, ikℓ] -= ResonantFock(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VF, W0, sW0, r0, d)

                end
            end
        end
    end
    
    return Hermitian(R)

end

function powermethod(H, ψmax, shift, tol)
    
    L = factorize(H - shift*I)
    vals, vecs = eigsolve(x -> L\x, size(H, 1), ψmax; tol=tol)
    return shift .+ 1 ./vals, vecs
    
end

function Heh_Cs(Htb_Generic, VH, VF, W0, sW0, r0, d, Nkpts, kpts, Etb, φtb, Q, kcut, nu, A, R, C) 

    fill!(R,0)
    fill!(C,0)
    
    Ukpts = [ Umklapp(k + Q) for k in kpts ]
    UEtb, Uφtb = eigtb(Ukpts, Htb_Generic)
        
    for (ikℓ, kℓ) in enumerate(kpts)
        
        R[ikℓ, ikℓ] = FreeParticles(Etb, UEtb, ikℓ)
        
        for (ik, k) in enumerate(kpts) 
            for n1 in -nu:nu
                for n2 in -nu:nu   
                    G = n1*b1 + n2*b2 
                    
                    RF = ResonantFock(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VF, W0, sW0, r0, d)
                    RH = ResonantHartree(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VH, W0, sW0, r0, d)
                    
                    R[ik, ikℓ] += 2*RH - RF
                    
                    CF = CouplingFock(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VF, W0, sW0, r0, d)
                    CH = CouplingHartree(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VH, W0, sW0, r0, d)
                    
                    C[ik, ikℓ] += 2*CH - CF

                end
            end
        end
    end
    
    H = [ R C; -C' -conj(R)]
    
    return H

end

function Heh_Ct(Htb_Generic, VH, VF, W0, sW0, r0, d, Nkpts, kpts, Etb, φtb, Q, kcut, nu, A, R, C) 

    fill!(R,0)
    fill!(C,0)
    
    Ukpts = [ Umklapp(k + Q) for k in kpts ]
    UEtb, Uφtb = eigtb(Ukpts, Htb_Generic)
        
    for (ikℓ, kℓ) in enumerate(kpts)
        
        R[ikℓ, ikℓ] = FreeParticles(Etb, UEtb, ikℓ)
        
        for (ik, k) in enumerate(kpts) 
            for n1 in -nu:nu
                for n2 in -nu:nu   
                    G = n1*b1 + n2*b2 
                    
                    R[ik, ikℓ] -= ResonantFock(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VF, W0, sW0, r0, d)
                    
                    C[ik, ikℓ] -= CouplingFock(Q, G, k, kℓ, ik, ikℓ, Ukpts, φtb, Uφtb, kcut, A, VF, W0, sW0, r0, d)

                end
            end
        end
    end
    
    H = [ R C; -C' -conj(R)]
    
    return H

end

function ψeh_Rspace(ψeh, Rℓ, sβ, NRpts, Q)
    
    Nkpts = size(ψeh)[1]
    ψmax  = size(ψeh)[2]
    NQpts = size(ψeh)[3]
    
    Qpts  = Qsympath(NQpts)[1]
    iQ    = posk(Q, Qpts)
    
    isβ   = findfirst(isequal(sβ), sAB)
    
    kpts  = kgrid(Nkpts, b1, b2)
    φtb   = eigtb(kpts, Htb_hBN)[2]
    
    Rpts  = Rgrid(NRpts, a1, a2, sA)
    
    ψehR  = zeros( ComplexF64, NRpts, 2, ψmax)
    
    for ψ in 1:ψmax
        for (iR, R) in enumerate(Rpts)
            for (isα, sα) in enumerate(sAB)
                
                t = 0.0im
                for (ik, k) in enumerate(kpts)

                    φtb_k_v_sβ = φtb[ik][:,1][isβ]
                    φtb_k_c_sα = φtb[ik][:,2][isα]

                    t += 1/Nkpts * exp( im*dot(k, R+sα - (Rℓ-sβ) ) ) * conj(φtb_k_v_sβ) * φtb_k_c_sα * ψeh[ik, ψ, iQ]

                end
                
                ψehR[iR, isα, ψ] = t
                
            end
        end
    end
    
    return ψehR
end
