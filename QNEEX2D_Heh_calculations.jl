using LinearAlgebra
using HCubature
using SparseArrays
using Arpack

using Plots
using LaTeXStrings
using ProgressMeter
using JLD2
using Printf

# importing function from another jl file
mainfolder = "C:\\Users\\zuzem\\OneDrive\\Ambiente de Trabalho\\Investigacao\\Dissertacao Mestrado\\Numerical\\"

include(mainfolder*"QNEEX2D_functions.jl")
include(mainfolder*"QNEEX2D_Heh_functions.jl")

# saving data directory
datafolder = mainfolder * "data\\"

# saving images directory
figfolder = mainfolder * "fig\\"
;

ψmax     = 8    
nkptsmax = 18   # number of differents Nkpts where Nkpts=(3+6*nkpts)^2
kcut     = 1.5
;

TDAs_Q0_Eeh_Nkpts = Eeh_Q_Nkpts(b1, b2, Htb_hBN, Heh_TDAs, Γ, kcut, nkptsmax, ψmax) ;

jldsave(datafolder*"TDAs_Q0_Eeh_Nkpts_(nkptsmax_$nkptsmax)_(kcut_$kcut).jld2"; TDAs_Q0_Eeh_Nkpts) 

Nkpts   = (3 + 6*15)^2
ψmax    = 8    
kcutmax = 3   # biggest radius of cutoff possible
Nkcut   = 10  # number of different cutoff
;

function Eeh_Q_kcut(b1, b2, Htb_Generic, Heh_Generic, Q, Nkpts, kcutmax, Nkcut, ψmax)

    Δkcut = kcutmax/Nkcut 
    prog  = Progress(Nkcut)
    
    Eeh_kcut = zeros( Float64, Nkcut, ψmax )
    
    for (ikcut, kcut) in enumerate(Δkcut:Δkcut:kcutmax)
    
        Nkpts, kpts, W0, sW0, Etb, φtb, nu, A, R, C = precalculations(b1, b2, grid, Nkpts, Htb_Generic, kcut, 10, 0)
        Meh = Heh_Generic(Htb_Generic, V, W, W0, sW0, 10, 0, Nkpts, kpts, Etb, φtb, Q, kcut, nu, A, R, C)
        Eeh = eigvals( Meh, 1:ψmax ) #.-ϵg 
    
        Eeh_kcut[ikcut, :] = Eeh 
        
        ProgressMeter.next!(prog; showvalues = [(:ikcut,ikcut)]) 
    end
    
    return Eeh_kcut
    
end

TDAs_Q0_Eeh_kcut = Eeh_Q_kcut(b1, b2, Htb_hBN, Heh_TDAs, Γ, Nkpts, kcutmax, Nkcut, ψmax) ;

#jldsave(datafolder*"TDAs_Q0_Eeh_kcut_(Nkpts_$Nkpts)_(Nkcut_$Nkcut)_(kcutmax_$kcutmax).jld2"; TDAs_Q0_Eeh_kcut) 

jldsave(datafolder*"TDAs_Q0_Eeh_kcut_(Nkpts_$Nkpts)_(Nkcut_$Nkcut)_(kcutmax_$kcutmax).jld2"; TDAs_Q0_Eeh_kcut) 

Htb_Generic = Htb_hBN

VH, VF = V, W
d  = Inf
r0 = 10.0
kcut  = 1.5

Nkpts = (3+6*15)^2
NQpts = 30 
NRpts = (1+2*6)^2

ψmax  = 8 ;

# data parameters for the various approximations
dp = "_(nQpts_$NQpts)_(Nkpts_$Nkpts)_(kcut_$kcut)" ;

Nkpts = (3 +6*56)^2
kcut  = SE_kcut

Heh_Generic = Heh_TDAs

LE_TDAs_Eeh_Q0, LE_TDAs_ψeh_Q0 = ExcitonicEigens_Q(b1, b2, "LowEnergy", Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, kcut, ψmax, Γ);

#jldsave(datafolder*"LE_TDAs_Eeh_Q0_(Nkpts_$Nkpts).jld2"; LE_TDAs_Eeh_Q0) 
#jldsave(datafolder*"LE_TDAs_ψeh_Q0_(Nkpts_$Nkpts).jld2"; LE_TDAs_ψeh_Q0) 

Nkpts = (3+6*15)^2
kcut  = 1.5

Heh_Generic = Heh_TDAs

TDAs_Eeh, TDAs_ψeh = ExcitonicEigens(b1, b2, "1BZ", Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, NQpts, kcut, ψmax) ;

#jldsave(datafolder*"TDAs_Eeh"*dp*".jld2"; TDAs_Eeh) 
#jldsave(datafolder*"TDAs_ψeh"*dp*".jld2"; TDAs_ψeh) 

Heh_Generic = Heh_TDAt

TDAt_Eeh, TDAt_ψeh = ExcitonicEigens(b1, b2, "1BZ", Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, NQpts, kcut, ψmax) ;

#jldsave(datafolder*"TDAt_Eeh"*dp*".jld2"; TDAt_Eeh) 
#jldsave(datafolder*"TDAt_ψeh"*dp*".jld2"; TDAt_ψeh) 

Heh_Generic = Heh_Cs

shift, tol = 6.0, 0.001 ;

Q = Γ

Cs_Eeh_Q0, Cs_ψeh_Q0 = ExcitonicEigens_PowerMethod_Q(b1, b2, "1BZ", Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, kcut, ψmax, Q, shift, tol) ;

jldsave(datafolder*"Cs_Eeh_Q0"*dp*".jld2"; Cs_Eeh_Q0) 
jldsave(datafolder*"Cs_ψeh_Q0"*dp*".jld2"; Cs_ψeh_Q0)

Q = K

Cs_Eeh_QK, Cs_ψeh_QK = ExcitonicEigens_PowerMethod_Q( b1, b2, "1BZ", Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, kcut, ψmax, Q, shift, tol) ;

jldsave(datafolder*"Cs_Eeh_QK"*dp*".jld2"; Cs_Eeh_QK) 
jldsave(datafolder*"Cs_ψeh_QK"*dp*".jld2"; Cs_ψeh_QK)

Q = M

Cs_Eeh_QM, Cs_ψeh_QM = ExcitonicEigens_PowerMethod_Q( b1, b2, "1BZ", Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, kcut, ψmax, Q, shift, tol) ;

jldsave(datafolder*"Cs_Eeh_QM"*dp*".jld2"; Cs_Eeh_QM) 
jldsave(datafolder*"Cs_ψeh_QM"*dp*".jld2"; Cs_ψeh_QM)

Heh_Generic = Heh_Ct

shift, tol = 6.0, 0.001 ;

Q = Γ

Ct_Eeh_Q0, Ct_ψeh_Q0 = ExcitonicEigens_PowerMethod_Q(b1, b2, "1BZ", Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, kcut, ψmax, Q, shift, tol) ;

jldsave(datafolder*"Ct_Eeh_Q0"*dp*".jld2"; Ct_Eeh_Q0) 
jldsave(datafolder*"Ct_ψeh_Q0"*dp*".jld2"; Ct_ψeh_Q0)

Q = K

Ct_Eeh_QK, Ct_ψeh_QK = ExcitonicEigens_PowerMethod_Q( b1, b2, "1BZ", Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, kcut, ψmax, Q, shift, tol) ;

jldsave(datafolder*"Ct_Eeh_QK"*dp*".jld2"; Ct_Eeh_QK) 
jldsave(datafolder*"Ct_ψeh_QK"*dp*".jld2"; Ct_ψeh_QK)

Q = M

Ct_Eeh_QM, Ct_ψeh_QM = ExcitonicEigens_PowerMethod_Q( b1, b2, "1BZ", Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, kcut, ψmax, Q, shift, tol) ;

jldsave(datafolder*"Ct_Eeh_QM"*dp*".jld2"; Ct_Eeh_QM) 
jldsave(datafolder*"Ct_ψeh_QM"*dp*".jld2"; Ct_ψeh_QM)

Heh_Generic = Heh_TDAs

VH, VF = sV, sW

Δd, dmax = 5, 100 

dp = "_(Nkpts_$Nkpts)_(kcut_$kcut)_(Δd_$Δd)_(dmax_$dmax)" ;

Q = Γ 

m_TDAs_Eeh_Q0_d, m_TDAs_ψeh_Q0_d = ExcitonicEigens_Metal(b1, b2, grid, Htb_Generic, Heh_Generic, VH, VF, r0, Q, Nkpts, kcut, ψmax, Δd, dmax) ;

jldsave(datafolder*"m_TDAs_Eeh_Q0_d"*dp*".jld2"; m_TDAs_Eeh_Q0_d) 
jldsave(datafolder*"m_TDAs_ψeh_Q0_d"*dp*".jld2"; m_TDAs_ψeh_Q0_d) 

Q = K 

m_TDAs_Eeh_QK_d, m_TDAs_ψeh_QK_d = ExcitonicEigens_Metal(b1, b2, grid, Htb_Generic, Heh_Generic, VH, VF, r0, Q, Nkpts, kcut, ψmax, Δd, dmax) ;

jldsave(datafolder*"m_TDAs_Eeh_QK_d"*dp*".jld2"; m_TDAs_Eeh_QK_d) 
jldsave(datafolder*"m_TDAs_ψeh_QK_d"*dp*".jld2"; m_TDAs_ψeh_QK_d) 

Q = M 

m_TDAs_Eeh_QM_d, m_TDAs_ψeh_QM_d = ExcitonicEigens_Metal(b1, b2, grid, Htb_Generic, Heh_Generic, VH, VF, r0, Q, Nkpts, kcut, ψmax, Δd, dmax) ;

jldsave(datafolder*"m_TDAs_Eeh_QM_d"*dp*".jld2"; m_TDAs_Eeh_QM_d) 
jldsave(datafolder*"m_TDAs_ψeh_QM_d"*dp*".jld2"; m_TDAs_ψeh_QM_d) 

d = 3.5 # band structure

m_TDHF_Eeh, m_TDHF_ψeh = ExcitonicEigens(b1, b2, "1BZ", Htb_Generic, Heh_TDHF, VH, VF, r0, d, Nkpts, NQpts, kcut, ψmax) ;

#jldsave(datafolder*"m_TDHF_Eeh_(d_$d)"*dp*".jld2"; m_TDHF_Eeh) 
#jldsave(datafolder*"m_TDHF_ψeh_(d_$d)"*dp*".jld2"; m_TDHF_ψeh) 

# Plot of the band structure with and without metal 

Qticks = Qsympath(NQpts)[2]
#NQpts  = length(Qticks) # because ±3
ψmax   = size(TDHF_Eeh)[2]

plot()
hline!([ϵg], c=:black, label="", linewidth=3)

plot!(Qticks, TDHF_Eeh[:,1], label="isolated hBN", c=:red,  linestyle=:dash)
plot!(Qticks, m_TDHF_Eeh[:,1], label="hBN-metal",  c=:blue, linestyle=:dashdot)

for ψ in 2:ψmax 
    
    plot!(Qticks, TDHF_Eeh[:,ψ], label="", c=:red, linestyle=:dash)
    plot!(Qticks, m_TDHF_Eeh[:,ψ],  label="", c=:blue, linestyle=:dashdot)
    
end    

min = minimum( collect(Iterators.flatten(TDHF_Eeh)) )
plotmin = min - 0.19
vline!([0], c=:black, label="", alpha=0.4)
annotate!(0, plotmin, text(L"Γ", :black))
vline!([norm(K)], c=:black, label="", alpha=0.4)
annotate!(norm(K), plotmin, text(L"K", :black))
vline!([norm(K)+norm(M-K)], c=:black, label="", alpha=0.4)
annotate!(norm(K)+norm(M-K), plotmin-0.015, text(L"M", :black))
vline!([norm(K)+norm(M-K)+norm(M)], c=:black, label="", alpha=0.4)
annotate!(norm(K)+norm(M-K)+norm(M), plotmin, text(L"Γ", :black))
plot!(xticks = false)
ylabel!(L"E_X(\vec{Q}): Γ→C→M→Γ\ (eV)")
xlabel!((L"\vec{Q}\ (Å^{-1})"))
    
display(plot!())

#savefig(figfolder*"ApproxComp_m_Eeh_Q"*dp*".png")
