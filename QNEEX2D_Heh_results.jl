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

TDAs_Q0_Eeh_Nkpts = load(datafolder*"TDAs_Q0_Eeh_Nkpts_(nkptsmax_18)_(kcut_1.5).jld2", "TDAs_Q0_Eeh_Nkpts") ;

ConvergencePlot_Nkpts(TDAs_Q0_Eeh_Nkpts) 
savefig(figfolder*"TDAs_Eeh_Nkpts_(nkptsmax_18)_(kcut_1.5).png")

TDAs_Q0_aE_Nkpts, TDAs_Q0_rE_Nkpts = ErrorCalculations(TDAs_Q0_Eeh_Nkpts) ;

ErrorPlot_Nkpts(TDAs_Q0_aE_Nkpts, "Absolute")
savefig(figfolder*"TDAs_Q0_aE_Nkpts_(nkptsmax_18)_(kcut_1.5).png")

ErrorPlot_Nkpts(TDAs_Q0_rE_Nkpts, "Relative")
savefig(figfolder*"TDAs_Q0_rE_Nkpts_(nkptsmax_18)_(kcut_1.5).png")

TDAs_Q0_Eeh_kcut = load(datafolder*"TDAs_Q0_Eeh_kcut_(Nkpts_8649)_(Nkcut_10)_(kcutmax_3).jld2", "TDAs_Q0_Eeh_kcut") ;

ConvergencePlot_kcut(TDAs_Q0_Eeh_kcut, 3)
savefig(figfolder*"TDAs_Q0_Eeh_kcut_(Nkpts_8649)_(Nkcut_10)_(kcutmax_3).png")

TDAs_Q0_aE_kcut, TDAs_Q0_rE_kcut = ErrorCalculations(TDAs_Q0_Eeh_kcut) ;

ErrorPlot_kcut(TDAs_Q0_aE_kcut, "Absolute", 3)
savefig(figfolder*"TDAs_Q0_aE_kcut_(Nkpts_8649)_(Nkcut_10)_(kcutmax_3).png")

ErrorPlot_kcut(TDAs_Q0_rE_kcut, "Relative", 3)
savefig(figfolder*"TDAs_Q0_rE_kcut_(Nkpts_8649)_(Nkcut_10)_(kcutmax_3).png")

TDF_Meh_Q0 = load(datafolder*"TDF_Meh_Q0_(nkpts_15)_(kcut_1.5).jld2", "Meh_Q0") ;

MehPlot(b1, b2, TDF_Meh_Q0, K, 1.5)
savefig(figfolder*"TDF_Meh[K]_Q0_(nkpts_15)_(kcutmax_1.5).png")

MehPlot_ky0(b1, b2, TDF_Meh_Q0, K, 1.5)
savefig(figfolder*"TDF_Meh[K]_Q0_(nkpts_15)_(kcutmax_1.5)_ky0.png")

# depois de gravar por mesmo os numeros dos parametros
dp = "_(nQpts_30)_(nkpts_8649)_(kcut_1.5)"

NQpts = 30
Nkpts = (3+6*15)^2

LE_TDAs_Eeh_Q0 = load(datafolder*"LE_TDAs_Eeh_Q0_(Nkpts_114921).jld2", "LE_TDAs_Eeh_Q0") ;
LE_TDAs_ψeh_Q0 = load(datafolder*"LE_TDAs_ψeh_Q0_(Nkpts_114921).jld2", "LE_TDAs_ψeh_Q0") ;

LE_TDAs_Eeh_Q0_nd = [ LE_TDAs_Eeh_Q0[1], NaN, LE_TDAs_Eeh_Q0[2], LE_TDAs_Eeh_Q0[3], LE_TDAs_Eeh_Q0[4], NaN, LE_TDAs_Eeh_Q0[5], LE_TDAs_Eeh_Q0[6] ] ;

TDAs_Eeh = load(datafolder*"TDAs_Eeh"*dp*".jld2", "TDAs_Eeh") ;
TDAs_ψeh = load(datafolder*"TDAs_ψeh"*dp*".jld2", "TDAs_ψeh") ;

iQ = findfirst(Q -> Q==Γ, Qsympath(30)[1])
print( round.(TDAs_Eeh[iQ, :], digits=3) )

ψshape = [1,2,3,4,5,6,7,8]

folder = figfolder*"TDAs_ψeh_QK_abs2"*dp

ExcitonicΨeh_abs2(TDAs_ψeh, K, folder, ψshape)

folder = figfolder*"TDAs_ψeh_Q0_phase"*dp
ExcitonicΨeh_phase(TDAs_ψeh, Γ, folder)

# lacuna na origem
NRpts, Rℓ, sβ = (1+2*6)^2, Γ, sA
ψshape = [[1,2],3,4,[5,6],[7,8]]

folder = figfolder*"TDAs_ψeh_Q0_Rspace_abs2"*dp*"_sA"
ExcitonicΨeh_Rspace_abs2(TDAs_ψeh, Rℓ, sβ, NRpts, Γ, folder, ψshape)

folder = figfolder*"TDAs_ψeh_Q0_Rspace_phase"*dp
ExcitonicΨeh_Rspace_phase(TDAs_ψeh, Rℓ, sβ, NRpts, Γ, folder)

TDAt_Eeh = load(datafolder*"TDAt_Eeh"*dp*".jld2", "TDAt_Eeh") ;
TDAt_ψeh = load(datafolder*"TDAt_ψeh"*dp*".jld2", "TDAt_ψeh") ;

iQ = findfirst(Q -> Q==Γ, Qsympath(30)[1])
print( round.(TDAt_Eeh[iQ, :], digits=3) )

#folder = figfolder*"TDAt_ψeh_QΓ_abs2"*dp
#ExcitonicΨeh_abs2(TDAt_ψeh, Γ, folder)

#folder = figfolder*"TDAt_ψeh_QΓ_Rspace_abs2"*dp
#ExcitonicΨeh_Rspace_abs2(TDAt_ψeh, [0,0], sA, NRpts, Γ, folder)

Cs_Eeh_Q0 = load(datafolder*"Cs_Eeh_Q0"*dp*".jld2", "Cs_Eeh_Q0") 
Cs_ψeh_Q0 = load(datafolder*"Cs_ψeh_Q0"*dp*".jld2", "Cs_ψeh_Q0") 

Cs_Eeh_QK = load(datafolder*"Cs_Eeh_QK"*dp*".jld2", "Cs_Eeh_QK") 
Cs_ψeh_QK = load(datafolder*"Cs_ψeh_QK"*dp*".jld2", "Cs_ψeh_QK") 

Cs_Eeh_QM = load(datafolder*"Cs_Eeh_QM"*dp*".jld2", "Cs_Eeh_QM") 
Cs_ψeh_QM = load(datafolder*"Cs_ψeh_QM"*dp*".jld2", "Cs_ψeh_QM") ;

println( real.(round.( Cs_Eeh_Q0[1:8], digits=3 )))
println( real.(round.( Cs_Eeh_QK[1:8], digits=3 )))
println( real.(round.( Cs_Eeh_QM[1:8], digits=3 )))

# separating the cv and vc wave-functions
Cs_ψeh_Q0_cv, Cs_ψeh_Q0_vc = zeros(ComplexF64, Nkpts, 8), zeros(ComplexF64, Nkpts, 8)
Cs_ψeh_QK_cv, Cs_ψeh_QK_vc = zeros(ComplexF64, Nkpts, 8), zeros(ComplexF64, Nkpts, 8)
Cs_ψeh_QM_cv, Cs_ψeh_QM_vc = zeros(ComplexF64, Nkpts, 8), zeros(ComplexF64, Nkpts, 8)

for ψ in 1:ψmax
    
    Cs_ψeh_Q0_cv[:,ψ] = Cs_ψeh_Q0[ψ][1:Nkpts]        
    Cs_ψeh_Q0_vc[:,ψ] = Cs_ψeh_Q0[ψ][Nkpts+1:2Nkpts]
    
    Cs_ψeh_QK_cv[:,ψ] = Cs_ψeh_QK[ψ][1:Nkpts]        
    Cs_ψeh_QK_vc[:,ψ] = Cs_ψeh_QK[ψ][Nkpts+1:2Nkpts]
    
    Cs_ψeh_QM_cv[:,ψ] = Cs_ψeh_QM[ψ][1:Nkpts]        
    Cs_ψeh_QM_vc[:,ψ] = Cs_ψeh_QM[ψ][Nkpts+1:2Nkpts]
    
end

#folder = figfolder*"Cs_ψeh_Q0_cv_abs2"*dp
#ExcitonicΨeh_abs2(C_ψeh_Q0_cv, K, folder)

#folder = figfolder*"Cs_ψeh_Q0_vc_abs2"*dp
#ExcitonicΨeh_abs2(C_ψeh_Q0_vc, K, folder)

Ct_Eeh_Q0 = load(datafolder*"Ct_Eeh_Q0"*dp*".jld2", "Ct_Eeh_Q0") 
Ct_ψeh_Q0 = load(datafolder*"Ct_ψeh_Q0"*dp*".jld2", "Ct_ψeh_Q0") 

Ct_Eeh_QK = load(datafolder*"Ct_Eeh_QK"*dp*".jld2", "Ct_Eeh_QK") 
Ct_ψeh_QK = load(datafolder*"Ct_ψeh_QK"*dp*".jld2", "Ct_ψeh_QK") 

Ct_Eeh_QM = load(datafolder*"Ct_Eeh_QM"*dp*".jld2", "Ct_Eeh_QM") 
Ct_ψeh_QM = load(datafolder*"Ct_ψeh_QM"*dp*".jld2", "Ct_ψeh_QM") ;

println( real.(round.( Ct_Eeh_Q0[1:8], digits=3 )))
println( real.(round.( Ct_Eeh_QK[1:8], digits=3 )))
println( real.(round.( Ct_Eeh_QM[1:8], digits=3 )))

# Plot of the enegies levels with different approximations

iQ = findfirst(Q -> Q==M, Qsympath(30)[1])

plot()

scatter!(TDAs_Eeh[iQ, :], c=:red,  markersize=10, label="Singlet")
scatter!(TDAt_Eeh[iQ, :], c=:blue, markersize=6, label="Triplet", markerstrokecolor=:white)

xticks!(1:8)
hline!([ϵg], c=:black, label="", linewidth=3)
plot!(legend=:bottomright)
xlabel!("States")
ylabel!(L"E_{\mathbf{Q}=M}\ (eV)")
plot!(legendtitle="Spin State", legendtitlefontsize = 8)

plot!(xguidefontsize=15)
plot!(yguidefontsize=15)
plot!(xtickfontsize=15)
plot!(ytickfontsize=15)

display(plot!())

#savefig(figfolder*"ApproxComp_Spins_Eeh_QM"*dp*".png")

# Plot of the band structure for Q=0 with different approximations

Qticks = Qsympath(30)[2]
NQpts  = length(Qticks) # because ±3
ψmax   = size(TDAs_Eeh)[2]

plot()
hline!([ϵg], c=:black, label="", linewidth=3)

plot!(Qticks, TDAs_Eeh[:,1],  label="", c=:red)
#scatter!(Qticks, TDAs_Eeh[:,1], c=:red, markersize=3, label="")

plot!(Qticks, TDAt_Eeh[:,1],  label="",  c=:blue, linestyle=:dash)
#scatter!(Qticks, TDAt_Eeh[:,1], c=:blue, markersize=3, label="")

for ψ in 2:8
    plot!(Qticks, TDAs_Eeh[:,ψ], label="", c=:red)
    #scatter!(Qticks, TDAs_Eeh[:,ψ], c=:red, markersize=2, label="")
    
    plot!(Qticks, TDAt_Eeh[:,ψ], label="", c=:blue, linestyle=:dash)
    #scatter!(Qticks, TDAt_Eeh[:,ψ], c=:blue, markersize=2, label="")
    
end   


min = minimum( collect(Iterators.flatten(TDAs_Eeh)) )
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

savefig(figfolder*"ApproxComp_Spins_Eeh"*dp*".png")

# for the comparison
dp = "_(nQpts_30)_(nkpts_8649)_(kcut_1.5)"
TDAs_Eeh = load(datafolder*"TDAs_Eeh"*dp*".jld2", "TDAs_Eeh")

dp = "_(Nkpts_8649)_(kcut_1.5)_(Δd_5)_(dmax_100)" ;

Δd, dmax = 5, 100 ;

m_TDAs_Eeh_Q0_d = load(datafolder*"m_TDAs_Eeh_Q0_d"*dp*".jld2", "m_TDAs_Eeh_Q0_d") ;
m_TDAs_ψeh_Q0_d = load(datafolder*"m_TDAs_ψeh_Q0_d"*dp*".jld2", "m_TDAs_ψeh_Q0_d") ;

#m_TDAs_Eeh_QK_d = load(datafolder*"m_TDAs_Eeh_QK_d"*dp*".jld2", "m_TDAs_Eeh_QK_d") ;
#m_TDAs_ψeh_QK_d = load(datafolder*"m_TDAs_ψeh_QK_d"*dp*".jld2", "m_TDAs_ψeh_QK_d") ;

#m_TDAs_Eeh_QM_d = load(datafolder*"m_TDAs_Eeh_QM_d"*dp*".jld2", "m_TDAs_Eeh_QM_d") ;
#m_TDAs_ψeh_QM_d = load(datafolder*"m_TDAs_ψeh_QM_d"*dp*".jld2", "m_TDAs_ψeh_QM_d") ;

iQ = findfirst(Q -> Q==Γ, Qsympath(30)[1])

ExcitonicEeh_d(m_TDAs_Eeh_Q0_d, TDAs_Eeh[iQ,:], Δd, dmax)
savefig(figfolder*"m_TDAs_Eeh_d_QM"*dp*".png")

# bandstructure for hBN-metal
#m_TDHF_Eeh = load(datafolder*"m_TDHF_Eeh"*dp*".jld2", "m_TDHF_Eeh") ;
#m_TDHF_ψeh = load(datafolder*"m_TDHF_ψeh"*dp*".jld2", "m_TDHF_ψeh") ;

# Plot of the band structure with and without metal 

Qticks = Qsympath(NQpts)[2]
NQpts  = length(Qticks) # because ±3
ψmax   = size(TDF_Eeh)[2]

plot()
hline!([ϵg], c=:black, label="", linewidth=3)

plot!(Qticks, TDHF_Eeh[:,1], label="Isolated hBN", c=:red,  linestyle=:dash)
plot!(Qticks, m_TDHF_Eeh[:,1],  label="hBN-metal heterostructure",  c=:blue, linestyle=:dashdot)

for ψ in 2:ψmax 
    
    plot!(Qticks, TDHF_Eeh[:,ψ], label="", c=:red, linestyle=:dash)
    plot!(Qticks, m_TDHF_Eeh[:,ψ],  label="", c=:blue, linestyle=:dashdot)
    
end    

min = minimum( collect(Iterators.flatten(TDF_Eeh)) )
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
