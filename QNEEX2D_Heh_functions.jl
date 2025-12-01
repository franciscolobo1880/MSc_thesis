using LinearAlgebra
using HCubature
using SparseArrays
using Arpack
using KrylovKit

using Plots
using LaTeXStrings
using ProgressMeter
using Printf

# importing function from another jl file
mainfolder = "C:\\Users\\zuzem\\OneDrive\\Ambiente de Trabalho\\Investigacao\\Dissertacao Mestrado\\Numerical\\"

include(mainfolder*"QNEEX2D_functions.jl")

# Mauricio's references

M_Eeh = [5.5093, 5.5099, 6.4308, 6.4343, 6.5216, 6.5985, 6.6714, 6.6736]

function MauRef()
    hline!([0], c=:black, label="Conduction Band", linewidth=3)
    for i in 1:8    
        hline!([M_Eeh[i]], c=:pink, label=i == 1 ? L"E_n^{BSE}"*" Mauricio" : nothing) 
    end
end

# Helpful functions

rain(N) = cgrad(:lightrainbow, N, categorical = true)

shapes = (:circle, :rect, :utriangle, :hexagon, :star8) ;

# Calculating the energies for various Nkpts for a fixed kcut

function Eeh_Q_Nkpts(b1, b2, Htb_Generic, Heh_Generic, Q, kcut, nkptsmax, ψmax)

    prog = Progress(nkptsmax) 
                                                                                                                                                   
    Eeh_Nkpts = zeros( Float64, nkptsmax, ψmax )
    
    for nkpts in 1:nkptsmax

        Nkpts = ( 3 + 6*nkpts )^2
        Nkpts, kpts, W0, sW0, Etb, φtb, nu, A, R, C = precalculations(b1, b2, grid, Nkpts, Htb_Generic, kcut, 10, 0)
        Meh = Heh_Generic(Htb_Generic, V, W, W0, sW0, 10, 0, Nkpts, kpts, Etb, φtb, Q, kcut, nu, A, R, C)
        Eeh = eigvals( Meh, 1:ψmax ) #.-ϵg 

        Eeh_Nkpts[nkpts, :] = Eeh
        ProgressMeter.next!(prog; showvalues = [(:nkpts,nkpts)]) 
        
    end
    
    return Eeh_Nkpts
    
end

# Plot of the excitonic Q=0 energies vs Nkpts

function ConvergencePlot_Nkpts(Eeh_Nkpts)
    
    nkptsmax = size(Eeh_Nkpts)[1]
    ψmax     = size(Eeh_Nkpts)[2]
    
    #MauRef()
    
    Nkpts_ticks = Int64[]
    for nkpts in 1:nkptsmax 
        Nkpts = (3+6*nkpts)^2
        push!(Nkpts_ticks, Nkpts)  
    end
    
    vspan([8649-500,8649+500], fillcolor = :steelblue, fillalpha = 0.2, label="", linestyle=:dash)
    for (iψ,ψ) in enumerate([1,3,4,5,7])
        plot!(Nkpts_ticks, Eeh_Nkpts[:, ψ], c=rain(5)[iψ], label="")
        scatter!(Nkpts_ticks, Eeh_Nkpts[:, ψ], c=rain(5)[iψ], label="", markershape=shapes[iψ], markersize=7)
    end
    
    str = [ @sprintf "%.1e" N for N in Nkpts_ticks ]
    splice!(str, 1:4, fill("", 4))
    xticks!(Nkpts_ticks, str)
    plot!(xrotation=90, bottom_margin = 5Plots.mm)
    ylabel!(L"E_{\mathbf{Q}=\mathbf{0}}^n\ (eV)")
    plot!(xformatter=Returns(""))
    #xlabel!(L"N_{kpts}")
    
    plot!(xguidefontsize=10)
    plot!(yguidefontsize=15)
    plot!(xtickfontsize=10)
    plot!(ytickfontsize=15)
    
    display(plot!())
    
end

# Calculating, for each given state, the variation of the energies with some parameters (Nkpts or kcut)

function ErrorCalculations(Eeh_p)
    
    Np   = size(Eeh_p)[1]
    ψmax = size(Eeh_p)[2]
    
    aE_p_ψ = zeros( Float64, Np-1, ψmax )
    rE_p_ψ = zeros( Float64, Np-1, ψmax )
    
    for ψ in 1:ψmax
        for p in 1:Np-1
            
            aE = abs(Eeh_p[p+1, ψ]) - abs(Eeh_p[p, ψ])
            rE = abs( aE / Eeh_p[p+1, ψ] )*100 
            
            aE_p_ψ[p,ψ] = aE
            rE_p_ψ[p,ψ] = rE
            
        end
    end
    
    return aE_p_ψ, rE_p_ψ
    
end

# Plotting the errors for the Nkpts convergence

function ErrorPlot_Nkpts(Error_Nkpts, E)

    nkptsmax = size(Error_Nkpts)[1]+1
    ψmax     = size(Error_Nkpts)[2]
    
    Nkpts_ticks = Int64[]
    for nkpts in 1:nkptsmax
        Nkpts = (3+6*nkpts)^2
        push!(Nkpts_ticks, Nkpts) 
    end
    
    vspan([8649-500,8649+500], fillcolor = :steelblue, fillalpha = 0.2, label="", linestyle=:dash)
    for (iψ,ψ) in enumerate([1,3,4,5,7])
        
        if E=="Absolute"
                Error_Nkpts = abs.( Error_Nkpts )
                plot!(Nkpts_ticks[2:nkptsmax], Error_Nkpts[:,ψ], c=rain(5)[iψ], label="", yscale=:log10)
                scatter!(Nkpts_ticks[2:nkptsmax], Error_Nkpts[:,ψ], c=rain(5)[iψ], label="", markershape=shapes[iψ], markersize=7)
            else
                plot!(Nkpts_ticks[2:nkptsmax], Error_Nkpts[:,ψ], c=rain(5)[iψ], xlabel=L"N_{\vec{k}}"*"points")
                scatter!(Nkpts_ticks[2:nkptsmax], Error_Nkpts[:,ψ], c=rain(5)[iψ], markershape=shapes[iψ], markersize=7, label="#$ψ")
            end

    
    end 
    
    plot!(legendtitle="State", legendtitlefontsize = 8)
    
    str = [ @sprintf "%.1e" N for N in Nkpts_ticks ]
    splice!(str, 1:4, fill("", 4))
    xticks!(Nkpts_ticks, str)
    plot!(xrotation=90, bottom_margin = 5Plots.mm)
    ylabel!("$E error")
    
    plot!(xguidefontsize=10)
    plot!(yguidefontsize=15)
    plot!(xtickfontsize=10)
    plot!(ytickfontsize=15)
    
    if E=="Absolute"
        plot!(xformatter=Returns(""))
    end
    
    
    display(plot!())
    
end

# Calculating the energies for various kcut for a fixed Nkpts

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

# Plot of the excitonic Q=0 energies vs kcut

function ConvergencePlot_kcut(Eeh_kcut, kcutmax)
    
    Nkcut = size(Eeh_kcut)[1]
    ψmax  = size(Eeh_kcut)[2]
    
    #MauRef()
    
    Δkcut = kcutmax/Nkcut

    plot()
    vspan!([0, SE_kcut], fillcolor = :pink, fillalpha = 0.2, label="", linestyle=:dash)
    vspan!([1.5-0.15,1.5+0.15], fillcolor = :steelblue, fillalpha = 0.2, label="", linestyle=:dash)
    for (iψ,ψ) in enumerate([1,3,4,5,7])
        x = Δkcut:Δkcut:kcutmax
        plot!(x, Eeh_kcut[:, ψ], c=rain(5)[iψ], label="")
        scatter!(x, Eeh_kcut[:, ψ], c=rain(5)[iψ], label="", markershape=shapes[iψ], markersize=7)
    end

    xlims!((0,kcutmax+Δkcut))

    xticks!(0:Δkcut:kcutmax)
    plot!(xrotation=90)
    ylabel!(L"E_{\mathbf{Q}=\mathbf{0}}^n\ (eV)")
    #xlabel!(L"k_{cut}\ (Å^{-1})")
    
    #plot!(xguidefontsize=15)
    #plot!(xtickfontsize=15)
    plot!(xformatter=Returns(""))
    plot!(yguidefontsize=15)
    plot!(ytickfontsize=15)
    
    plot!(bottom_margin = 2Plots.mm)
    
    display(plot!())  
    
end

# Plotting the errors for the kcut convergence

function ErrorPlot_kcut(Error_kcut, E, kcutmax)
    
    Nkcut = size(Error_kcut)[1]+1
    ψmax  = size(Error_kcut)[2]
    
    Δkcut = kcutmax/Nkcut
    kcut_ticks = Δkcut:Δkcut:kcutmax
    
    plot()
    vspan!([0, SE_kcut], fillcolor = :pink, fillalpha = 0.2, label="", linestyle=:dash)
    vspan!([1.5-0.15,1.5+0.15], fillcolor = :steelblue, fillalpha = 0.2, label="", linestyle=:dash)
    for (iψ,ψ) in enumerate([1,3,4,5,7])
        
        if E=="Absolute"
            Error_kcut = abs.( Error_kcut )
            plot!(kcut_ticks[2:Nkcut], Error_kcut[:,ψ], c=rain(5)[iψ], label="", yscale=:log10)
            scatter!(kcut_ticks[2:Nkcut], Error_kcut[:,ψ], c=rain(5)[iψ], label="", markershape=shapes[iψ], markersize=7)
        else
            plot!(kcut_ticks[2:Nkcut], Error_kcut[:,ψ], c=rain(5)[iψ], label="", xlabel=L"k_{cut}\ (Å^{-1})")
            scatter!(kcut_ticks[2:Nkcut], Error_kcut[:,ψ], c=rain(5)[iψ], label="", markershape=shapes[iψ], markersize=7)
        end
        
    end 
    
    xticks!(0:Δkcut:kcutmax)
    plot!(xrotation=90)
    ylabel!("$E error")
    #plot!(legendtitle="State", legendtitlefontsize = 8)

    xlims!((Δkcut,kcutmax+Δkcut))
    
    plot!(xguidefontsize=15)
    plot!(yguidefontsize=15)
    plot!(xtickfontsize=15)
    plot!(ytickfontsize=15)
    
    if E=="Absolute"
        plot!(xformatter=Returns(""))
    end
    
    plot!(bottom_margin = 2Plots.mm)
    
    display(plot!())  
    
end

# extracting the positions of the kpts only for a given fixed ky

function kLtoRpath(Nkpts, b1, b2, ky) # L to R as in Left to Right
    
    kpts = kgrid(Nkpts, b1, b2)
    
    N = sqrtN(Nkpts)
    Npath = Int( (N-1)/2 )
    posΓ = posk([0,0], kpts)
    
    ΓtoL = zeros(Int64, Npath)
    ΓtoR = zeros(Int64, Npath)
    
    for nkx in 1:Npath
        
        ΓtoL[nkx] = posΓ - (1-N) * nkx + ky
        ΓtoR[nkx] = posΓ + (1-N) * nkx + ky
        
    end
    
    poskpath = vcat( reverse(ΓtoL), posΓ, ΓtoR )
    kptspath = kxpts( kpts[poskpath] )
    
    return kptspath, poskpath
    
end

# Plot of a given matrix line, Meh[k0,:], within the 1BZ

function MehPlot(b1, b2, Meh, k0, kcut) 
    
    Nkpts = size(Meh)[1]
    
    kpts = kgrid(Nkpts, b1, b2)
    
    data = log10.(abs2.( Meh[posk(k0,kpts),:][1:Nkpts] ))
    data = [d == -Inf ? -8 : d for d in data]

    plot()
    for n1 in -1:1
        for n2 in -1:1
                
            G = n1*b1 + n2*b2
            kpts_G = [ k+G for k in kpts]
                
            scatter!( Tuple.(kpts_G), zcolor = data, label="",
                        markersize=2.5, markerstrokewidth=0, grid=false)
            
        end
    end   
    
    plot!(ox0(kcut, k0[1]), oy0(kcut, k0[2]), label="", fill=false, c=:steelblue)
    plot!(ox0(SE_kcut, k0[1]), oy0(SE_kcut, k0[2]), label="", fill=false, c=:pink)
    vline!([k0[1]-kcut, k0[1]+kcut], color=:steelblue, alpha = 0.4, label="", linestyle=:dash)
    vline!([+k0[1]-SE_kcut, +k0[1]+SE_kcut], color=:pink, alpha = 0.4, label="", linestyle=:dash)
    vline!([K[1]], c=:red, label="", linestyle=:dash, alpha = 0.4)
    vline!([-b1[1],+b1[1]], c=:gray, label="", alpha=0.4, linestyle=:dash)
    hline!([0], c=:white, label="")
    vx = (b1[1], 0)
    vy = (0, b1[2])
    v = [ vy, vx, .-vy, .-vx, vy ]
    BZ1 = [ (vx, vy) for (vx, vy) in v ]
    plot!(BZ1, fill=false, color=:gray, label="")
    
    plot!(aspect_ratio=:equal, size=(800,800))
    
    
    xlims!(-2.7,3.5)
    ylims!(-1.6,1.5)
    #xlabel!(L"k_x\ (Å^{-1})")
    plot!(xticks=false)
    ylabel!(L"k_y\ (Å^{-1})")
    plot!(xguidefontsize=15)
    plot!(yguidefontsize=15)
    plot!(xtickfontsize=15)
    plot!(ytickfontsize=15)
    #title!(L"log_{10}(|R_{\mathbf{K},\mathbf{k}_{i}^{\prime}}\|^2)\ (eV)")
    #plot!(colorbar=false)
    display(plot!())  
    
end

# Plot of a given matrix line, Meh[k0,:], along the ky=0 path

function MehPlot_ky0(b1, b2, Meh, k0, kcut) 
    
    Nkpts = size(Meh)[1]
    
    kpts = kgrid(Nkpts, b1, b2)
    kLtoR, poskLtoR = kLtoRpath(Nkpts, b1, b2, 0)
    
    data = log10.(abs2.( Meh[posk(k0,kpts),:][poskLtoR] ))
    data = [d == -Inf ? -8 : d for d in data]

    plot(kLtoR, data, c=:black, label="", size=(1000,400))
    scatter!(kLtoR, data, c=:black, label="", markersize=2) 
    
    vspan!([k0[1]-kcut, k0[1]+kcut], fillcolor = :steelblue, alpha = 0.1, label="")
    vspan!([+k0[1]-SE_kcut, +k0[1]+SE_kcut], fillcolor = :pink, alpha = 0.2, label="")
    vline!([k0[1]-kcut, k0[1]+kcut], color=:steelblue, label="", linestyle=:dash)
    vline!([+k0[1]-SE_kcut, +k0[1]+SE_kcut], color=:pink, label="", linestyle=:dash)
    
    vline!([-b1[1],+b1[1]], c=:gray, label="", linestyle=:dash)
    vline!([K[1]], c=:red, label="", linestyle=:dash)
    
    xlims!(-2.7,3.5)
    xlabel!(L"k_x\ (Å^{-1})")
    ylabel!(L"k_y\ (Å^{-1})")
    plot!(xguidefontsize=15)
    plot!(yguidefontsize=15)
    plot!(xtickfontsize=15)
    plot!(ytickfontsize=15)
    
    plot!(bottom_margin = 10Plots.mm)
    plot!(left_margin = 5Plots.mm)
    plot!(right_margin = 60Plots.mm)
    
    xlabel!(L"\vec{k}=(k_x,0)\ (Å^{-1})")
    ylabel!("")
    display(plot!())
    
end

# Calculating the energy and states just for a particular Q

function ExcitonicEigens_Q(b1, b2, grid, Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, kcut, ψmax, Q)
    
    Nkpts, kpts, W0, sW0, Etb, φtb, nu, A, R, C = precalculations(b1, b2, grid, Nkpts, Htb_Generic, kcut, r0, d)

    Meh_Q = Heh_Generic(Htb_Generic, VH, VF, W0, sW0, r0, d, Nkpts, kpts, Etb, φtb, Q, kcut, nu, A, R, C)
    Eeh_Q, ψeh_Q = eigen( Meh_Q, 1:ψmax )
    #Eeh_Q0, ψeh_Q0 = eigs( sparse(Meh) ); nev=ψmax, which=:SM) #sparse

    return Eeh_Q, ψeh_Q
    
end

# For non-Hermitian matrices we use instead the power method

function ExcitonicEigens_PowerMethod_Q(b1, b2, grid, Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, kcut, ψmax, Q, shift, tol)
    
    Nkpts, kpts, W0, sW0, Etb, φtb, nu, A, R, C = precalculations(b1, b2, grid, Nkpts, Htb_Generic, kcut, r0, d)

    Meh_Q = Heh_Generic(Htb_Generic, VH, VF, W0, sW0, r0, d, Nkpts, kpts, Etb, φtb, Q, kcut, nu, A, R, C)
    Eeh_Q, ψeh_Q = powermethod(Meh_Q, ψmax, shift, tol)

    return Eeh_Q, ψeh_Q
    
end

# Calculating the energy and states of every exciton Q

function ExcitonicEigens(b1, b2, grid, Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, NQpts, kcut, ψmax)
    
    Nkpts, kpts, W0, sW0, Etb, φtb, nu, A, R, C = precalculations(b1, b2, grid, Nkpts, Htb_Generic, kcut, r0, d)

    Qpts  = Qsympath(NQpts)[1]
    NQpts = length(Qpts) # because +[1,3]pts
    prog  = Progress(NQpts)
    
    Eeh_Q = zeros( Float64, NQpts, ψmax )
    ψeh_Q = zeros( ComplexF64, Nkpts, ψmax, NQpts )

    for (iQ, Q) in enumerate(Qpts) 

        Meh = Heh_Generic(Htb_Generic, VH, VF, W0, sW0, r0, d, Nkpts, kpts, Etb, φtb, Q, kcut, nu, A, R, C)        
        Eeh, ψeh = eigen( Meh, 1:ψmax )
        #Eeh, ψeh = eigs( sparse(Meh) ); nev=ψmax, which=:SM) #sparse
        
        Eeh_Q[iQ, :]    = Eeh
        ψeh_Q[:, :, iQ] = ψeh

        ProgressMeter.next!(prog; showvalues = [(:iQ,iQ)])
    end
    
    return Eeh_Q, ψeh_Q
    
end

#  For non-Hermitian matrices we use instead the power method

function ExcitonicEigens_PowerMethod( b1, b2, grid, Htb_Generic, Heh_Generic, VH, VF, r0, d, Nkpts, NQpts, kcut, ψmax, shift, tol)
    
    Nkpts, kpts, W0, sW0, Etb, φtb, nu, A, R, C = precalculations(b1, b2, grid, Nkpts, Htb_Generic, kcut, r0, d)

    Qpts  = Qsympath(NQpts)[1]
    NQpts = length(Qpts) # because +[1,3]pts
    prog  = Progress(NQpts)
    
    Eeh_Q = zeros( Float64, NQpts, ψmax )
    ψeh_Q = zeros( ComplexF64, 2*Nkpts, ψmax, NQpts )

    for (iQ, Q) in enumerate(Qpts) 

        Meh = Heh_Generic(Htb_Generic, VH, VF, W0, sW0, r0, d, Nkpts, kpts, Etb, φtb, Q, kcut, nu, A, R, C)        
        Eeh, ψeh = powermethod(Meh, ψmax, shift, tol)
        
        Eeh_Q[iQ, :]    = real.(Eeh[1:ψmax])
        ψeh_Q[:, :, iQ] = hcat(ψeh[1:8]...)

        ProgressMeter.next!(prog; showvalues = [(:iQ,iQ)])
    end
    
    return Eeh_Q, ψeh_Q
    
end

# Plot of the Excitons band structure

function ExcitonicBandStructure(Eeh_Q, NQpts)
    
    Qticks = Qsympath(NQpts)[2]
    NQpts  = length(Qticks) # because ±3
    ψmax   = size(Eeh_Q)[2]

    plot()
    hline!([ϵg], c=:black, label="", linewidth=3)

    for ψ in 1:ψmax  
        plot!(Qticks, Eeh_Q[:,ψ], label="", c=rain(ψmax)[ψ])
        scatter!(Qticks, Eeh_Q[:,ψ], label="", c=rain(ψmax)[ψ], markersize=2)
    end    

    min = minimum( collect(Iterators.flatten(Eeh_Q)) )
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
    
end

# Plot of the absolute valued wave functions squared (for a given exciton momentum q)

function ExcitonicΨeh_abs2(ψeh, Q, folder, ψshape)
    
    Nkpts = size(ψeh)[1]
    ψmax  = size(ψeh)[2]
    NQpts = size(ψeh)[3]
    
    Qpts = Qsympath(NQpts)[1]
    iQ   = posk(Q, Qpts)
    
    kpts = kgrid(Nkpts, b1, b2)

    for ψ in ψshape
        
        if length(ψ)==1
            
            ψeh_abs2 = abs2.(ψeh[:, ψ, iQ]) / maximum(abs2.(ψeh[:, ψ, iQ]))
            
        elseif length(ψ)==2
            
            ψeh_abs2 = ( abs2.(ψeh[:, ψ[1], iQ]) .+ abs2.(ψeh[:, ψ[2], iQ]) ) / maximum( abs2.(ψeh[:, ψ[1], iQ]) .+ abs2.(ψeh[:, ψ[2], iQ]) )
            
        end      
        
        plot()
        for n1 in -1:1
            for n2 in -1:1
                
                G = n1*b1 + n2*b2
                kpts_G = [ k+G for k in kpts]
                
                scatter!( Tuple.(kpts_G), zcolor = ψeh_abs2,
                          markersize=3, markerstrokewidth=0, grid=false, label="", size=(700,700))
            end
        end       
        
        annotate!( -b1[1]+0.6, b1[1]-0.2, text("#$ψ", :white, 30))
        
        plot!(aspect_ratio=:equal)
        xlims!(-b1[1],b1[1])
        ylims!(-b1[1],b1[1])
        plot!(colorbar=false)
        xaxis!(false)
        yaxis!(false)
        plot!(xtick=false)
        plot!(ytick=false)
        #display(plot!())
        
        savefig(folder*"_#$ψ.png")
        
    end 
    
end

# Plot the wave functions in real space (for a given exciton momentum q)

function ExcitonicΨeh_Rspace_abs2(ψeh, Rℓ, sβ, NRpts, Q, folder, ψshape)
    
    ψehR = ψeh_Rspace(ψeh, Rℓ, sβ, NRpts, Q)
    
    ψmax  = size(ψeh)[2]

    Rpts_sA = Rgrid(NRpts, a1, a2, sA)
    Rpts_sB = Rgrid(NRpts, a1, a2, sB)
    
    Rpts_plot = Rgrid( (1+2*10)^2, a1, a2, sA)
    v = [ sA, sA+δ1, sA+δ1-δ3, sA+δ1-δ3+δ2, sA+δ1-δ3+δ2-δ1, sA+δ1-δ3+δ2-δ1+δ3, sA+δ1-δ3+δ2-δ1+δ3-δ2]
    hex(i) = [ (Rpts_plot[i][1] + vx, Rpts_plot[i][2] + vy) for (vx, vy) in v ]
    
    c = 11*a1[1]
    box = [ (-c,-c+a1[1]), (c,-c+a1[1]), (c,c), (-c,c), (-c,-c+a1[1])]
    
    for ψ in ψshape
        
        if length(ψ)==1
            
            ψehR_abs2_A = abs2.(ψehR[:, 1, ψ]) / maximum(abs2.(ψehR[:, 1, ψ]))
            ψehR_abs2_B = abs2.(ψehR[:, 2, ψ]) / maximum(abs2.(ψehR[:, 2, ψ]))
            
        elseif length(ψ)==2
            
            ψehR_abs2_A = ( abs2.(ψehR[:, 1, ψ[1]]) .+ abs2.(ψehR[:, 1, ψ[2]]) ) / maximum( abs2.(ψehR[:, 1, ψ[1]]) .+ abs2.(ψehR[:, 1, ψ[2]]) )
            ψehR_abs2_B = ( abs2.(ψehR[:, 2, ψ[1]]) .+ abs2.(ψehR[:, 2, ψ[2]]) ) / maximum( abs2.(ψehR[:, 2, ψ[1]]) .+ abs2.(ψehR[:, 2, ψ[2]]) )
            
        end      
        
        plot()
        for i in 1:length(Rpts_plot)
            plot!(hex(i), color=:lightgray, label="")
        end
        
        scatter!( Tuple.(Rpts_sA), zcolor = ψehR_abs2_A,
                  c=:Purples, label="", markersize=15, framestyle = :box )
        scatter!( Tuple.(Rpts_sB), zcolor = ψehR_abs2_B,
                  c=:Purples, label="", markersize=15, framestyle = :box )
        
        scatter!( (sβ[1], sβ[2]), label="", markersize=3, c=:black, markerstrokewidth=0)
        vline!([0], c=:black, linestyle=:dash, label="")
        #annotate!( -5*a0+1.5, 5*a0+0.5, text("#$ψ", :black, 30))
        plot!(aspect_ratio=:equal, size=(800,800))
        plot!(colorbar=false)
        #xlabel!(L"k_x\ (Å)")
        #ylabel!(L"k_y\ (Å)")
        xaxis!(false)
        yaxis!(false)
        plot!(xtick=false)
        plot!(ytick=false)

        plot!(box, color=:black, label="", linewidth=2)
        xlims!(-c-0.05, c+0.05)
        ylims!(-c+a1[1]-0.05, c+0.05)
        
        display(plot!())
          
        savefig(folder*"_#$ψ.png")
        
    end
    
end

# Plot of the wave functions phase (for a given exciton momentum q)

function ExcitonicΨeh_phase(ψeh, Q, folder)
    
    Nkpts = size(ψeh)[1]
    ψmax  = size(ψeh)[2]
    NQpts = size(ψeh)[3]
    
    kpts = kgrid(Nkpts, b1, b2)
    
    Qpts = Qsympath(NQpts)[1]
    iQ   = posk(Q, Qpts)
    
    for ψ in 1:ψmax
        
        ψeh_phase = angle.(ψeh[:, ψ, iQ])
        
        ψeh_abs2  = abs2.(ψeh[:, ψ, iQ])
        ψeh_abs2 /= maximum(ψeh_abs2)
    
        vx = (b1[1], 0)
        vy = (0, b1[2])
        v = [ vy, vx, .-vy, .-vx, vy ]
        BZ1 = [ (vx, vy) for (vx, vy) in v ]
        plot(BZ1, fill=true, alpha=0.03, color=:black, label="", linealpha=0.5)
        
        scatter!( Tuple.(kpts), zcolor = ψeh_phase, alpha = ψeh_abs2, 
            c=:hsv, markersize=3, markerstrokewidth=0, grid=false, colorbar=false, label="")
        
        vline!([0], c=:gray, label="", alpha=0.5, linestyle=:dash)
        annotate!(0.2, b1[1]/2*12/13, text(L"k_y", :gray75, 30))
        
        plot!(aspect_ratio=:equal, size=(800,800))
        xlims!(-b1[1],b1[1])
        ylims!(-b1[2],b1[2])
        xaxis!(false)
        yaxis!(false)
        plot!(xtick=false)
        plot!(ytick=false)
        
        display(plot!())
        
        savefig(folder*"_#$ψ.png")
        
    end 
    
end

# Plot the wave functions in real space (for a given exciton momentum q)

function ExcitonicΨeh_Rspace_phase(ψeh, Rℓ, sβ, NRpts, Q, folder)
    
    ψehR = ψeh_Rspace(ψeh, Rℓ, sβ, NRpts, Q)
    ψehR_phase = angle.(ψehR)
    
    ψmax  = size(ψeh)[2]
    
    ψehR_abs2  = abs2.(ψehR)
    for ψ in 1:ψmax
        max_sA_ψ = maximum( ψehR_abs2[:, 1, ψ] )
        ψehR_abs2[:, 1, ψ] /= max_sA_ψ
        max_sB_ψ = maximum( ψehR_abs2[:, 2, ψ] )
        ψehR_abs2[:, 2, ψ] /= max_sB_ψ
    end

    Rpts_sA = Rgrid(NRpts, a1, a2, sA)
    Rpts_sB = Rgrid(NRpts, a1, a2, sB)
    
    Rpts_plot = Rgrid( (1+2*10)^2, a1, a2, sA )
    v = [ sA, sA+δ1, sA+δ1-δ3, sA+δ1-δ3+δ2, sA+δ1-δ3+δ2-δ1, sA+δ1-δ3+δ2-δ1+δ3, sA+δ1-δ3+δ2-δ1+δ3-δ2]
    hex(i) = [ (Rpts_plot[i][1] + vx, Rpts_plot[i][2] + vy) for (vx, vy) in v ]
    
    if sβ == sA 
        folder *= "_sA"
    elseif sβ == sB 
        folder *= "_sB"
    end
    
    for ψ in 1:ψmax
        
        plot()
        for i in 1:length(Rpts_plot)
            plot!(hex(i), color=:lightgray, label="")
        end
        
        scatter!( Tuple.(Rpts_sA), zcolor = ψehR_phase[:, 1, ψ], c=:RdYlBu, alpha = ψehR_abs2[:, 1, ψ],
                  label="", markersize=10, markerstrokewidth=0, clims=(-π, +π))
        scatter!( Tuple.(Rpts_sB), zcolor = ψehR_phase[:, 2, ψ], c=:RdYlBu, alpha = ψehR_abs2[:, 2, ψ],
                  label="", markersize=10, markerstrokewidth=0, clims=(-π, +π))
        
        scatter!( (0, 0), label="", markersize=5, c=:yellow, markerstrokewidth=0)
        scatter!( (sβ[1], sβ[2]), label="", markersize=3, c=:red, markerstrokewidth=0)
        vline!([0], c=:black, linestyle=:dash, label="")
        annotate!( -5*a0+1.5, 5*a0+0.5, text("#$ψ", :black, 30))
        plot!(aspect_ratio=:equal, size=(800,800))
        plot!(colorbar=false)
        #xlabel!(L"k_x\ (Å)")
        #ylabel!(L"k_y\ (Å)")
        xaxis!(false)
        yaxis!(false)
        plot!(xtick=false)
        plot!(ytick=false)
        lim = 11*a1[1]
        xlims!(-lim, lim)
        ylims!(-lim+a1[1], lim)
        
        display(plot!())
        
        savefig(folder*"_#$ψ.png")
        
    end
    
end

# Calculating the energy and states for a specific exciton Q for various distances d

function ExcitonicEigens_Metal(b1, b2, grid, Htb_Generic, Heh_Generic, VH, VF, r0, Q, Nkpts, kcut, ψmax, Δd, dmax)
    
    Nkpts, kpts, W0, sW0, Etb, φtb, nu, A, R, C = precalculations(b1, b2, grid, Nkpts, Htb_Generic, kcut, r0, d)

    dpts  = 0:Δd:dmax
    Ndpts = length(dpts) 
    prog  = Progress(Ndpts)
    
    Eeh_d = zeros( Float64, Ndpts, ψmax )
    ψeh_d = zeros( ComplexF64, Nkpts, ψmax, Ndpts )

    for (id, d) in enumerate(dpts) 

        Meh = Heh_Generic(Htb_Generic, VH, VF, W0, sW0, r0, d, Nkpts, kpts, Etb, φtb, Q, kcut, nu, A, R, C)        
        Eeh, ψeh = eigen( Meh, 1:ψmax )
        #Eeh, ψeh = eigs( sparse(Meh) ); nev=ψmax, which=:SM) #sparse
                
        Eeh_d[id, :]    = Eeh
        ψeh_d[:, :, id] = ψeh

        ProgressMeter.next!(prog; showvalues = [(:id,id)])
    end
    
    return Eeh_d, ψeh_d
    
end

# Plot of the excitons energies for a given Q and various d

function ExcitonicEeh_d(Eeh_d, Eeh, Δd, dmax)
    
    dpts = Δd:Δd:dmax
    ψmax = size(Eeh_d)[2]
    
    plot()
    #hline!([ϵg], c=:black, label="", linewidth=3)
    [hline!([Eeh[ψ]], c=:black, label="", linewidth=1) for ψ in 1:ψmax] 
    for (iψ, ψ) in enumerate([1,3,4,5,7])
        plot!(dpts, Eeh_d[:,ψ], label="", c=rain(5)[iψ])
        scatter!(dpts, Eeh_d[:,ψ], label="", c=rain(5)[iψ], markersize=5)
    end  

    #xticks!(dpts)
    ylabel!(L"E^{bright}_X(d)\ \ (eV)")
    xlabel!(L"d\ (Å)")
    
    plot!(xguidefontsize=15)
    plot!(yguidefontsize=15)
    plot!(xtickfontsize=12)
    plot!(ytickfontsize=12)
    
    display(plot!())
    
end
