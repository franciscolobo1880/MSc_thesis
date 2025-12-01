using LinearAlgebra
using HCubature
using SparseArrays
using Arpack
using FFTW

using Plots
using LaTeXStrings
using ProgressMeter
using FileIO
using Measures
using Printf

# importing function from another jl file
mainfolder = "C:\\Users\\zuzem\\OneDrive\\Ambiente de Trabalho\\QNEEX2D\\"

include(mainfolder*"QNEEX2D_functions.jl")
include(mainfolder*"QNEEX2D_Heh_functions.jl")

# saving data directory
datafolder = mainfolder * "data\\"

# saving images directory
figfolder = mainfolder * "fig\\"
;

# plot of the grid

NRpts = 25

RAplot = Rgrid(NRpts, a1, a2, sA)
RBplot = Rgrid(NRpts, a1, a2, sB)

plot()

v = [ sA, sA+δ1, sA+δ1-δ3, sA+δ1-δ3+δ2, sA+δ1-δ3+δ2-δ1, sA+δ1-δ3+δ2-δ1+δ3, sA+δ1-δ3+δ2-δ1+δ3-δ2]
hex(i) = [ (RAplot[i][1] + vx, RAplot[i][2] + vy) for (vx, vy) in v ]
for i in 1:length(RAplot)
    plot!(hex(i), color=:lightgray, label="")
end

# --- plotting the various grids and symmetry points ---
scatter!(Tuple.(RAplot), color=:red, label="", markersize=20)
scatter!(Tuple.(RBplot), color=:dodgerblue, label="", markersize=20)

annotate!(0, -0.5, text(L"A", :red, 40))
annotate!(δ3[1]+0.3, δ3[2]-0.4, text(L"B", :dodgerblue, 40))

GR.setarrowsize(1)
plot!([0, δ1[1]], [0, δ1[2]], c=:black, arrow=:closed, linewidth=scalearrow, label="")
annotate!(0, δ1[2]+0.6, text(L"\vec{δ}_1", :black, 40))

plot!([0, δ2[1]], [0, δ2[2]], c=:black, arrow=:closed, linewidth=scalearrow, label="")
annotate!(δ2[1], δ2[2]+0.6, text(L"\vec{δ}_2",:black,40))

plot!([0, δ3[1]], [0, δ3[2]], c=:black, arrow=:closed, linewidth=scalearrow, label="")
annotate!(δ3[1], δ3[2]+0.6, text(L"\vec{δ}_3",:black,40))

plot!([0, a1[1]], [0, a1[2]], c=:black, arrow=:closed, linewidth=scalearrow, label="")
annotate!(a1[1]+0.4, a1[2]+0.4, text(L"\vec{a}_1",:black,40))

plot!([0, a2[1]], [0, a2[2]], c=:black, arrow=:closed, linewidth=scalearrow, label="")
annotate!(a2[1]-0.6, a2[2]+0.4, text(L"\vec{a}_2",:black,40))

plot!([2*a1[1]+0.05, 2*a1[1]+0.05], [δ1[2]/2, δ1[2]], c=:black, arrow=:closed, linewidth=scalearrow, label="")
plot!([2*a1[1]+0.05, 2*a1[1]+0.05], [δ1[2]/2, 0], c=:black, arrow=:closed, linewidth=scalearrow, label="")
annotate!(2*a1[1]+0.5, δ1[2]/2, text(L"\frac{a_0}{\sqrt{3}}",:black,30))

x = 3*a1[1]
y = 3*a1[1]
plot!(aspect_ratio=:equal, size=(800,800))
xlims!(-x-0.01, x)
ylims!(-y, y)
xgrid!(false)
ygrid!(false)
xlabel!(L"x\ (Å)")
ylabel!(L"y\ (Å)")
plot!(xguidefontsize=20)
plot!(yguidefontsize=20)
plot!(xtickfontsize=15)
plot!(ytickfontsize=15)

savefig(figfolder*"honeycomb.png")

# all high simmetry points around the hexagonal honeycomb structure

R(θ) = [cos(θ) -sin(θ); sin(θ) cos(θ)]
R6(n) = R(2π/6*n)

Ks, Ms = [], []  
for n in 0:5
    
    Krot = R6(n)*K
    push!(Ks, Krot)
    
    Mrot = R6(n)*M
    push!(Ms, Mrot)
    
end

# plot of the continuos grid in recriprocal space

plot()

# --- plotting the reciprocal vectors ---
scalearrow = 1.5
GR.setarrowsize(scalearrow)
plot!( ( [ 0, b1[1] ], [ 0, b1[2] ] ), label="", c=:black, arrow=:closed, linewidth=scalearrow)
annotate!(b1[1], b1[2]+0.3, text(L"\vec{b}_1",:black,30))
plot!( ( [ 0, b2[1] ], [ 0, b2[2] ] ), label="", c=:black, arrow=:closed, linewidth=scalearrow)
annotate!(b2[1], b2[2]+0.3, text(L"\vec{b}_2",:black,30))
#plot!( ( [ 0, b1[1] ], [ 0, -b1[2] ] ), label="", c=:black, arrow=:closed, linewidth=scalearrow)
#annotate!(b1[1], -b1[2]-0.3, text(L"-\vec{b}_1",:black,30))
#plot!( ( [ 0, b2[1] ], [ 0, -b2[2] ] ), label="", c=:black, arrow=:closed, linewidth=scalearrow)
#annotate!(b2[1], -b2[2]-0.3, text(L"-\vec{b}_2",:black,30))

# --- fucntion for the patches of the nBZ ---
vx = (b1[1], 0)
vy = (0, b1[2])
v = [ vy, vx, .-vy, .-vx, vy ]
nBZ(n1, n2) = [ (G(n1, n2)[1] + vx, G(n1, n2)[2] + vy) for (vx, vy) in v ]
plot!(nBZ(0, 0), fill=true, alpha=0.03, color=:black, linealpha=0.5, label="")
for n1 in [-1,1]
    for n2 in [-1,1]
        plot!(nBZ(n1, n2), fill=false, color=:black, linealpha=0.5, label="")
    end
end

# --- plotting symmetry points ---
scatter!((0,0), label="", c=:yellow, markersize=10)
annotate!(0.05, 0.25, text(L"Γ", :black, 25))

scatter!(Tuple.(Ms), label="", c=:lime, markersize=10)
annotate!(Ms[6][1], -Ms[6][2]+0.25, text(L"M",:black,25))

scatter!( (K[1],K[2]) , label="", c=:red, markersize=10)
annotate!(K[1], K[2]+0.25, text(L"K", :black, 25))
scatter!( (-K[1],-K[2]) , label="", c=:red, markersize=10)
annotate!(-K[1], -K[2]+0.25, text(L"-K",:black,25))

plot!(legend = false)
xlims!( (-3, +3))
ylims!( (-2, +2))
plot!(aspect_ratio=:equal, size=(800,800))
xlabel!(L"k_x\ (Å^{-1})")
ylabel!(L"k_y\ (Å^{-1})")
xgrid!(false)
ygrid!(false)
plot!(xguidefontsize=15)
plot!(yguidefontsize=15)
plot!(xtickfontsize=15)
plot!(ytickfontsize=15)

display(plot!())

savefig(figfolder*"1BZ.png")

# plot of the Umklapp within a continuos grid in recriprocal space

plot()

# --- plotting the 1BZ patch ---
vx = (b1[1], 0)
vy = (0, b1[2])
v = [ vy, vx, .-vy, .-vx, vy ]
BZ1 = [ (vx, vy) for (vx, vy) in v ]
plot!(BZ1, fill=true, alpha=0.03, color=:black, label="", linealpha=0.5)

# --- plotting symmetry points ---
scatter!((0,0), label="", c=:yellow, markersize=5)
annotate!(0, 0.2, L"Γ")
#scatter!(Tuple.(Ks), label="", c=:red, markersize=5)
#annotate!(K[1], K[2]+0.2, L"K")
#scatter!(Tuple.(Ms), label="", c=:lime, markersize=5)
#annotate!(M[1], -M[2]+0.2, L"M")

# --- plotting the Umklapp process ---

q = [1, 0.3]
p = q + b2
UG = q - p

scalearrow = 0.5
GR.setarrowsize(scalearrow)
plot!( ( [ p[1], q[1] ], [ p[2], q[2] ] ), label="", c=:purple, arrow=:closed, linewidth=scalearrow)
annotate!(0, 1, text(L"\vec{G}", color=:purple))
plot!( ( [ 0, q[1] ], [ 0, q[2] ] ), label="", c=:black, arrow=:closed, linewidth=scalearrow)
annotate!( q[1], q[2]+0.15, L"\vec{q}")
plot!( ( [ 0, p[1] ], [ 0, p[2] ] ), label="", c=:black, arrow=:closed, linewidth=scalearrow)
annotate!( p[1]-0.1, p[2]-0.15, L"\vec{p}")

plot!(legend = false)
plot!(aspect_ratio=:equal, size=(800,800))
xlabel!(L"k_x\ (Å^{-1})")
ylabel!(L"k_y\ (Å^{-1})")
xgrid!(false)
ygrid!(false)
xlims!( (-3, +3))
ylims!( (-2, +2))

#savefig(figfolder*"1BZ_Umk.png")

# plot of the discret grid in recriprocal space

Nkpts = (3+6*3)^2
print("Nkpts = $Nkpts")

kplot = kgrid(Nkpts, b1, b2)

plot()

# --- plotting the reciprocal vectors ---
scalearrow = 0.5
GR.setarrowsize(scalearrow)
plot!( ( [ 0, b1[1] ], [ 0, b1[2] ] ), label="", c=:black, arrow=:closed, linewidth=scalearrow)
annotate!(b1[1]+0.1, b1[2]+0.1, L"\vec{b}_1")
plot!( ( [ 0, b2[1] ], [ 0, b2[2] ] ), label="", c=:black, arrow=:closed, linewidth=scalearrow)
annotate!(b2[1]-0.1, b2[2]+0.15, L"\vec{b}_2")

# --- plotting the tiny patches of the 1BZ ---
vx = (tinyb1(Nkpts)[1], 0)
vy = (0, tinyb1(Nkpts)[2])
v = [ vy, vx, .-vy, .-vx, vy ]
BZi(i) = [ (kplot[i][1] + vx, kplot[i][2] + vy) for (vx, vy) in v ]
for i in 1:length(kplot)
    plot!(BZi(i), fill=true, alpha=0.03, color=:black, label="", linealpha=0.1)
end

# --- plotting the various grids and symmetry points ---
scatter!(Tuple.(kplot), label="1st Brillouin zone", c=:black, markersize=3)
xlabel!(L"k_x")
ylabel!(L"k_y")

# --- just to see how the grid in built ---
#scatter!( (kplot[1][1],kplot[1][2]), label="", color=:orange)
#scatter!( (kplot[1+1][1],kplot[1+1][2]), label="", color=:fuchsia)
#scatter!( (kplot[1+15][1],kplot[1+15][2]), label="", color=:blue)
#scatter!( (kplot[2*sqrtN(Nkpts)][1],kplot[2*sqrtN(Nkpts)][2]), label="", color=:white)

# --- plotting symmetry points ---
scatter!((0,0), label="", c=:yellow, markersize=5)
scatter!(Tuple.(Ms), label="", c=:lime, markersize=5)
scatter!( (K[1],K[2]) , label="", c=:red, markersize=5)
scatter!( (-K[1],-K[2]) , label="", c=:red, markersize=5)

plot!(legend = false)
plot!(aspect_ratio=:equal, size=(800,800))
xlabel!("")
ylabel!("")
plot!(xticks=false)
plot!(yticks=false)
xaxis!(false)
yaxis!(false)
xgrid!(false)
ygrid!(false)
xlims!( (-3, +3))
ylims!( (-2, +2))

savefig(figfolder*"1BZdiscrete.png")

# plot of the discret grid in recriprocal space for the symmetry path

plot()

# --- function for the patches of the nBZ ---
vx = (b1[1], 0)
vy = (0, b1[2])
v = [ vy, vx, .-vy, .-vx, vy ]
nBZ(n1, n2) = [ (G(n1, n2)[1] + vx, G(n1, n2)[2] + vy) for (vx, vy) in v ]
plot!(nBZ(0, 0), fill=true, alpha=0.03, color=:black, linealpha=0.5, label="")

# --- plotting symmetry points ---
scatter!((0,0), label="", c=:yellow, markersize=10)
annotate!(0.05, 0.25, text(L"Γ", :black, 25))

scatter!(Tuple.(Ms), label="", c=:lime, markersize=10)
annotate!(Ms[6][1], -Ms[6][2]+0.25, text(L"M",:black,25))

scatter!( (K[1],K[2]) , label="", c=:red, markersize=10)
annotate!(K[1]+0.22, K[2], text(L"K", :black, 25))

# --- plotting the discrete qpts along the symmetry path
scatter!(Tuple.(Qsympath(30)[1]), c=:black, label="", markersize=3)

plot!(legend = false)
xlims!( (-3, +3))
ylims!( (-2, +2))
plot!(aspect_ratio=:equal, size=(800,800))
xlabel!(L"Q_x\ (Å^{-1})")
ylabel!(L"Q_y\ (Å^{-1})")
xgrid!(false)
ygrid!(false)
plot!(xguidefontsize=20)
plot!(yguidefontsize=20)
plot!(xtickfontsize=20)
plot!(ytickfontsize=20)

display(plot!())

savefig(figfolder*"Qsympath.png")

# plot of the discret grid in recriprocal space with the low-energy radius

Nkpts = (3+6*3)^2
print("Nkpts = $Nkpts")

kplot = kgrid(Nkpts, b1, b2)

plot()

# --- plotting the tiny patches of the 1BZ ---
vx = (tinyb1(Nkpts)[1], 0)
vy = (0, tinyb1(Nkpts)[2])
v = [ vy, vx, .-vy, .-vx, vy ]
BZi(i) = [ (kplot[i][1] + vx, kplot[i][2] + vy) for (vx, vy) in v ]
for i in 1:length(kplot)
    plot!(BZi(i), fill=true, alpha=0.03, color=:black, label="", linealpha=0.1)
end

# --- plotting the various grids and symmetry points ---
scatter!(Tuple.(kplot), label="1st Brillouin zone", c=:black, markersize=3)

scatter!(Tuple.(kptscirc(kplot, +1, SE_kcut)), label="", color=:pink, markersize=3)
plot!(ox0(SE_kcut, +K[1]), oy0(SE_kcut, +K[2]), label="", fill=true, alpha=0.5, color=:pink)


# --- plotting symmetry points ---
scatter!((0,0), label="", c=:yellow, markersize=5)
scatter!(Tuple.(Ms), label="", c=:lime, markersize=5)
scatter!( (K[1],K[2]) , label="", c=:red, markersize=5)
scatter!( (-K[1],-K[2]) , label="", c=:red, markersize=5)

plot!(legend = false)
plot!(aspect_ratio=:equal, size=(800,800))
xlabel!(L"k_x\ (Å^{-1})")
ylabel!(L"k_y\ (Å^{-1})")
xgrid!(false)
ygrid!(false)
xlims!( (-2.7, +2.7))
ylims!( (-1.7, +1.7))

#savefig(figfolder*"1BZdiscrete_LowEnergy.png")

# plot of the discret grid in recriprocal space for the integral areas

Nkpts = (3)^2

kplot = kgrid(Nkpts, b1, b2)

plot()

# --- plotting the tiny patches of the 1BZ ---
vx = (tinyb1(Nkpts)[1], 0)
vy = (0, tinyb1(Nkpts)[2])
v = [ vy, vx, .-vy, .-vx, vy ]
BZi(i) = [ (kplot[i][1] + vx, kplot[i][2] + vy) for (vx, vy) in v ]
for i in 1:length(kplot)
    plot!(BZi(i), fill=true, alpha=0.03, color=:black, label="", linealpha=0.4)
end

# --- plotting the areas fo integration --

plot!(BZi(5), fill=true, color=:steelblue, label="", alpha=0.5, linecolor=:black)

Ro = tinyb1(Nkpts)[1] * tinyb1(Nkpts)[2] / norm( tinyb1(Nkpts) ) 
plot!(ox(Ro), oy(Ro), label="", fill=true, color=:yellow, alpha=0.8, linecolor=:black)

# --- plotting symmetry points ---
#scatter!((0,0), label="", c=:yellow, markersize=5)
scatter!(Tuple.(Ms), label="", c=:lime, markersize=10)
scatter!( (K[1],K[2]) , label="", c=:red, markersize=10)
scatter!( (-K[1],-K[2]) , label="", c=:red, markersize=10)

# --- plotting the various grids and symmetry points ---
scatter!(Tuple.(kplot), label="1st Brillouin zone", c=:black, markersize=5)

plot!(legend = false)
plot!(aspect_ratio=:equal, size=(800,800))
xlabel!("")
ylabel!("")
plot!(xticks=false)
plot!(yticks=false)
xaxis!(false)
yaxis!(false)
xgrid!(false)
ygrid!(false)
xlims!( (-2.7, +2.7))
ylims!( (-1.7, +1.7))

display(plot!())

savefig(figfolder*"1BZdiscrete_ints.png")

# Plot of the eletronic band along the path of symmetry

Nksym = 1000

ks = Qsympath(Nksym)[1]
kt = Qsympath(Nksym)[2]

bs = [bs_hBN(k) for k in ks]

hspan([-ϵg/2, +ϵg/2], linecolor=:snow2, fillcolor=:snow2, label="")

plot!(kt, bs, linewidth=3, label="", c="blue")
plot!(kt, -bs, linewidth=3, label="", c="red")

plotmin = minimum( collect(Iterators.flatten(-bs)) ) - 1.5
    
vline!([0], c=:black, label="", alpha=0.4)
annotate!(0, plotmin, text(L"Γ", :black))
    
vline!([norm(K)], c=:black, label="", alpha=0.4)
annotate!(norm(K), plotmin, text(L"K", :black))
    
vline!([norm(K)+norm(M-K)], c=:black, label="", alpha=0.4)
annotate!(norm(K)+norm(M-K), plotmin-0.015, text(L"M", :black))
    
vline!([norm(K)+norm(M-K)+norm(M)], c=:black, label="", alpha=0.4)
annotate!(norm(K)+norm(M-K)+norm(M), plotmin, text(L"Γ", :black))

plot!(xticks = false)
ylabel!(L"E(\vec{k}): Γ→C→M→Γ\ (eV)")
plot_bs = xlabel!((L"\vec{k}\ (Å^{-1})"))
    
display(plot!())

#savefig(figfolder*"bs_hBN.png")

# Plot of the density of states

Nkpts = 1000000
ΔE    = 0.08

kpts = kgrid(Nkpts, b1, b2)  
bs   = [bs_hBN(k) for k in kpts]
Emax = maximum(bs)+1
Es   = -Emax:ΔE:Emax

DoS_hBN = DoS(Nkpts, b1, b2, ΔE, bs_hBN)

vspan([-ϵg/2, +ϵg/2], linecolor=:snow2, fillcolor=:snow2, label="")
plot!(Es, DoS_hBN, label="", c=:black)
plot!(-Es, DoS_hBN, label="", c=:black)

ylabel!("DoS(E) (a.u)")
#plot!(yticks=false)
#plot!(xticks=false)
#plot!(yaxis=false)
#plot!(xaxis=false)

display(plot!())

#savefig(figfolder*"DoS_hBN.png")

# Plot of the metal-screened Coulomb

ks = 0.0001:0.0001:0.1
r0 = 10
ds = 10:10:100

Vk = V.(ks,r0,Inf,0,0)
sVk(d) = sV.(ks,r0,d,0,0)

plot(ks, Vk, label="", c=:black, yaxis=:log10)
for (id,d) in enumerate(ds)
    plot!(ks, sVk(d), label="$d", c=rain(length(ds))[id], yaxis=:log10)
end

plot!(legendtitle="Distance d "*L"\ (Å)", legendtitlefontsize = 5)
plot!(xlabel=L"\mathbf{|k|}\ (Å^{-1})")
plot!(ylabel=L"V\ (eV)")

plot!(xguidefontsize=13)
plot!(yguidefontsize=13)
plot!(xtickfontsize=13)
plot!(ytickfontsize=13)

display(plot!())

#savefig(figfolder*"Coulomb_(r0_$r0).png")

# Plot of the metal-screened Keldysh

ks = 0.0001:0.0001:0.1
r0 = 10
ds = 10:10:100

Wk = W.(ks,r0,Inf,0,0)
sWk(d) = sW.(ks,r0,d,0,0)


plot(ks, Wk, label="", c=:black, yaxis=:log10)
for (id,d) in enumerate(ds)
    plot!(ks, sWk(d), label="", c=rain(length(ds))[id], yaxis=:log10)
end

plot!(xlabel=L"\mathbf{|k|}\ (Å^{-1})")
plot!(ylabel=L"W\ (eV)")

plot!(xguidefontsize=13)
plot!(yguidefontsize=13)
plot!(xtickfontsize=13)
plot!(ytickfontsize=13)

display(plot!())

#savefig(figfolder*"Keldysh_(r0_$r0)")

# plot to check how many BZ we need for a given cutoff kcut

Nkpts = ( 3 + 6*15 )^2
kcut = SE_kcut

# --- fucntion for the patches of the nBZ ---
vx = (b1[1], 0)
vy = (0, b1[2])
v = [ vy, vx, .-vy, .-vx, vy ]
nBZ(n1, n2) = [ (G(n1, n2)[1] + vx, G(n1, n2)[2] + vy) for (vx, vy) in v ]

# --- calculating the area of cutt-off ---
oxk(ik, kcut) = [ ox(kcut)[i] + kplot[ik][1] for i in 1:length(ox(kcut)) ]
oyk(ik, kcut) = [ oy(kcut)[i] + kplot[ik][2] for i in 1:length(oy(kcut)) ]

# --- vertices of the 1BZ ---
vk1BZ = Int.(floor.( (1, sqrtN(Nkpts), 1+Nkpts-sqrtN(Nkpts), Nkpts )))

# different cutoff
kcuts = ( SE_kcut, 4)

# --- plotting for various values of kcut ---

kplot = kgrid(Nkpts, b1, b2)

for (ikcut, kcut) in enumerate( kcuts )

    nu = Gnmax(b1, kcut, kplot)
    
    plot()
    
    # --- plotting the nBZ ---
    for n1 in -nu:nu
        for n2 in -nu:nu
            if n1==0 && n2==0
                plot!(nBZ(n1, n2), fill=true, alpha=0.15, color=:black, linealpha=0.5, label="")
            else
                plot!(nBZ(n1, n2), fill=true, alpha=0.03, color=:black, linealpha=0.5, label="")
            end
        end
    end

    # --- plotting the area of cutt-off kpts in each corner ---
    for n1 in -nu:nu
        for n2 in -nu:nu
            for ik in vk1BZ
                plot!(oxk(ik, kcut), oyk(ik, kcut), label="", fill=true, alpha=0.01, color=:red)
            end
        end
    end

    xl = (2*nu+1)*2*b1[1] / 2
    yl = (2*nu+1)*2*b1[2] / 2
    
    plot!(aspect_ratio=:equal, size=(800, 800))
    xlims!( (-xl, xl) )
    ylims!( (-yl, +yl) )
    xlabel!("")
    ylabel!("")
    plot!(xticks=false)
    plot!(yticks=false)
    xaxis!(false)
    yaxis!(false)
    xgrid!(false)
    ygrid!(false)
    
    display( plot!() )
    
    savefig(figfolder*"kcuts_$ikcut.png")
    
end


