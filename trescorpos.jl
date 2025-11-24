using LinearAlgebra
using Plots

# Simulação do sistema Sol–Terra–Lua em 2D usando o método Velocity-Verlet.
# Aqui eu modelo os três corpos interagindo gravitacionalmente e acompanho
# as trajetórias ao longo do tempo.

function sol_terra_lua(; anos=1.0, dt_horas=0.5, animar=true, nome_gif="sol_terra_lua.gif")

    # Constantes físicas básicas
    G   = 6.67430e-11
    UA  = 1.496e11
    dia = 86400.0
    ano = 365.25 * dia

    # Massas aproximadas dos corpos
    Msol   = 1.989e30
    Mterra = 5.972e24
    Mlua   = 7.348e22

    # Posições iniciais (2D)
    r_sol   = [0.0, 0.0] .* UA
    r_terra = [1.0, 0.0] .* UA
    r_lua   = r_terra .+ [384_400e3, 0.0]

    # Velocidades iniciais
    v_terra = [0.0, sqrt(G * Msol / norm(r_terra - r_sol))]
    v_lua   = v_terra .+ [0.0, 1022.0]
    v_sol   = -(Mterra .* v_terra + Mlua .* v_lua) ./ Msol

    # Montagem das matrizes posição/velocidade (cada linha é um corpo)
    r0 = [r_sol'; r_terra'; r_lua']
    v0 = [v_sol'; v_terra'; v_lua']
    m  = [Msol, Mterra, Mlua]
    N  = 3

    # Parâmetros numéricos
    dt     = dt_horas * 3600.0
    passos = Int(floor(anos * ano / dt))

    # Matrizes para armazenar as trajetórias em UA
    trajx = [zeros(passos) for _ in 1:N]
    trajy = [zeros(passos) for _ in 1:N]

    # Estado inicial
    r = copy(r0)
    v = copy(v0)

    # Função da aceleração gravitacional
    function acc(r::Matrix{Float64})
        a = zeros(size(r))
        for i in 1:N
            for j in 1:N
                if i != j
                    rij = r[j,:] .- r[i,:]
                    dist3 = (rij[1]^2 + rij[2]^2)^(3/2)
                    a[i,:] .+= G * m[j] .* rij ./ dist3
                end
            end
        end
        return a
    end

    # Registrar o estado inicial
    for k in 1:N
        trajx[k][1] = r[k,1] / UA
        trajy[k][1] = r[k,2] / UA
    end

    # Integração com Velocity-Verlet
    a = acc(r)
    for t in 2:passos
        r .= r .+ v .* dt .+ 0.5 .* a .* dt^2
        a_novo = acc(r)
        v .= v .+ 0.5 .* (a .+ a_novo) .* dt
        a = a_novo

        for k in 1:N
            trajx[k][t] = r[k,1] / UA
            trajy[k][t] = r[k,2] / UA
        end
    end

    labels = ["Sol", "Terra", "Lua"]

    # Gráfico heliocêntrico do sistema completo
    p = plot(
        xlabel="x (UA)", ylabel="y (UA)",
        
        title="Sistema Sol–Terra–Lua",
        legend=:topright
    )

    # Trajetórias completas
    for k in 1:N
        plot!(p, trajx[k], trajy[k], label=labels[k])
        scatter!(p, [trajx[k][end]], [trajy[k][end]], label="", markersize=(k==1 ? 7 : 4))
    end

    display(p)

    # Geração da animação
    if animar
        xmin = minimum(vcat([minimum(tx) for tx in trajx]...))
        xmax = maximum(vcat([maximum(tx) for tx in trajx]...))
        ymin = minimum(vcat([minimum(ty) for ty in trajy]...))
        ymax = maximum(vcat([maximum(ty) for ty in trajy]...))
        margem = 0.15 * max(xmax - xmin, ymax - ymin)

        xlims = (xmin - margem, xmax + margem)
        ylims = (ymin - margem, ymax + margem)

        passo_anim = max(1, Int(clamp(round(passos / 600), 1, 200)))

        anim = @animate for t in 1:passo_anim:passos
            plot(
                xlabel="x (UA)", ylabel="y (UA)",
                aspect_ratio=1, legend=false,
                title="Sistema Sol–Terra–Lua",
                xlims=xlims, ylims=ylims
            )
            for k in 1:N
                plot!(trajx[k][1:t], trajy[k][1:t])
                scatter!([trajx[k][t]], [trajy[k][t]], markersize=(k==1 ? 7 : 4))
            end
        end

        gif(anim, nome_gif, fps=30)
        println("GIF salvo como: $nome_gif")
    end
end

# Executo a simulação
sol_terra_lua()
