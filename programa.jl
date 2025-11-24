using Plots

function orbita_eliptica_animada(; salvar_gif::Bool = true,
                                  nome_gif::String = "orbita_eliptica.gif")


    # 1. Constantes físicas
    G   = 6.67430e-11          # constante gravitacional [m³ kg⁻¹ s⁻²]
    M_sol = 1.989e30           # massa do Sol [kg]
    UA  = 1.496e11             # unidade astronômica [m]

    
    # 2. Condições iniciais
    r0 = [UA, 0.0]             # posição inicial (1 UA no eixo x)
    v0 = [0.0, 27e3]           # velocidade inicial < circular → órbita elíptica
    dt = 60.0 * 60.0           # passo de tempo = 1 h
    t_total = 2 * 365.25 * 24 * 60 * 60   # simular 2 anos
    passos = Int(t_total / dt)


    # 3. Aceleração gravitacional (Terra sentindo o Sol)
    function aceleracao(r)
        dist = sqrt(r[1]^2 + r[2]^2)
        return -G * M_sol / dist^3 .* r
    end


    # 4. Integração (Velocity Verlet)
    r = copy(r0)
    v = copy(v0)
    trajetoria = zeros(passos, 2)
    trajetoria[1, :] = r'

    for i in 2:passos
        a = aceleracao(r)
        r_novo = r .+ v .* dt .+ 0.5 .* a .* dt^2
        a_novo = aceleracao(r_novo)
        v = v .+ 0.5 .* (a .+ a_novo) .* dt
        r = r_novo
        trajetoria[i, :] = r'
    end


    # 5. Cálculo de periélio, afélio e excentricidade
    # distância Terra–Sol em cada ponto
    distancias = sqrt.(trajetoria[:,1].^2 .+ trajetoria[:,2].^2)

    # periélio = menor distância, afélio = maior distância
    r_p, idx_p = findmin(distancias)   # (valor, índice)
    r_a, idx_a = findmax(distancias)

    # semi-eixo maior (a) e excentricidade (e)
    a = (r_p + r_a) / 2
    e = (r_a - r_p) / (r_a + r_p)

    println("Periélio  ≈ $(r_p/UA) UA")
    println("Afélio    ≈ $(r_a/UA) UA")
    println("a (médio) ≈ $(a/UA) UA")
    println("Excentricidade e ≈ $e")


    # 6. Gráfico estático com periélio e afélio

    x_ua = trajetoria[:,1] ./ UA
    y_ua = trajetoria[:,2] ./ UA

    p = plot(x_ua, y_ua,
        xlabel = "x (UA)",
        ylabel = "y (UA)",
        title  = "Órbita elíptica da Terra ao redor do Sol",
        aspect_ratio = 1,
        legend = :topright)

    # Sol em um dos focos (origem)
    scatter!(p, [0.0], [0.0], color=:yellow, marker=:star5, label="Sol")

    # Periélio e afélio marcados
    scatter!(p,
        [trajetoria[idx_p,1]/UA], [trajetoria[idx_p,2]/UA],
        marker=:circle, label="Periélio")
    scatter!(p,
        [trajetoria[idx_a,1]/UA], [trajetoria[idx_a,2]/UA],
        marker=:diamond, label="Afélio")

    display(p)


    # 7. Animação da órbita
    # para não ficar pesado, pulamos alguns passos (ex: a cada 50)
    passo_anim = 50

    # limites globais dos dados (em UA)
    xmin, xmax = minimum(x_ua), maximum(x_ua)
    ymin, ymax = minimum(y_ua), maximum(y_ua)

    # margem para não "cortar" a órbita nas bordas
    mx = 0.1 * (xmax - xmin)
    my = 0.1 * (ymax - ymin)

    xlims_plot = (xmin - mx, xmax + mx)
    ylims_plot = (ymin - my, ymax + my)

    anim = @animate for i in 1:passo_anim:passos
        plot(x_ua[1:i], y_ua[1:i],
            xlabel = "x (UA)",
            ylabel = "y (UA)",
            title  = "Órbita elíptica (Terra–Sol)",
            legend = false,
            xlims = xlims_plot,   # limites fixos em x
            ylims = ylims_plot)   # limites fixos em y

        # Sol
        scatter!([0.0], [0.0], marker=:star5, color=:yellow)

        # Terra na posição atual
        scatter!([x_ua[i]], [y_ua[i]], marker=:circle, color=:green)
    end

    if salvar_gif
        gif(anim, nome_gif, fps = 30)
        println("GIF salvo como: $nome_gif")
    else
        display(anim)
    end

end
orbita_eliptica_animada()
