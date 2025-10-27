using Plots

function orbita_eliptica()
    # Constantes
    G = 6.67430e-11
    M_sol = 1.989e30
    UA = 1.496e11

    # Condições iniciais
    r0 = [UA, 0.0]        # posição inicial
    v0 = [0.0, 27e3]      # velocidade inicial reduzida → elipse
    dt = 60.0 * 60.0      # passo de 1 hora
    t_total = 2 * 365.25 * 24 * 60 * 60  # 2 anos
    passos = Int(t_total / dt)

    # Função da aceleração
    function aceleracao(r)
        dist = sqrt(r[1]^2 + r[2]^2)
        return -G * M_sol / dist^3 .* r
    end

    # Inicialização
    r = copy(r0)
    v = copy(v0)
    trajetoria = zeros(passos, 2)
    trajetoria[1, :] = r'

    # Integração (método de Verlet)
    for i in 2:passos
        a = aceleracao(r)
        r_novo = r .+ v .* dt .+ 0.5 .* a .* dt^2
        a_novo = aceleracao(r_novo)
        v = v .+ 0.5 .* (a .+ a_novo) .* dt
        r = r_novo
        trajetoria[i, :] = r'
    end

    # Plot
    plot(trajetoria[:,1] ./ UA, trajetoria[:,2] ./ UA,
        xlabel="x (UA)", ylabel="y (UA)",
        title="Órbita Elíptica da Terra ao redor do Sol",
        aspect_ratio=1, legend=false)
    scatter!([0], [0], color=:yellow, marker=:star5, label="Sol")
end

orbita_eliptica()
