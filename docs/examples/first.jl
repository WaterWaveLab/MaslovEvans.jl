# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using MaslovEvans

sys = poschl_teller_system(3; c = 2.0)
for λ in (-6.0, -2.0, 1.5, 3.5)
    res = maslov_index(sys, λ; L = 12.0, steps = 400)
    exact_D = real(poschl_teller_evans_exact(λ; m = 3, c = 2.0))
    println(
        "λ = ", lpad(λ, 4),
        "  I_hom = ", Int(res.maslov_index),
        "  D = ", round(res.evans_value; digits = 6),
        "  exact = ", round(exact_D; digits = 6),
        "  parity_ok = ", res.parity_ok,
    )
end
