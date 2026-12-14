# The known mechanisms of the simulated cases, each with the constants it took when fitted
# to the real PGD data. make_data.jl simulates rates from them.
truths = Dict(
    "A" => (params = (K_ECO2NADPHRu5P_to_ENADPHRu5P_CO2 = 0.009789866096311002, k_ECO2NADPHRu5P_to_ENADP_PGA = 0.002076837017632467, k_ENADPHRu5P_to_ENADPH_Ru5P = 1.0667561006474586, k_ENADPH_to_E_NADPH = 73.36895132498364, k_ENADP_PGA_to_ECO2NADPHRu5P = 28601.628633976994, k_ENADP_to_E_NADP = 1.657307952606594, k_E_NADPH_to_ENADPH = 1.132314605230452e7, k_E_NADP_to_ENADP = 204465.33408873033),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        E + NADP <--> ENADP
        E + NADPH <--> ENADPH
        ENADP + PGA <--> ECO2NADPHRu5P
        ENADPH + Ru5P <--> ENADPHRu5P
        ENADPHRu5P + CO2 ⇌ ECO2NADPHRu5P
    end
end
"""),
    "B" => (params = (K_ECO2NADPHRu5P_to_ENADPHRu5P_CO2 = 0.007916479651365283, k_A_ENADPH_to_E_NADPH = 0.0036480569421720567, k_A_ENADP_to_E_NADP = 0.00012213261601417492, k_A_E_NADPH_to_ENADPH = 1366.236311716336, k_A_E_NADP_to_ENADP = 44.99587175809451, k_ECO2NADPHRu5P_to_ENADP_PGA = 0.0034498036159570783, k_ENADPHRu5P_to_ENADPH_Ru5P = 1.0772776002444102, k_ENADP_PGA_to_ECO2NADPHRu5P = 26841.77829564585, k_I_ENADPH_to_E_NADPH = 52.87925249753028, k_I_ENADP_to_E_NADP = 1.4432070718156254, k_I_E_NADP_to_ENADP = 173596.44912108313, L = 63.41711036595171),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    oligomeric_state: 2
    steps: begin
        E + NADP <--> ENADP :: NonequalAI
        E + NADPH <--> ENADPH :: NonequalAI
        ENADP + PGA <--> ECO2NADPHRu5P :: EqualAI
        ENADPH + Ru5P <--> ENADPHRu5P :: EqualAI
        ENADPHRu5P + CO2 ⇌ ECO2NADPHRu5P :: EqualAI
    end
end
"""),
    "C" => (params = (K_ECO2NADPHRu5P_to_ENADPHRu5P_CO2 = 0.015043388289414933, K_ENADPHPGA_to_ENADPH_PGA = 6.742984850010359e-5, K_ENADPH_to_E_NADPH = 4.4144905016792044e-7, K_ENADPPGA_to_ENADP_PGA = 264.8972648303259, K_ENADP_to_E_NADP = 4.927521239736207e-7, K_EPGA_to_E_PGA = 2.7390571165079776e-6, k_ENADPPGA_to_ECO2NADPHRu5P = 6.123788005178297e6, k_ENADPRu5P_to_ENADP_Ru5P = 1.0659617750296773, k_ENADP_Ru5P_to_ENADPRu5P = 4004.5492219480175),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        E + NADP ⇌ ENADP
        E + NADPH ⇌ ENADPH
        E + PGA ⇌ EPGA
        ENADP + PGA ⇌ ENADPPGA
        (ENADP + Ru5P <--> ENADPRu5P, ENADPH + Ru5P <--> ENADPHRu5P)
        ENADPH + PGA ⇌ ENADPHPGA
        (ENADPHRu5P + CO2 ⇌ ECO2NADPHRu5P, EPGA + CO2 ⇌ ECO2PGA)
        ENADPPGA <--> ECO2NADPHRu5P
        EPGA + NADPH ⇌ ENADPHPGA
        EPGA + NADP ⇌ ENADPPGA
    end
end
"""),
    "D" => (params = (k_ECO2PGA_res_plusNADP_minusCO2_to_ECO2_res_plusNADP_minusCO2_PGA = 0.31297275979022376, k_ECO2PGA_res_plusNADP_minusCO2_to_ENADPHRu5P_CO2 = 9.805436746181586, k_ECO2_res_plusNADP_minusCO2_PGA_to_ECO2PGA_res_plusNADP_minusCO2 = 25628.673906505202, k_ECO2_res_plusNADP_minusCO2_to_E_NADP = 0.04857835364940472, k_ENADPHRu5P_CO2_to_ECO2PGA_res_plusNADP_minusCO2 = 943.85309762693, k_ENADPHRu5P_to_ENADPH_Ru5P = 1.2494176891591315, k_ENADPH_to_E_NADPH = 16.29647909645856, k_E_NADPH_to_ENADPH = 1.9057011969844908e6, k_E_NADP_to_ECO2_res_plusNADP_minusCO2 = 126056.95334844498),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        E + NADP <--> ECO2_res_plusNADP_minusCO2
        E + NADPH <--> ENADPH
        (ECO2_res_plusNADP_minusCO2 + PGA <--> ECO2PGA_res_plusNADP_minusCO2, E_res_plusNADP_minusCO2 + PGA <--> ENADPHRu5P)
        ENADPH + Ru5P <--> ENADPHRu5P
        (ENADPHRu5P + CO2 <--> ECO2PGA_res_plusNADP_minusCO2, E_res_plusNADP_minusCO2 + CO2 <--> ECO2_res_plusNADP_minusCO2)
    end
end
"""),
)
# Cases T01, T02, …: the known mechanisms of the recovery benchmark (draw_truths.jl).
isfile(joinpath(@__DIR__, "truths_drawn.jl")) && include(joinpath(@__DIR__, "truths_drawn.jl"))
