# The known mechanisms of the recovery benchmark, written by draw_truths.jl.
merge!(truths, Dict(
    "T01" => (params = (K_ECO2NADPHRu5P_to_ECO2Ru5P_NADPH = 3.996403074873765e-6, K_EPGA_to_E_PGA = 0.00012392377910729933, K_ERu5P_to_E_Ru5P = 0.0003164219941475546, k_ECO2_to_E_CO2 = 1.0037481454251809, k_EPGA_NADP_to_ECO2NADPHRu5P = 309281.88296895917, k_E_CO2_to_ECO2 = 0.055571123681576344),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        (E + CO2 <--> ECO2, ERu5P + CO2 <--> ECO2Ru5P)
        E + PGA ⇌ EPGA
        (E + Ru5P ⇌ ERu5P, ECO2 + Ru5P ⇌ ECO2Ru5P)
        (ECO2Ru5P + NADPH ⇌ ECO2NADPHRu5P, EPGA + NADPH ⇌ ENADPHPGA)
        EPGA + NADP <--> ECO2NADPHRu5P
    end
end
"""),
    "T02" => (params = (K_ECO2NADPHRu5P_to_ECO2NADPH_Ru5P = 0.00022138192400803712, K_ECO2NADPH_to_ENADPH_CO2 = 0.0026029797293777406, K_ENADPH_to_E_NADPH = 2.859139875839752e-6, K_ENADP_to_E_NADP = 2.4803485879154935e-6, K_EPGA_to_E_PGA = 3.577100749745327e-5, k_ENADPPGA_to_ECO2NADPHRu5P = 1.0473050136696505),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        (E + NADP ⇌ ENADP, EPGA + NADP ⇌ ENADPPGA)
        (E + NADPH ⇌ ENADPH, ECO2PGA + NADPH ⇌ ECO2NADPHPGA, EPGA + NADPH ⇌ ENADPHPGA)
        (E + PGA ⇌ EPGA, ECO2NADPH + PGA ⇌ ECO2NADPHPGA, ENADP + PGA ⇌ ENADPPGA, ENADPH + PGA ⇌ ENADPHPGA)
        (ECO2NADPH + Ru5P ⇌ ECO2NADPHRu5P, ENADP + Ru5P ⇌ ENADPRu5P, ENADPH + Ru5P ⇌ ENADPHRu5P)
        (ENADPH + CO2 ⇌ ECO2NADPH, ENADPHPGA + CO2 ⇌ ECO2NADPHPGA, ENADPHRu5P + CO2 ⇌ ECO2NADPHRu5P, EPGA + CO2 ⇌ ECO2PGA)
        ENADPPGA <--> ECO2NADPHRu5P
    end
end
"""),
    "T03" => (params = (K_ENADPH_to_E_NADPH = 2.2768234339615427e-5, K_ERu5P_to_E_Ru5P = 0.00023341749661327124, k_ECO2_to_E_CO2 = 1.0793138655506667, k_EPGA_NADP_to_ECO2NADPHRu5P = 82471.83600032119, k_EPGA_to_E_PGA = 0.03588244123992869, k_E_CO2_to_ECO2 = 1.5832905594843483, k_E_PGA_to_EPGA = 20380.40813186703),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        (E + CO2 <--> ECO2, ENADPH + CO2 <--> ECO2NADPH, ENADPHRu5P + CO2 <--> ECO2NADPHRu5P, ERu5P + CO2 <--> ECO2Ru5P)
        (E + NADPH ⇌ ENADPH, ECO2 + NADPH ⇌ ECO2NADPH, ECO2Ru5P + NADPH ⇌ ECO2NADPHRu5P, ERu5P + NADPH ⇌ ENADPHRu5P)
        E + PGA <--> EPGA
        (E + Ru5P ⇌ ERu5P, ECO2 + Ru5P ⇌ ECO2Ru5P, ECO2NADPH + Ru5P ⇌ ECO2NADPHRu5P, ENADPH + Ru5P ⇌ ENADPHRu5P)
        (EPGA + NADP <--> ECO2NADPHRu5P, ERu5P + NADP <--> ENADPRu5P)
    end
end
"""),
    "T04" => (params = (K_ECO2NADPHRu5P_to_ECO2NADPH_Ru5P = 0.00023791625670795916, K_ENADPH_to_E_NADPH = 7.843013127085469e-6, k_ECO2_PGA_to_ECO2PGA = 26096.643273185902, k_ECO2_to_E_CO2 = 1.2238560402529912, k_ENADP_to_E_NADP = 0.05927385290375218, k_E_CO2_to_ECO2 = 2.4827313872640207, k_E_NADP_to_ENADP = 135344.74455711723),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        (E + CO2 <--> ECO2, ENADPH + CO2 <--> ECO2NADPH)
        E + NADP <--> ENADP
        (E + NADPH ⇌ ENADPH, ECO2 + NADPH ⇌ ECO2NADPH)
        (ECO2 + PGA <--> ECO2PGA, ENADP + PGA <--> ECO2NADPHRu5P)
        (ECO2NADPH + Ru5P ⇌ ECO2NADPHRu5P, ENADP + Ru5P ⇌ ENADPRu5P)
    end
end
"""),
    "T05" => (params = (K_ENADPH_to_E_NADPH = 7.157646230114207e-7, K_ENADP_to_E_NADP = 3.5878526016743153e-7, k_ECO2NADPHPGA_to_ECO2NADPH_PGA = 0.9786246521093819, k_ECO2NADPHRu5P_to_ECO2NADPH_Ru5P = 1.4967331440574474, k_ECO2NADPH_PGA_to_ECO2NADPHPGA = 35113.94509778495, k_ECO2NADPH_Ru5P_to_ECO2NADPHRu5P = 4118.015567760844, k_ECO2NADPH_to_ENADPH_CO2 = 4.168930523655827),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        E + NADP ⇌ ENADP
        E + NADPH ⇌ ENADPH
        (ECO2NADPH + PGA <--> ECO2NADPHPGA, ENADP + PGA <--> ECO2NADPHRu5P, ENADPH + PGA <--> ENADPHPGA)
        (ECO2NADPH + Ru5P <--> ECO2NADPHRu5P, ENADP + Ru5P <--> ENADPRu5P, ENADPH + Ru5P <--> ENADPHRu5P)
        (ENADPH + CO2 <--> ECO2NADPH, ENADPHPGA + CO2 <--> ECO2NADPHPGA, ENADPHRu5P + CO2 <--> ECO2NADPHRu5P)
    end
end
"""),
    "T06" => (params = (K_ECO2NADPH_to_E_res_plusNADP_minusRu5P_PGA = 0.033058466209587724, K_ERu5P_res_plusNADP_minusRu5P_to_E_res_plusNADP_minusRu5P_Ru5P = 0.00035632184985945955, k_ECO2NADPH_to_ENADPH_CO2 = 965.9212826312421, k_ENADPH_to_E_NADPH = 1.071389758933816, k_ERu5P_res_plusNADP_minusRu5P_to_E_NADP = 3.851800117665063, k_E_NADPH_to_ENADPH = 2.155097505498404e6, k_E_NADP_to_ERu5P_res_plusNADP_minusRu5P = 3.1527169504172355e6),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        (E + NADPH <--> ENADPH, ECO2NADPH + NADPH <--> ENADPHPGA_res_plusNADP_minusRu5P)
        E + NADP <--> ERu5P_res_plusNADP_minusRu5P
        ENADPH + CO2 <--> ECO2NADPH
        (ENADPH + PGA ⇌ ENADPHPGA, E_res_plusNADP_minusRu5P + PGA ⇌ ECO2NADPH)
        E_res_plusNADP_minusRu5P + Ru5P ⇌ ERu5P_res_plusNADP_minusRu5P
    end
end
"""),
    "T07" => (params = (K_EPGA_to_E_PGA = 0.0002997921710228051, k_ECO2NADPHRu5P_to_ECO2NADPH_Ru5P = 7.440296069487874, k_ECO2NADPH_Ru5P_to_ECO2NADPHRu5P = 2612.0597160905436, k_ECO2NADPH_to_ENADPH_CO2 = 2.816178108880097, k_ENADPH_to_E_NADPH = 2.19721098605434, k_ENADP_to_E_NADP = 0.05968230316207785, k_E_NADPH_to_ENADPH = 973463.9167410178, k_E_NADP_to_ENADP = 201526.89172316637),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        (E + NADP <--> ENADP, EPGA + NADP <--> ECO2NADPHRu5P)
        E + NADPH <--> ENADPH
        (E + PGA ⇌ EPGA, ENADP + PGA ⇌ ECO2NADPHRu5P)
        ECO2NADPH + Ru5P <--> ECO2NADPHRu5P
        ENADPH + CO2 <--> ECO2NADPH
    end
end
"""),
    "T08" => (params = (K_ENADPHRu5P_to_E_res_plusPGA_minusCO2_NADP = 0.0008183546425719246, k_ECO2_res_plusPGA_minusCO2_to_E_PGA = 0.03766080200711936, k_ECO2_res_plusPGA_minusCO2_to_E_res_plusPGA_minusCO2_CO2 = 1.7035870634414048, k_ENADPH_to_E_NADPH = 65.48800235923463, k_ERu5P_to_E_Ru5P = 4.480912564324716, k_E_NADPH_to_ENADPH = 503718.3245610197, k_E_PGA_to_ECO2_res_plusPGA_minusCO2 = 21600.235820005033, k_E_Ru5P_to_ERu5P = 16275.60368712564),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        E + PGA <--> ECO2_res_plusPGA_minusCO2
        (E + NADPH <--> ENADPH, ERu5P + NADPH <--> ENADPHRu5P)
        (E + Ru5P <--> ERu5P, ENADPH + Ru5P <--> ENADPHRu5P, ENADPHRu5P + Ru5P <--> ENADPRu5P_res_plusPGA_minusCO2)
        (ERu5P + NADP ⇌ ENADPRu5P, E_res_plusPGA_minusCO2 + NADP ⇌ ENADPHRu5P)
        E_res_plusPGA_minusCO2 + CO2 <--> ECO2_res_plusPGA_minusCO2
    end
end
"""),
    "T09" => (params = (K_ECO2NADPHRu5P_to_ENADPHRu5P_CO2 = 0.013895363292273557, k_ECO2NADPHRu5P_to_EPGA_NADP = 0.005024275161626734, k_ENADPHRu5P_to_ERu5P_NADPH = 1.0759814403452437, k_EPGA_NADP_to_ECO2NADPHRu5P = 97251.6610001572, k_EPGA_to_E_PGA = 0.2374075971212237, k_ERu5P_to_E_Ru5P = 850.5097336302257, k_E_PGA_to_EPGA = 21181.589930253027, k_E_Ru5P_to_ERu5P = 3.139184862727953e6),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        E + PGA <--> EPGA
        E + Ru5P <--> ERu5P
        (ENADPHRu5P + CO2 ⇌ ECO2NADPHRu5P, EPGA + CO2 ⇌ ECO2PGA)
        EPGA + NADP <--> ECO2NADPHRu5P
        ERu5P + NADPH <--> ENADPHRu5P
    end
end
"""),
    "T10" => (params = (K_EPGA_to_E_PGA = 0.0009410421924827307, k_ECO2NADPHRu5P_to_ECO2Ru5P_NADPH = 23.56934253902617, k_ECO2Ru5P_to_ECO2_Ru5P = 358.84113987356966, k_ECO2_Ru5P_to_ECO2Ru5P = 2.2733074198682215e6, k_ECO2_to_E_CO2 = 1.1009551461344076, k_ENADP_to_E_NADP = 0.050565064236069004, k_E_CO2_to_ECO2 = 2.4644123965122526, k_E_NADP_to_ENADP = 128892.31076999607),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        (E + CO2 <--> ECO2, ENADP + CO2 <--> ECO2NADP)
        (E + NADP <--> ENADP, ECO2 + NADP <--> ECO2NADP, EPGA + NADP <--> ECO2NADPHRu5P)
        (E + PGA ⇌ EPGA, ENADP + PGA ⇌ ECO2NADPHRu5P)
        ECO2 + Ru5P <--> ECO2Ru5P
        (ECO2Ru5P + NADPH <--> ECO2NADPHRu5P, EPGA + NADPH <--> ENADPHPGA)
    end
end
"""),
    "T11" => (params = (K_ECO2NADP_to_ECO2_NADP = 4.3144050746207563e-7, K_ECO2_to_E_CO2 = 0.036875506175216684, K_ERu5P_res_plusPGA_minusRu5P_to_E_PGA = 0.00018520021757937973, k_ECO2NADPH_to_E_res_plusPGA_minusRu5P_NADP = 0.050895161643874275, k_ENADPH_to_E_NADPH = 1.009686197528016, k_ERu5P_res_plusPGA_minusRu5P_to_E_res_plusPGA_minusRu5P_Ru5P = 331.3410231890905, k_E_NADPH_to_ENADPH = 2.3736454815166756e6, k_E_res_plusPGA_minusRu5P_NADP_to_ECO2NADPH = 170167.58668960622),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        (E + CO2 ⇌ ECO2, ECO2NADPH + CO2 ⇌ ECO2NADP_res_plusPGA_minusRu5P, ENADPH + CO2 ⇌ ECO2NADPH)
        (E + NADPH <--> ENADPH, ECO2 + NADPH <--> ECO2NADPH, ERu5P_res_plusPGA_minusRu5P + NADPH <--> ENADPHPGA)
        (E + PGA ⇌ ERu5P_res_plusPGA_minusRu5P, ENADPH + PGA ⇌ ENADPHPGA)
        ECO2 + NADP ⇌ ECO2NADP
        E_res_plusPGA_minusRu5P + NADP <--> ECO2NADPH
        E_res_plusPGA_minusRu5P + Ru5P <--> ERu5P_res_plusPGA_minusRu5P
    end
end
"""),
    "T12" => (params = (K_ECO2PGA_res_plusNADP_minusCO2_to_ECO2_res_plusNADP_minusCO2_PGA = 5.2107435711748305e-5, K_ERu5P_to_E_Ru5P = 0.0003137687114395465, k_ECO2PGA_res_plusNADP_minusCO2_to_ENADPHRu5P_CO2 = 2.96303567434813, k_ECO2_res_plusNADP_minusCO2_to_E_NADP = 0.4316815563841427, k_ECO2_res_plusNADP_minusCO2_to_E_res_plusNADP_minusCO2_CO2 = 0.0009230915742014466, k_ENADPHPGA_res_plusNADP_minusCO2_to_ENADPHRu5P_NADPH = 1.6877198951497316, k_ENADPHRu5P_CO2_to_ECO2PGA_res_plusNADP_minusCO2 = 349.9862221938077, k_E_NADP_to_ECO2_res_plusNADP_minusCO2 = 107109.45758736134),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        E + NADP <--> ECO2_res_plusNADP_minusCO2
        E + Ru5P ⇌ ERu5P
        (ECO2_res_plusNADP_minusCO2 + PGA ⇌ ECO2PGA_res_plusNADP_minusCO2, E_res_plusNADP_minusCO2 + PGA ⇌ ENADPHRu5P)
        ENADPHRu5P + CO2 <--> ECO2PGA_res_plusNADP_minusCO2
        (ENADPHRu5P + NADPH <--> ENADPHPGA_res_plusNADP_minusCO2, ERu5P + NADPH <--> ENADPHRu5P)
        E_res_plusNADP_minusCO2 + CO2 <--> ECO2_res_plusNADP_minusCO2
    end
end
"""),
    "T13" => (params = (K_ENADPHRu5P_to_ENADPH_Ru5P = 0.0021100593478967904, K_ENADPH_to_E_NADPH = 5.786177430607174e-7, K_EPGA_to_E_PGA = 4.359550718464962e-5, K_ERu5P_to_E_Ru5P = 0.0003277491071240172, k_ECO2NADP_to_ENADP_CO2 = 1.0591592310091416, k_ENADP_to_E_NADP = 0.15107762041877756, k_E_NADP_to_ENADP = 261202.50586700998),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    steps: begin
        (E + NADP <--> ENADP, EPGA + NADP <--> ECO2NADPHRu5P, ERu5P + NADP <--> ENADPRu5P)
        E + NADPH ⇌ ENADPH
        (E + PGA ⇌ EPGA, ENADP + PGA ⇌ ECO2NADPHRu5P)
        (E + Ru5P ⇌ ERu5P, ENADP + Ru5P ⇌ ENADPRu5P)
        (ENADP + CO2 <--> ECO2NADP, ENADPHRu5P + CO2 <--> ECO2NADPHRu5P)
        ENADPH + Ru5P ⇌ ENADPHRu5P
        ERu5P + NADPH ⇌ ENADPHRu5P
    end
end
"""),
    "T14" => (params = (K_A_ENADPH_to_E_NADPH = 2.1354917739048543e-7, K_A_ERu5P_to_E_Ru5P = 2.9644460250918387e-5, K_ECO2_to_E_CO2 = 0.011205248025715415, K_ENADPPGA_to_EPGA_NADP = 2.470937940466572e-6, K_EPGA_to_E_PGA = 6.963182011499033e-5, k_A_ENADPPGA_to_ECO2NADPHRu5P = 6.259874792961993, L = 9.270447622887684),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    oligomeric_state: 2
    steps: begin
        (E + CO2 ⇌ ECO2, ENADPH + CO2 ⇌ ECO2NADPH, ENADPHPGA + CO2 ⇌ ECO2NADPHPGA, ENADPHRu5P + CO2 ⇌ ECO2NADPHRu5P, EPGA + CO2 ⇌ ECO2PGA, ERu5P + CO2 ⇌ ECO2Ru5P) :: EqualAI
        (E + NADPH ⇌ ENADPH, ECO2 + NADPH ⇌ ECO2NADPH, ECO2PGA + NADPH ⇌ ECO2NADPHPGA, ECO2Ru5P + NADPH ⇌ ECO2NADPHRu5P, EPGA + NADPH ⇌ ENADPHPGA, ERu5P + NADPH ⇌ ENADPHRu5P) :: OnlyA
        (E + PGA ⇌ EPGA, ECO2 + PGA ⇌ ECO2PGA, ECO2NADPH + PGA ⇌ ECO2NADPHPGA, ENADPH + PGA ⇌ ENADPHPGA) :: EqualAI
        (E + Ru5P ⇌ ERu5P, ECO2 + Ru5P ⇌ ECO2Ru5P, ECO2NADPH + Ru5P ⇌ ECO2NADPHRu5P, ENADPH + Ru5P ⇌ ENADPHRu5P) :: OnlyA
        ENADPPGA <--> ECO2NADPHRu5P :: OnlyA
        (EPGA + NADP ⇌ ENADPPGA, ERu5P + NADP ⇌ ENADPRu5P) :: EqualAI
    end
end
"""),
    "T15" => (params = (K_A_ENADPH_to_E_NADPH = 1.8989300404299664e-7, K_A_EPGA_to_E_PGA = 6.945796001830276e-6, K_A_ERu5P_to_E_Ru5P = 2.0399997985947702e-5, K_ECO2_to_E_CO2 = 0.018689811632575517, K_ENADP_to_E_NADP = 5.067532922590724e-6, k_ENADPPGA_to_ECO2NADPHRu5P = 1.0146681595323481, L = 11.641187462335866),
        mechanism = """
@enzyme_mechanism begin
    substrates: NADP, PGA
    products: CO2, NADPH, Ru5P
    oligomeric_state: 2
    steps: begin
        (E + CO2 ⇌ ECO2, ENADPH + CO2 ⇌ ECO2NADPH, ENADPHRu5P + CO2 ⇌ ECO2NADPHRu5P, ERu5P + CO2 ⇌ ECO2Ru5P) :: EqualAI
        (E + NADP ⇌ ENADP, EPGA + NADP ⇌ ENADPPGA) :: EqualAI
        (E + NADPH ⇌ ENADPH, ECO2 + NADPH ⇌ ECO2NADPH, ECO2Ru5P + NADPH ⇌ ECO2NADPHRu5P, ERu5P + NADPH ⇌ ENADPHRu5P) :: OnlyA
        (E + PGA ⇌ EPGA, ENADP + PGA ⇌ ENADPPGA) :: OnlyA
        (E + Ru5P ⇌ ERu5P, ECO2 + Ru5P ⇌ ECO2Ru5P, ECO2NADPH + Ru5P ⇌ ECO2NADPHRu5P, ENADPH + Ru5P ⇌ ENADPHRu5P) :: OnlyA
        ENADPPGA <--> ECO2NADPHRu5P :: EqualAI
    end
end
"""),
))
