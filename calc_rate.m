function fun_rate = calc_rate(dE, nu0, kB, T)
    if dE <=  0
        fun_rate = nu0;
    else
         fun_rate = nu0 * exp(-dE / (kB * T));
    end
    
end