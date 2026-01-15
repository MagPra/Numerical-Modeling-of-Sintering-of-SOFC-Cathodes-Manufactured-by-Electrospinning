function gb_metropolis = gb_accept_move(dE, kB, T)
    if dE <= 0
        gb_metropolis = true;  
    else
        probability = exp(-dE / (kB * T));
        gb_metropolis = rand() < probability;  
    end
end