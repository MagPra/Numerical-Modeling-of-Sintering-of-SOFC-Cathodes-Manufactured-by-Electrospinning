
function surf_metropolis = surf_accept_move(dE, kB, T)
    if dE <= 0 
        surf_metropolis = true; 
    else
        probability = exp(-dE / (kB * T));

        surf_metropolis = rand() < probability;
       
    end
end