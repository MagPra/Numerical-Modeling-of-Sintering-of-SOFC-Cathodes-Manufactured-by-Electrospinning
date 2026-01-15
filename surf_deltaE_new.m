function dE = surf_deltaE_new(initial_index, final_index, grid3D, neighbours, gamma_PM, gamma_MM)
    
    s_initial_old = 1;  
    s_final_old   = 0;  
    
    s_initial_new = 0;
    s_final_new   = 1;

    
    nb_initial = neighbours{initial_index};
    nb_final   = neighbours{final_index};

    
    nb_initial(nb_initial == final_index) = [];
    nb_final(nb_final == initial_index)   = [];

   

E_initial_before = 0;  

for n = 1:length(nb_initial)
    E_initial_before = E_initial_before + gamma_bond(s_initial_old, grid3D(nb_initial(n)), gamma_PM, gamma_MM);
end

E_initial_before = E_initial_before + gamma_bond(s_initial_old, s_final_old, gamma_PM, gamma_MM);

E_final_before = 0; 

for n = 1:length(nb_final)
    E_final_before = E_final_before + gamma_bond(s_final_old, grid3D(nb_final(n)), gamma_PM, gamma_MM);
end

E_final_before = E_final_before + gamma_bond(s_initial_old, s_final_old, gamma_PM, gamma_MM);




E_initial_after = 0; 

for n = 1:length(nb_initial)
    E_initial_after = E_initial_after + gamma_bond(s_initial_new, grid3D(nb_initial(n)), gamma_PM, gamma_MM);
end

E_initial_after = E_initial_after + gamma_bond(s_initial_new, s_final_new, gamma_PM, gamma_MM);


E_final_after = 0;  


for n = 1:length(nb_final)
    E_final_after = E_final_after + gamma_bond(s_final_new, grid3D(nb_final(n)), gamma_PM, gamma_MM);
end


E_final_after = E_final_after + gamma_bond(s_initial_new, s_final_new, gamma_PM, gamma_MM);



E_before = E_initial_before + E_final_before;  
E_after  = E_initial_after + E_final_after;   


dE = E_after - E_before;  


end


function bond = gamma_bond(s_i, s_j, gamma_PM, gamma_MM)
    if s_i == 0 && s_j == 0
        bond = 0;              
    elseif xor(s_i, s_j)
        bond = gamma_PM;       
    else
        bond = gamma_MM;       
    end
end


