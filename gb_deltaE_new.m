function dE = gb_deltaE_new(fiber_labels, initial_voxel, final_voxel, neighbours, gamma_gb)
   
    if ~isscalar(initial_voxel) || ~isscalar(final_voxel)
        error('gb_deltaE_new: initial_voxel or final_voxel is not scalar.');
    end

    if initial_voxel > numel(neighbours) || final_voxel > numel(neighbours)
        error('gb_deltaE_new: neighbour index out of range.');
    end

    
    nb_initial = neighbours{initial_voxel};
    nb_final   = neighbours{final_voxel};

    
    if iscell(nb_initial), nb_initial = cell2mat(nb_initial); end
    if iscell(nb_final),   nb_final   = cell2mat(nb_final);   end

    
    valid_idx = @(v) v(v>=1 & v<=numel(fiber_labels));
    nb_initial = valid_idx(nb_initial);
    nb_final   = valid_idx(nb_final);

    
    f_init_old  = fiber_labels(initial_voxel);
    f_final_old = fiber_labels(final_voxel);

    f_init_new  = f_final_old;  
    f_final_new = f_init_old;

    
    nb_initial(nb_initial == final_voxel) = []; 
    nb_final(nb_final == initial_voxel)   = [];


    E_before_initial = sum(arrayfun(@(n) grain_gamma_bond(f_init_old, fiber_labels(n), gamma_gb), nb_initial));
    E_before_final   = sum(arrayfun(@(n) grain_gamma_bond(f_final_old, fiber_labels(n), gamma_gb), nb_final));
    E_before_mutual  = grain_gamma_bond(f_init_old, f_final_old, gamma_gb);

    E_before = E_before_initial + E_before_final + E_before_mutual;

   
    E_after_initial = sum(arrayfun(@(n) grain_gamma_bond(f_init_new, fiber_labels(n), gamma_gb), nb_initial));
    E_after_final   = sum(arrayfun(@(n) grain_gamma_bond(f_final_new, fiber_labels(n), gamma_gb), nb_final));
    E_after_mutual  = grain_gamma_bond(f_init_new, f_final_new, gamma_gb);

    E_after = E_after_initial + E_after_final + E_after_mutual;

   
    dE = E_after - E_before;
end


function gb_bond = grain_gamma_bond(q_i, q_j, gamma_GB)
  
    if q_i ~= q_j
        gb_bond = gamma_GB;  
    else
        gb_bond = 0;          
    end
end
