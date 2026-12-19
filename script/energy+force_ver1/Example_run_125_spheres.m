clear all;
medium_params.epsilon=80;
medium_params.kappa=1/8.0713869025506728;

% particle_par.radius=0.45;

% load array_cg10.mat array_clebschgordan cg_n_max;

% % load array_cg15.mat array_clebschgordan cg_n_max;
% % n_max=15;
% % load array_cg20.mat array_clebschgordan cg_n_max;
% % n_max=20;
% % load array_cg26.mat array_clebschgordan cg_n_max;
% % n_max=25;
 
load array_cg15_cr.mat CG_Values PtrMap cg_n_max;

tol_gmres=1e-8; %tolerance for the gmres iterative solver (to determine potential expansion coefficients "particles_coefficients", see below)

Counter=1;
R_array=1;%:0.1:3;%1:0.125:3;%1:0.125:4;
% tic;
% total_energy__as_cr1=zeros([100,1]);
for n_max=[13]
for R=R_array
    clear particle_par particles_params;
    particle_count=1;
    for i=(0):4
        for j=(0):4
            for k=(0):4
                particle_par.center=[i,j,k]*R;
                particle_par.dielectric_constant=i+1;
                particle_par.charges.charge=(i+j+k-6);%((-1)^(i+j+k))*(i+j+k+1);
                particle_par.charges.coordinates=particle_par.center;
                particle_par.radius=0.45/(j+1);
                particles_params(particle_count)=particle_par;
                particle_count=particle_count+1;
            end
        end
    end

    tic
    % for j=1:10
    [particles_coefficients,total_energy,Born_energy]=multi_spheres_cg5_multiple_charges0_sc_all_symm_cr1_L(particles_params,medium_params,n_max,CG_Values,PtrMap,cg_n_max,tol_gmres);
    % end
    toc 
    tic
    [forces_total]=calculate_forces_via_L_0_scL_(particles_coefficients,particles_params,medium_params,n_max);
    toc
    
    Counter=Counter+1;

end
end


