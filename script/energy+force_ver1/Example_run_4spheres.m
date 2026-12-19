clear all;

medium_params.epsilon=80;
medium_params.kappa=1/8.0713869025506728;

% Sphere 1 has 3 charges:
particle_par.center=[0,0,0];
particle_par.radius=15;
particle_par.dielectric_constant=2;
particle_par.charges.coordinates=[9,2,3;
                                  2,8,4;
                                  4,1,2];
particle_par.charges.charge=[-3;
                             -6;
                             2.5];
particles_params(1)=particle_par;

% Sphere 2 has 2 charges:
particle_par.center=[24,23,3];
particle_par.radius=12;
particle_par.dielectric_constant=3;
particle_par.charges.coordinates=[15,22,5;
                                  14,19,6];
particle_par.charges.charge=[4;
                             -2];
particles_params(2)=particle_par;

% Sphere 3 has 1 charge:
particle_par.center=[0,23,25];
particle_par.radius=11;
particle_par.dielectric_constant=4;
particle_par.charges.coordinates=[6,22,23];
particle_par.charges.charge=-5;
particles_params(3)=particle_par;

% Sphere 4 has 1 charges:
particle_par.center=[-22,20,8];
particle_par.radius=13;
particle_par.dielectric_constant=5;
particle_par.charges.coordinates=[-20,19,4];
particle_par.charges.charge=6;
particles_params(4)=particle_par;

% Loading auxiliary quantities
load array_cg26_cr.mat CG_Values PtrMap cg_n_max;

n_max=20;

tic;
tol_gmres=1e-12;
[particles_coefficients,total_energy,Born_energy]=multi_spheres_cg5_multiple_charges0_sc_all_symm_cr1_L(particles_params,medium_params,n_max,CG_Values,PtrMap,cg_n_max,tol_gmres);
toc;
tic;
[forces_total]=calculate_forces_via_L_0_scL_(particles_coefficients,particles_params,medium_params,n_max);
toc;

% [Xid,Yid,Zid] = sphere;
% for i=1:numel(particles_params)
%     X=Xid*particles_params(i).radius;
%     Y=Yid*particles_params(i).radius;
%     Z=Zid*particles_params(i).radius;
%     surf(X+particles_params(i).center(1),Y+particles_params(i).center(2),Z+particles_params(i).center(3));
%     hold on;
% end
% axis equal;
% xlabel('X');ylabel('Y');zlabel('Z');