function [forces_total,forces_normal,forces_osmotic]=calculate_forces_via_L_0_scL_(particles_coefficients,particles_params,medium_params,n_max,t_eps0_inv)
%%% Uses coefficients $L_{n m,i}$ not divided by $\Tilde a_i^n$
if n_max<1
    error('n_max must be >=1');
end
kappa=medium_params.kappa;
epsilon_m=medium_params.epsilon;
nmLM_mapping=zeros([n_max+1,2*n_max+1]);
inc=1;
for n=0:n_max
    nmLM_mapping(n+1,((-n):n)+(n_max+1))=inc:(inc+2*n);
    inc=inc+2*n+1;
end
forces_normal=zeros([numel(particles_params),3]);
forces_osmotic=zeros([numel(particles_params),3]);
if isfield(particles_coefficients, 'Hat_L_nm') && ~isempty(particles_coefficients(1).Hat_L_nm)
    Hat_L_nm_is_present=1;
else
    Hat_L_nm_is_present=0;
end

for i=1:numel(particles_params)
    tai=kappa*particles_params(i).radius;
    k_i=particles_params(i).dielectric_constant/epsilon_m;
    if Hat_L_nm_is_present==0
        Hat_L_div_a_n_plus_1_vector=Hat_L_div_a_n_plus_1(particles_params,i,n_max);
    else
        Hat_L_div_a_n_plus_1_vector=particles_coefficients(i).Hat_L_nm;
    end
    Psi_vector=particles_coefficients(i).L_nm + Hat_L_div_a_n_plus_1_vector;        
    A_vector=(k_i-1)*generate_diagonal_matrix_n(0:n_max,n_max)*particles_coefficients(i).L_nm...
        -generate_diagonal_matrix_n(k_i*((0:n_max)+1)+(0:n_max),n_max)*Hat_L_div_a_n_plus_1_vector;
    B_vector=generate_diagonal_matrix_n((0:n_max)*(k_i+1)+1,n_max)*particles_coefficients(i).L_nm...
        +(1-k_i)*generate_diagonal_matrix_n((0:n_max)+1,n_max)*Hat_L_div_a_n_plus_1_vector;
    aleph_i_normal=0;
    aleph_i_osmotic=0;
    beth_i_normal=0;
    beth_i_osmotic=0;
    for n=0:(n_max-1)
        for m=(-n):n
            aleph_i_normal=aleph_i_normal+sqrt((n-m+1)*(n-m+2)/((2*n+1)*(2*n+3)))*B_vector(nmLM_mapping((n+1)+1,(m-1)+(n_max+1)))*conj(A_vector(nmLM_mapping(n+1,m+(n_max+1))));
            aleph_i_osmotic=aleph_i_osmotic-sqrt((n-m+1)*(n-m+2)/((2*n+1)*(2*n+3)))*Psi_vector(nmLM_mapping((n+1)+1,(m-1)+(n_max+1)))*conj(Psi_vector(nmLM_mapping(n+1,m+(n_max+1))));
            beth_i_normal=beth_i_normal+sqrt((n-m+1)*(n+m+1)/((2*n+1)*(2*n+3)))*B_vector(nmLM_mapping((n+1)+1,m+(n_max+1)))*conj(A_vector(nmLM_mapping(n+1,m+(n_max+1))));
            beth_i_osmotic=beth_i_osmotic-sqrt((n-m+1)*(n+m+1)/((2*n+1)*(2*n+3)))*Psi_vector(nmLM_mapping((n+1)+1,m+(n_max+1)))*conj(Psi_vector(nmLM_mapping(n+1,m+(n_max+1))));
        end
    end
    aleph_i_normal=epsilon_m*aleph_i_normal;
    beth_i_normal=epsilon_m*beth_i_normal;
    aleph_i_osmotic=epsilon_m*tai*tai*aleph_i_osmotic;
    beth_i_osmotic=epsilon_m*tai*tai*beth_i_osmotic;
    forces_normal(i,:)=[real(aleph_i_normal),imag(aleph_i_normal),real(beth_i_normal)];
    forces_osmotic(i,:)=[real(aleph_i_osmotic),imag(aleph_i_osmotic),real(beth_i_osmotic)];
end
forces_normal=forces_normal/(4*pi);
forces_osmotic=forces_osmotic/(4*pi);
% forces_total=forces_normal+forces_osmotic;
if nargin < 5
    t_eps0_inv = 560.45921947776355;
end    
forces_normal=t_eps0_inv*forces_normal;
forces_osmotic=t_eps0_inv*forces_osmotic;
forces_total=forces_normal+forces_osmotic;
end


% function res=k_n(n,x)
% res=sqrt(2/pi)*besselk(n+1/2,x)./sqrt(x);
% end
% 
% function res=i_n(n,x)
% res=sqrt(pi/2)*besseli(n+1/2,x)./sqrt(x);
% end

function n_diag_matrix=generate_diagonal_matrix_n(elements_on_diaglonal,n_max)
Nnm=(n_max+1)^2;
n_diag_matrix=spdiags(generate_vec_temp(elements_on_diaglonal,n_max),0,Nnm,Nnm); %n_diag_matrix=sparse(diag(temp));
end
function res=generate_vec_temp(elements_on_diaglonal,n_max)
Nnm=(n_max+1)^2;
res=zeros([Nnm,1]);
inc=1;
for n=0:n_max
    res(inc:(inc+2*n))=elements_on_diaglonal(n+1);
    inc=inc+2*n+1;
end
end

function res=Hat_L_div_a_n_plus_1(particles_params,i,n_max)%calculates $\frac{\Hat L_{n m,i}}{\Tilde a_i^{n+1}}$
    [phi,theta,tr]=cart2sph(particles_params(i).charges.coordinates(:,1)-particles_params(i).center(1),particles_params(i).charges.coordinates(:,2)-particles_params(i).center(2),particles_params(i).charges.coordinates(:,3)-particles_params(i).center(3));
    cos_theta=cos(pi/2-theta);
    if any(tr>=particles_params(i).radius)
        error('Free charges (in particles_params(i).charges.coordinates) outside (or on) spheres detected. Bye!');
    end
    incc=1;
    Nnm=(n_max+1)^2;
    vector_add_local=zeros([Nnm,1]);
    temp_exp=conj(exp(1i*(0:n_max).*phi));
    for n=0:n_max
        temp=particles_params(i).charges.charge.*((tr/particles_params(i).radius).^n).*((((-1).^(0:n)).*(legendre(n,cos_theta,'norm')')/sqrt(2*pi)).*temp_exp(:,(0:n)+1));
        % note that $temp$ is $number_of_charges$-by-$n+1$ matrix ($m$ for a fixed $n$ are through columns, while distinct charges are through rows)
        temp=sum(temp,1); %now sum up contributions from different charges, it results in a row-vector temp
        temp=temp/(2*n+1);
        for m=(-n):(-1)
           vector_add_local(incc)=conj(temp(1-m))*((-1)^(-m));
           incc=incc+1;
        end
        for m=0:n
           vector_add_local(incc)=temp(1+m);
           incc=incc+1;
        end
    end
    vector_add_local=vector_add_local*4*pi/(particles_params(i).radius*particles_params(i).dielectric_constant);
    res=vector_add_local;
end