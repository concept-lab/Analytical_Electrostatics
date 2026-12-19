function [particles_coefficients, energy_total, energy_solv] = multi_spheres_cg5_multiple_charges0_sc_all_symm_cr1_L(particles_params, medium_params, n_max, CG_Values, PtrMap, cg_n_max, tol_linsolver, t_eps0_inv)
%%% particles_coefficients(i).L_nm: coefficients $L_{n m,i} \Tilde a_i^n$ (i.e. not divided by $\Tilde a_i^n$)
%%% particles_coefficients(i).G_nm: external DH potential coefficients
%%% particles_coefficients(i).Hat_L_nm:  scaled multipolar coefficients $\Hat L_{n m,i} \Tilde a_i^{-n-1}$
    if numel(particles_params) < 1
        error('At least one particle must be present. BYE.');
    end
    if nargin < 7
        tol_linsolver = 1e-10;
    end
    if test_overlapping(particles_params) == true
        error('SPHERES OVERLAP. BYE.');
    end
    if n_max > cg_n_max
        error('Must be n_max <= cg_n_max. BYE.');
    end
    
    kappa = medium_params.kappa;
    epsilon_m = medium_params.epsilon;
    Nnm = (n_max + 1)^2;
    N_particles = numel(particles_params);
    N_tot = N_particles * Nnm;
    
    % Generate linear mappings for (n,m) combinations
    nmLM_mapping = zeros(n_max+1, 2*n_max+1);
    inc = 1;
    for n = 0:n_max
        nmLM_mapping(n+1, ((-n):n) + (n_max+1)) = inc:(inc+2*n);
        inc = inc + 2*n + 1;
    end
    
    % Mapping vector from single n to flat n,m expanded indices
    n_vec_idx = zeros(Nnm, 1);
    inc = 1;
    for n = 0:n_max
        n_vec_idx(inc : inc+2*n) = n + 1;
        inc = inc + 2*n + 1;
    end
    
    % --- 1. Generate Global Unscaled Off-Diagonal Matrix ---
    if N_particles > 1
        A_offdiag = generate_A_matrix_offdiag(particles_params, n_max, kappa, nmLM_mapping, CG_Values, PtrMap, Nnm, N_tot);
    else
        A_offdiag = zeros(N_tot, N_tot);
    end
    
    % --- 2. Construct Scaling Vectors and RHS vector b ---
    D_diag = zeros(N_tot, 1);
    D_rowscale = zeros(N_tot, 1);
    U = zeros(N_tot, 1);
    b = complex(zeros(N_tot, 1));
    
    n_vec = (0:n_max).'; 
    
    for i = 1:N_particles
        tai = kappa * particles_params(i).radius;
        epsilon_i = particles_params(i).dielectric_constant;
        idx = ((i-1)*Nnm + 1) : (i*Nnm);
      
        kn_tai = k_n(n_vec, tai);
        in_tai = i_n(n_vec, tai);
        
        diag_val = n_vec .* kn_tai * (epsilon_i - epsilon_m)/tai + epsilon_m * k_n(n_vec + 1, tai);
        rowscale_val = n_vec .* in_tai * (epsilon_i - epsilon_m)/tai - epsilon_m * i_n(n_vec + 1, tai);
        u_val = 1 ./ ((2*n_vec + 1) .* kn_tai * particles_params(i).radius);
        
        D_diag(idx) = diag_val(n_vec_idx);
        D_rowscale(idx) = rowscale_val(n_vec_idx);
        U(idx) = u_val(n_vec_idx);  
        

        [phi,theta,tr]=cart2sph(particles_params(i).charges.coordinates(:,1)-particles_params(i).center(1),particles_params(i).charges.coordinates(:,2)-particles_params(i).center(2),particles_params(i).charges.coordinates(:,3)-particles_params(i).center(3));
        cos_theta=cos(pi/2-theta);
        if any(tr>=particles_params(i).radius)
            error('Free charges (in particles_params(i).charges.coordinates) outside (or on) spheres detected. Bye!');
        end
        vector_add_local=zeros([Nnm,1]);
        temp_exp=conj(exp(1i*(0:n_max).*phi));
        incc=1;
        for n=0:n_max
            temp=particles_params(i).charges.charge.*((tr/particles_params(i).radius).^n).*((((-1).^(0:n)).*(legendre(n,cos_theta,'norm')')/sqrt(2*pi)).*temp_exp(:,(0:n)+1));
            temp=sum(temp,1); 
            for m=(-n):(-1)
                vector_add_local(incc)=conj(temp(1-m))*((-1)^(-m));
                incc=incc+1;
            end
            for m=0:n
                vector_add_local(incc)=temp(1+m);
                incc=incc+1;
            end
        end
        vector_add_local=vector_add_local*4*pi/(kappa*particles_params(i).radius*particles_params(i).radius);
        b(idx)=vector_add_local;
    end
    clear temp_exp vector_add_local temp;
    
    % --- 3. Solve System via GMRES using Function Handles ---
    M_diag = D_diag .* U;
    
    D_rowscale = D_rowscale ./ M_diag;

    scaled_b = b ./ M_diag;

    afun = @(y) (y + D_rowscale .* (A_offdiag * (U .* y)));
    
    y_sol = gmres(afun, scaled_b, 10, tol_linsolver, 100, [], [], scaled_b);
    
    coeffs = U .* y_sol;
    
    clear afun mfun U y_sol M_diag D_rowscale scaled_b;

    % --- 4. Calculate Potentials (L_nm) and Energy ---
    Interaction_Sum = A_offdiag * coeffs;
    clear A_offdiag;    
    
    particles_coefficients(N_particles).G_nm = []; 
    particles_coefficients(N_particles).L_nm = [];
    particles_coefficients(N_particles).Hat_L_nm = [];
    
    L_solv = zeros(N_tot, 1);
    for i = 1:N_particles
        tai = kappa * particles_params(i).radius;
        epsilon_i = particles_params(i).dielectric_constant;
        idx = ((i-1)*Nnm + 1) : (i*Nnm);
        
        inv_2n_plus_1 = 1./(2*n_vec+1);
        vector_add_local=(tai/epsilon_i)*inv_2n_plus_1(n_vec_idx).*b(idx); % Note that $-Hat_Lnm_i/tai^(n+1)$ can be obtained by multiplying the Right-Hand-Side of the global system (that we assembled for external potentials) by factor $-tai/((2n+1)*epsilon_i)$
                
        kn_tai = k_n(n_vec, tai);
        kn_tai_expanded = kn_tai(n_vec_idx);
        in_tai = i_n(n_vec, tai);
        % inv_tai_pow = 1 ./ (tai.^n_vec);
              
        particles_coefficients(i).L_nm = kn_tai_expanded .* coeffs(idx) - vector_add_local + in_tai(n_vec_idx) .* Interaction_Sum(idx);
        % L_nm_i = inv_tai_pow(n_vec_idx) .* L_nm_i;
        
        particles_coefficients(i).G_nm = coeffs(idx);
        particles_coefficients(i).Hat_L_nm = vector_add_local;
        
        L_solv(idx) = kn_tai_expanded .* ( b(idx) ./ D_diag(idx) ) - vector_add_local;
    end
    clear D_diag kn_tai_expanded kn_tai in_tai inv_2n_plus_1 vector_add_local;
%%% ENERGY calculation
    energy_total=0;
    energy_solv=0;
    for i=1:numel(particles_params)
        energy_coul_local=0;
        for j=1:numel(particles_params(i).charges.charge)
            energy_coul_local=energy_coul_local+particles_params(i).charges.charge(j)*sum_pairwise_potentials(j,particles_params(i).charges);        
        end
        energy_coul_local = energy_coul_local / particles_params(i).dielectric_constant;
        energy_total = energy_total + energy_coul_local;
        energy_solv = energy_solv + energy_coul_local;
        % [phi,theta,tr]=cart2sph(particles_params(i).charges.coordinates(:,1)-particles_params(i).center(1),particles_params(i).charges.coordinates(:,2)-particles_params(i).center(2),particles_params(i).charges.coordinates(:,3)-particles_params(i).center(3));
        % cos_theta=cos(pi/2-theta);
        % tr=tr/particles_params(i).radius;
        % potential_react=0;
        % incc=1;
        % temp_exp=exp(1i*(0:n_max).*phi);
        % for n=0:n_max
        %     temp=(tr.^n).*((((-1).^(0:n)).*(legendre(n,cos_theta,'norm')')/sqrt(2*pi)).*temp_exp(:,(0:n)+1));
        %     for m=(-n):(-1)
        %         potential_react=potential_react+particles_coefficients(i).L_nm(incc)*(conj(temp(:,1-m))*((-1)^(-m)));
        %         incc=incc+1;
        %     end
        %     for m=0:n
        %         potential_react=potential_react+particles_coefficients(i).L_nm(incc)*temp(:,1+m);
        %         incc=incc+1;
        %     end
        % end
        idx = ((i-1)*Nnm + 1) : (i*Nnm);
        energy_total = energy_total + sum(conj(b(idx)) .* particles_coefficients(i).L_nm) * kappa * particles_params(i).radius * particles_params(i).radius / (4*pi);
        energy_solv = energy_solv + sum(conj(b(idx)) .* L_solv(idx)) * kappa * particles_params(i).radius * particles_params(i).radius / (4*pi);
    end
    if nargin < 8
        t_eps0_inv = 560.45921947776355;
    end    
    energy_total = real(t_eps0_inv * energy_total / 2);
    energy_solv = real(t_eps0_inv * energy_solv / 2);
end

function res=sum_pairwise_potentials(i,charges)
ind=[1:(i-1),(i+1):numel(charges.charge)];
res=sum(charges.charge(ind)./vecnorm(charges.coordinates(ind,:)-charges.coordinates(i,:),2,2));
end

function res = k_n(n, x)
    res = sqrt(2/pi) * besselk(n+1/2, x) ./ sqrt(x);
end

function res = i_n(n, x)
    res = sqrt(pi/2) * besseli(n+1/2, x) ./ sqrt(x);
end

function res = test_overlapping(particles_params)
    res = false;
    for i = 1:numel(particles_params)
        for j = (i+1):numel(particles_params)
            if norm(particles_params(j).center - particles_params(i).center) <= (particles_params(i).radius + particles_params(j).radius)
                res = true;
                break;
            end
        end
    end
end

function A_offdiag = generate_A_matrix_offdiag(particles_params, n_max, kappa, nmLM_mapping, CG_Values, PtrMap, Nnm, N_tot)
    N_particles = numel(particles_params);    
    N_pairs = N_particles * (N_particles - 1) / 2;
    x = zeros(N_pairs, 1);
    y = zeros(N_pairs, 1);
    z = zeros(N_pairs, 1);
    I_idx = zeros(N_pairs, 1);
    J_idx = zeros(N_pairs, 1);

    inc = 1;
    for i = 1:N_particles
        for j = (i+1):N_particles
            x(inc) = particles_params(j).center(1) - particles_params(i).center(1);
            y(inc) = particles_params(j).center(2) - particles_params(i).center(2);
            z(inc) = particles_params(j).center(3) - particles_params(i).center(3);
            I_idx(inc) = i;
            J_idx(inc) = j;
            inc = inc + 1;
        end
    end
    [phi, theta, Rij] = cart2sph(x, y, z);
    theta = pi/2 - theta;
    clear x y z;

    knYnm = complex(zeros(N_pairs, (2*n_max+1)*(2*n_max+2)/2));
    Ynm_mapping = zeros(2*n_max+1);
    inc = 1;
    temp_exp = exp(1i * (0:(2*n_max)) .* phi);
    for n = 0:(2*n_max)
        knYnm(:, inc:(inc+n)) = k_n(n, kappa*Rij) .* ((((-1).^(0:n)) .* (legendre(n, cos(theta), 'norm')') / sqrt(2*pi)) .* temp_exp(:, (0:n)+1));
        Ynm_mapping(n+1, (0:n)+1) = inc:(inc+n);
        inc = inc + n + 1;
    end
    clear phi theta Rij temp_exp;

    base_IJ = (I_idx - 1) * Nnm + (J_idx - 1) * (Nnm * N_tot);
    base_JI = (J_idx - 1) * Nnm + (I_idx - 1) * (Nnm * N_tot);

    % offs_m1 = cg_n_max + 1;
    % offs_m2 = 2*cg_n_max + 1;
    % offs_M = cg_n_max + 1;    
    n_max_plus_1=n_max+1;

    A_offdiag = complex(zeros(N_tot, N_tot));    

    for n = 0:n_max
        for m = (-n):0
            % SYMMETRY 2 OPTIMIZATION: L starts exactly from n
            for L = n:n_max 
                
                % Determine restricted fundamental domain for M when computing the diagonal blocks
                if L == n
                    M_start = m;
                    M_end = -m;
                else
                    M_start = -L;
                    M_end = L;
                end
                
                for M = M_start:M_end
                    m2 = M - m;
                    l2_min = max(abs(m2), abs(n-L));
                    
                    if bitand(L + n + l2_min, 1)
                        l2_min = l2_min + 1;
                    end

                    idx_l2 = ((l2_min:2:(n+L)).')+1; 
                    if isempty(idx_l2), continue; end
                    
                    r1 = nmLM_mapping(n+1, m+n_max_plus_1);
                    c1 = nmLM_mapping(L+1, M+n_max_plus_1);

                    % idx_l2 = l2_vec + 1; 
                    % ptr2 = PtrMap(n+1, L+1, m+offs_m1, M+offs_M);
                    ptr2 = PtrMap(r1, c1);
                    coeffs = CG_Values(ptr2 : ptr2 + (n + L - l2_min)/2);

                    % cg1 = array_clebschgordan(n+1, 0+offs_m1, idx_l2, 0+offs_m2, L+1, 0+offs_M);
                    % cg2 = array_clebschgordan(n+1, m+offs_m1, idx_l2, m2+offs_m2, L+1, M+offs_M);
                    % 
                    % coeffs = cg1(:) .* cg2(:) .* sqrt(4*pi*(2*n+1)*(2*idx_l2-1)/(2*L+1));
                    
                    Y_idx = Ynm_mapping(idx_l2, abs(m2)+1);
                    % Y_idx = Y_idx(:); 

                    if m2 >= 0
                        temp = knYnm(:, Y_idx) * coeffs;
                    else
                        temp = conj(knYnm(:, Y_idx)) * (coeffs .* ((-1)^(-m2)));
                    end
                    
                    if bitand(L, 1)
                        temp = -temp;
                    end
                    
                    sign_factor = 1;
                    if bitand(n+L, 1), sign_factor = -1; end

                    %  Base Direct Write
                    offset1 = r1 + (c1 - 1) * N_tot;
                    A_offdiag(base_IJ + offset1) = temp;
                    if sign_factor == -1
                        A_offdiag(base_JI + offset1) = -temp;
                    else
                        A_offdiag(base_JI + offset1) = temp;
                    end

                    % Apply Transposition & Reflection Rules cleanly avoiding collisions
                    if L > n
                        % Disjoint blocks, so we can freely apply Sym 2
                        offset3 = c1 + (r1 - 1) * N_tot;
                        val3 = sign_factor * conj(temp);
                        A_offdiag(base_IJ + offset3) = val3;
                        A_offdiag(base_JI + offset3) = conj(temp); % By Sym 3, JI transpose is exactly conj(temp) unconditionally
                        
                        if m ~= 0
                            % Freely apply Sym 1
                            r2 = nmLM_mapping(n+1, -m+n_max_plus_1);
                            c2 = nmLM_mapping(L+1, -M+n_max_plus_1);
                            offset2 = r2 + (c2 - 1) * N_tot;
                            
                            temp2 = ((-1)^(m+M)) * conj(temp);
                            A_offdiag(base_IJ + offset2) = temp2;
                            if sign_factor == -1
                                A_offdiag(base_JI + offset2) = -temp2;
                            else
                                A_offdiag(base_JI + offset2) = temp2;
                            end
                            
                            % Sym 2 transpose of Sym 1
                            offset4 = c2 + (r2 - 1) * N_tot;
                            val4 = sign_factor * conj(temp2);
                            A_offdiag(base_IJ + offset4) = val4;
                            A_offdiag(base_JI + offset4) = conj(temp2);
                        end
                        
                    else % L == n
                        % Within the diagonal block, carefully map transposes to prevent redundant overwrites
                        if M ~= m
                            offset3 = c1 + (r1 - 1) * N_tot;
                            A_offdiag(base_IJ + offset3) = conj(temp); % sign_factor is always 1 when L=n
                            A_offdiag(base_JI + offset3) = conj(temp);
                        end
                        
                        if m ~= 0 && M ~= -m
                            r2 = nmLM_mapping(n+1, -m+n_max_plus_1);
                            c2 = nmLM_mapping(L+1, -M+n_max_plus_1);
                            offset2 = r2 + (c2 - 1) * N_tot;
                            
                            temp2 = ((-1)^(m+M)) * conj(temp);
                            A_offdiag(base_IJ + offset2) = temp2;
                            A_offdiag(base_JI + offset2) = temp2;
                            
                            if M ~= m
                                offset4 = c2 + (r2 - 1) * N_tot;
                                A_offdiag(base_IJ + offset4) = conj(temp2);
                                A_offdiag(base_JI + offset4) = conj(temp2);
                            end
                        end
                    end
                end
            end
        end
    end
end