% Modular multi-fragment enzymatic assembly based on exonuclease resistant bases
%
% Rong Chen1,2,†, Shuang Feng3,†, Ruohan Ren4,5,6,†, Weijia Xuan1,2,†, Zhiguang Wu1,2, Zixuan Bian7,8, Xin He1,2, Tianqing Zhang1,2, Ninuo Xia3, Richard Lakerveld9,*, Fang Fang10,* and Bryan Wei1,2,*
%
% 1 School of Life Sciences, Tsinghua University, Beijing 100084, China
% 2 Center for Synthetic and Systems Biology, Tsinghua University, Beijing 100084
% 3 CodeR Therapeutics, Ltd., Hefei, Anhui, 230000, China
% 4 Zhili College, Tsinghua University, Beijing 100084, China
% 5 Computational and Systems Biology Program, Sloan Kettering Institute, Memorial Sloan Kettering Cancer Center, New York, NY 10065, USA
% 6 Tri-Institutional Training Program in Computational Biology and Medicine, Weill Cornell Medicine, New York, NY 10065, USA
% 7 Weiyang College, Tsinghua University, Beijing 100084, China
% 8 School of Engineering and Applied Science, University of Pennsylvania, Philadelphia, PA 19104, USA
% 9 Department of Chemical and Biological Engineering, The Hong Kong University of Science and Technology, Clear Water Bay, Hong Kong, China
% 10 Center for Reproduction and Genetics, Department of Obstetrics and Gynecology, The First Affiliated Hospital of USTC, Division of Life Sciences and Medicine, University of Science and Technology of China, Center for Advanced Interdisciplinary Science and Biomedicine of IHM, Hefei 230026, China
% † These authors contributed equally.
% * Correspondence and requests for materials should be addressed to B.W. (bw@tsinghua.edu.cn), F.F. (ffang24@ustc.edu.cn) or R.L. (r.lakerveld@ust.hk)

% Simulation of linear system up to 20 segments with end part connections

clear all
close all

for S = 2:20        % number of segments
    % physical parameters    
    dG = -13.5;         % kcal/mol    
    kf = 1E6;           % M-1 s-1 (large enough to reach equilibrium)
    R = 1.985E-3;       % kcal/mol/K
    T = 273.15+37;      % K 
    t_batch = 48*60*60; % s (large enough to reach equilibrium)
    c_init = 14E-9;     % [M] initial fragment concentration
    
    % define structures
    k = S+(S-1)*(S-1);  % number of states without closed structure
    b = zeros(k,S);     % binary numbers representing all states

    % first set with S structures
    for i = 1:S
        b(i:S,i) = 1;
    end

    % remaining structures
    for i = 2:S % pivot
        for j = 1:S-1
            if (i-1)+j < S+1 % stack from pivot to the right
                if i > 2
                    b((i-1)*S+j-1*(i-2),i:i+j-1) = 1;
                else
                    b((i-1)*S+j,i:i+j-1) = 1;
                end
            else % stack from the left to the pivot
                if i > 2
                    b((i-1)*S+j-1*(i-2),1:(i-1)+j-S) = 1; % start from front
                    b((i-1)*S+j-1*(i-2),i:S) = 1;         % maintain existing ones right of pivot
                else
                    b((i-1)*S+j,1:(i-1)+j-S) = 1; % start from front
                    b((i-1)*S+j,i:S) = 1;         % maintain existing ones right of pivot
                end
            end
        end
    end

    % store decimal number of each state
    n = zeros(k,1);
    for i = 1:k
        for j = 1:S
            if b(i,j)>0
                n(i,1) = n(i,1)+2^(j-1);
            end
        end
    end

    % determine reactions
    q=1;                % counter for number of reactions
    r1=[];              % reactant 1 in reaction i
    r2=[];              % reactant 2 in reaction i
    p=[];               % product in reaction i
    checkR = zeros(k,k);% store identified reactions

    for i = 1:k 
        for j = 1:k 
            cp = b(i,1:S)+b(j,1:S); % candidate product
            % test if structure valid
            a=1;
            for z = 1:S
                if cp(1,z) > 1
                    a = 0; % infeasible product
                end
            end
            if a > 0
                s=0;
                for z = 1:S
                    if cp(1,z) > 0
                        s = s+2^(z-1); % binary number of new structure
                    end
                end
                % find the binary number
                for w = 1:k
                    if s == n(w,1)
                        % check existence
                        if checkR(i,j) < 1 && checkR(j,i) < 1
                            % new reaction identified
                            checkR(i,j) = 1;
                            checkR(j,i) = 1;
                            r1(q,1) = i;
                            r2(q,1) = j;
                            p(q,1) = w;
                            Keq(q,1) = exp(-1*dG/R/T);
                            q=q+1;
                        end
                    end
                end
            end
        end
    end
    q = q-1; % total number of possible reactions

    % simulate material balances
    % Set initial conditions
    c0 = zeros(k,1);
    for i = 1:k
        if sum(b(i,:))<1.1 % single species fragment
            c0(i,1) = c_init; % initial single fragment concentration %
        end
    end

    % Time span
    tspan = [0 t_batch];

    % Set options
    options = odeset('RelTol',1e-12, 'AbsTol',1e-16);

    % Call ode45
    [t, c] = ode15s(@(t, c) odefun(t, c, r1, r2, p, Keq, q, k, kf), tspan, c0, options);
    
    % store all final concentrations
    eq_conc = [];
    c_final = c(length(t),:)';
    eq_conc(1:k,1:S) = b;
    eq_conc(1:k,S+1) = c0;
    eq_conc(1:k,S+2) = c_final;

    % check whether equilibrium conditions are satisfied (for reference)
    max_diff = 0.0;
    for i = 1:q
        % calculate the simulated equilibrium constant
        K_sim = c_final(p(i,1))/c_final(r1(i,1))/c_final(r2(i,1));
        % calculate relative difference with equilibrium constant
        diff = (abs(K_sim-Keq(i,1)))/Keq(i,1);
        if diff > max_diff
            max_diff = diff;
        end
    end

    % check material balances
    SC = b'*c_final(:,1); % individual species concentrations
    dV = SC - c_init*ones(S,1);         % difference with initial concentrations
    diff = norm(dV);
    if diff > max_diff
        max_diff = diff;
    end
    
    % calculate fraction of complete structure
    for i = 1:k
        if sum(b(i,:)) == S
            c_full = c_final(i,1);
            full_yield(S,1) = S;
            full_yield(S,2) = c_full/c_init*100;
            full_yield(S,3) = k;  % number of species
            full_yield(S,4) = q;  % number of reactions
            full_yield(S,5) = max_diff;  % number of reactions
        end % if
    end % for
end % for S

function dcdt = odefun(t, c, r1, r2, p, Keq, q, k, kf)
dcdt = zeros(k,1);

for i = 1:q
    dcdt(p(i,1))  = dcdt(p(i,1))  + kf*c(r1(i,1))*c(r2(i,1)) - c(p(i,1))*(kf/Keq(i,1)); % material balance of the reaction product
    dcdt(r1(i,1)) = dcdt(r1(i,1)) - kf*c(r1(i,1))*c(r2(i,1)) + c(p(i,1))*(kf/Keq(i,1)); % material balance of reactant 1
    dcdt(r2(i,1)) = dcdt(r2(i,1)) - kf*c(r1(i,1))*c(r2(i,1)) + c(p(i,1))*(kf/Keq(i,1)); % material balance of reactant 2
end % for

end % function



