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

% Estimation of free energy changes for the hybridization of the two-fragment system.

clear all
close all

i=1;                 % set counter 1 (initial guesses)
k=1;                 % set counter 2 (sequence of best solutions)
fval_best(k) = 1E6;  % initiate objective function value

while i<100 % start friom different initial guesses

    % define random initial guess within specified range
    x0(1,1) = rand(1,1)*(1.4-1.4*20)*2; % initial guess for dG 20nt
    x0(1,2) = rand(1,1)*(1.4-1.4*30)*2; % initial guess for dG 30nt
    x0(1,3) = rand(1,1)*(1.4-1.4*40)*2; % initial guess for dG 40nt

    % Set the optimization options (default)
    options = [];%optimoptions(@fmincon, 'Algorithm', 'interior-point', 'Display', 'none');

    % set lower and upper bounds
    ub = [0, 0, 0];
    lb = [2*(1.4-1.4*20), 2*(1.4-1.4*30), 2*(1.4-1.4*40)];

    % Call fmincon to minimize the objective function value by varying dG
    [x, fval] = fmincon(@fitting_calculate_objective_function,x0, [], [], [], [], lb, ub, [], options);

    % check if identified solution is better than current best solution
    if fval < fval_best*0.999 % only accept significantly better solution
        fprintf('Iteration %d: ', i); % print iteration with improved value
        fprintf('J = %.2e\n', fval);  % print best objective function value 
        fprintf('dG = %.2f\n', x);    % print best dG (20nt, 30nt, 40nt)    
        x_best(k+1,1:3) = x;   % store current solution as best solution
        fval_best(k+1) = fval; % store current objective function value as best objective function value
        k=k+1;
    end
    i=i+1;
end

% make parity plot
[J,Y_model,Test_eq,Test_dM] = fitting_show_results(x_best);

function J = fitting_calculate_objective_function(x)
% output: objective function value (mean squared error)
% input: dG for 20nt, 30nt, and 40nt assemblies

% load experimental data
TCY = load('TCYield_conc_T_4h.txt');

% data structure
% Column 1: time in minutes
% Column 2: temperature in C
% Column 3: overlap in number of base pairs
% Column 4: fragment concentration in nM
% Column 5: yield experiment 1 in %
% Column 6: yield experiment 2 in %
% Column 7: yield experiment 3 in %
% Column 8: average yield in %
% Column 9: variance in %

% count number of experiments
N = length(TCY(:,1));

% set universal gas constant value
R = 0.0019872; % kcal/mol/K

% calculate yield at each time point from model
Y_model = zeros(N,1); % initiate variable for yield

% Set ODE options
options = odeset('RelTol',1e-12, 'AbsTol',1e-18);

for i = 1:N % main loop to calculate yield of each experiment

    % set initial conditions for experiment i
    c0 = [TCY(i,4)*1E-9; 0]; % Initial concentrations in M

    % Hybridization time of experiment i in seconds
    % set it sufficiently long to reach equilibrium
    tspan = [0 1E4*60];

    % use the consistent dG for each experiment (base pairs overlap)
    if TCY(i,3) == 20
        dG = x(1);
    elseif TCY(i,3) == 30
        dG = x(2);
    elseif TCY(i,3) == 40
        dG = x(3);
    end

    % set the temperature in K
    T = TCY(i,2)+273.15;

    kf = 1E6; % forward reaction rate constant M-1 s-1 (typical value to reach equilibrium)

    % Call ode45 to calculate fragment and construct concentrations
    [t, c] = ode15s(@(t, c) odefun(t, c, dG, kf, T, R), tspan, c0, options);

    % calculate yield
    N_model = length(c(:,1));                  % number of time steps
    Y_model(i,1) = (c(N_model,2)/c0(1,1))*100; % modeled yield in %
end

% calculate objective function value
J=0;
for i = 1:N
    J = J + (Y_model(i,1)-TCY(i,8))^2;
end

end

% show best fit identified
function [J,Y_model,Test_eq,Test_dM] = fitting_show_results(x_best)
n_rows = length(x_best(:,1));
x=x_best(n_rows,:)

% load experimental data
TCY = load('TCYield_conc_T_4h.txt');

% data structure
% Column 1: time in minutes
% Column 2: temperature in C
% Column 3: overlap in number of base pairs
% Column 4: fragment concentration in nM
% Column 5: yield experiment 1 in %
% Column 6: yield experiment 2 in %
% Column 7: yield experiment 3 in %
% Column 8: average yield in %
% Column 9: variance in %

% count number of experiments
N = length(TCY(:,1));

% set universal gas constant value
R = 0.0019872; % kcal/mol/K

% calculate yield at each time point from model
Y_model = zeros(N,1); % initiate variable for yield

% Set ODE options
options = odeset('RelTol',1e-12, 'AbsTol',1e-18);

for i = 1:N % main loop to calculate yield of each experiment

    % set initial conditions for experiment i
    c0 = [TCY(i,4)*1E-9; 0]; % Initial concentrations in M

    % Hybridization time of experiment i in seconds
    tspan = [0 TCY(i,1)*60*1E4];

    % use the consistent dG for each experiment (base pairs overlap)
    if TCY(i,3) == 20
        dG = x(1);
    elseif TCY(i,3) == 30
        dG = x(2);
    elseif TCY(i,3) == 40
        dG = x(3);
    end

    % Temperature in K
    T = TCY(i,2)+273.15;

    kf = 1E6; % forward reaction rate constant M-1 s-1
    % Call ode45 to calculate fragment and construct concentrations
    [t, c] = ode15s(@(t, c) odefun(t, c, dG, kf, T, R), tspan, c0, options);

    % calculate yield
    N_model = length(c(:,1));                  % number of time steps
    Y_model(i,1) = (c(N_model,2)/c0(1,1))*100; % modeled yield in %

    % verify equilibrium
    K_model = c(N_model,2)/(c(N_model,1)*c(N_model,1));
    Keq = exp(-dG/R/T);
    Test_eq(i,1) = K_model/Keq; 

    % verify mass conservation
    dM = c(N_model,2) - (TCY(i,4)*1E-9 - c(N_model,1));
    Test_dM(i,1) = dM; % mass residual
end

% calculate objective function
J=0;
for i = 1:N
    J = J + (Y_model(i,1)-TCY(i,8))^2;
end

% Create parity plot
figure;
scatter(Y_model(:,1), TCY(:,8), 'filled');
hold on;

% Plot the bisector line (y = x)
plot([min(Y_model(:,1)), max(Y_model(:,1))], [min(Y_model(:,1)), max(Y_model(:,1))], 'k--');

% Add labels and title
xlabel('Model Values');
ylabel('Experimental Values');
title('Parity Plot');
grid on;
hold off;

end

function dcdt = odefun(t, c, dG, kf, T, R)
dcdt = zeros(2,1);

% equilibrium constant
Keq = exp(-dG/R/T);

% RHS of ODEs
dcdt(1,1) = (kf/Keq)*c(2,1)-kf*c(1,1)*c(1,1);   % [A]
dcdt(2,1) = kf*c(1,1)*c(1,1) - (kf/Keq)*c(2,1); % [AB]
end

