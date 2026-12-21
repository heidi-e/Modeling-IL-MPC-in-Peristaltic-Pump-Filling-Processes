%% Heidi Eren
% hce2108
% ILC-MPC: evaluate gamma values

clear;
clc;
close all;

%% Load independent simulated plant
load('Independent_plant.mat');
load('ARX_final_parameters.mat');

% Simulation parameters

Vtg = 1.2;                 % Target volume (mL)
N = 300;                   % Total filling cycles
TW = 100;                  % Initial uncompensated period

% Initial ARX predictive model parameters
theta0 = theta;

% RLS parameters

rho = 0.995;               % Forgetting factor
P0 = diag([1, 0.01, 10]);

% AR-ADCS parameters
pADCS = 10;       % Autoregressive model order
TW_ADCS = 100;    % Moving training window

%% MPC parameters

params.Np = 10;            % Prediction horizon
params.Nc = 5;             % Control horizon

params.wb = 10;            % Mean bias penalty
params.wV = 1;             % Individual dose error penalty
params.lambda = 5;       % Command smoothness penalty
gamma_values = [1 0.1];     % ILC reference tracking weights to compare

%% ILC parameters

L = 0.05;                  % Fixed learning gain for both experiments

eta0 = 0;                  % Initial learned compensation

%% Operational constraints

params.umin = 1.170;       % Minimum pump command
params.umax = 1.230;       % Maximum pump command

params.du_max = 0.005;     % Maximum command change per cycle

params.Vmin = 0.98*Vtg;    % Minimum predicted volume
params.Vmax = 1.02*Vtg;    % Maximum predicted volume

%% ILC compensation limits

eta_min = params.umin-Vtg;
eta_max = params.umax-Vtg;

% Independent plant calibration bias

dPlant = -0.007350;

% Generate common disturbance sequence

rng(42);

w_sim = residualPlant( ...
    randi(length(residualPlant),N,1));

% Controller names

controllerNames = {
    'Uncompensated'
    'Fixed MPC'
    'RLS-MPC'
    'IL-MPC'
};

nControllers = length(controllerNames);

%% ILC reference tracking weight comparison
GammaSweep = struct([]);
for iGamma = 1:numel(gamma_values)
    params.gamma = gamma_values(iGamma);

    %% initialize

    % Delivered volumes
    V = NaN(N,nControllers);

    % Applied pump commands
    u = Vtg*ones(N,nControllers);

    % One-step predicted volumes
    Vpred = NaN(N,nControllers);

    % Prediction errors
    epsilon = NaN(N,nControllers);

    % MPC objective values
    J_history = NaN(N,nControllers);

    % Optimization time
    solveTime = NaN(N,nControllers);

    % Solver diagnostics
    solverFallback = false(N,nControllers);

    solverConverged = false(N,nControllers);

    outputViolation = NaN(N,nControllers);

    % ARX parameter estimates
    theta = repmat(theta0,1,nControllers);
    theta_history = NaN(3,N,nControllers);

    % RLS covariance matrices
    P = repmat(P0,1,1,nControllers);

    % ILC variables

    eta = eta0;
    eta_history = zeros(N,1);
    u_ILC_history = Vtg*ones(N,1);

    % Independent plant histories

    x_history = zeros(pPlant,nControllers);

    % Store optimized IL-MPC horizons

    Uopt_history = NaN(params.Nc,N);
    Vhorizon_history = NaN(params.Np,N);

    %% initialize uncompensated filling

    for j = 1:TW

        for k = 1:nControllers

            % Apply nominal pump command
            u(j,k) = Vtg;

            % Generate actual delivered volume
            [V(j,k),x_history(:,k)] = ...
                Pump_plant( ...
                    u(j,k), ...
                    x_history(:,k), ...
                    betaPlant, ...
                    Vtg, ...
                    w_sim(j), ...
                    dPlant);

            % Initial ARX prediction and adaptation
            if j > 1

                phi = [
                    V(j-1,k);
                    u(j,k);
                    1
                ];

                Vpred(j,k) = phi'*theta(:,k);

                epsilon(j,k) = V(j,k)-Vpred(j,k);

                % Update adaptive controllers only

                if k == 3 || k == 4

                    [theta(:,k),P(:,:,k),epsilon(j,k)] = ...
                        RLS_update( ...
                            theta(:,k), ...
                            P(:,:,k), ...
                            phi, ...
                            V(j,k), ...
                            rho);

                end

            end

            % Store parameter estimates
            theta_history(:,j,k) = theta(:,k);

        end

    end



    %% closed loop ILC-MPC controller

    for j = TW:N-1

        for k = 1:nControllers

            % controller with uncompensated filling
            if k == 1

                u(j+1,k) = Vtg;

            else

                % define controller parameters
                params_k = params;

                if k == 2 || k == 3

                    % Disable iterative learning penalty
                    params_k.gamma = 0;

                    u_ILC = Vtg;

                elseif k == 4

                    % iterative learning update
                    e = Vtg-V(j,k);

                    % Accumulate learned compensation
                    eta = eta + L*e;

                    % Limit learned compensation
                    eta = min(max(eta,eta_min),eta_max);

                    % Construct learned command reference
                    u_ILC = Vtg + eta;

                    % Store ILC history
                    eta_history(j+1) = eta;

                    u_ILC_history(j+1) = u_ILC;

                end

                % solve mpc optimziation
                tic;

                [u(j+1,k), ...
                 Vhorizon, ...
                 Uopt, ...
                 J, ...
                 info] = ...
                    IL_MPC_controller( ...
                        V(j,k), ...
                        u(j,k), ...
                        theta(:,k), ...
                        Vtg, ...
                        u_ILC, ...
                        params_k);

                solveTime(j+1,k) = toc;

                % Store optimization results
                Vpred(j+1,k) = Vhorizon(1);

                J_history(j+1,k) = J;

                solverFallback(j+1,k) = info.fallback;

                solverConverged(j+1,k) = info.converged;

                outputViolation(j+1,k) = ...
                    info.outputViolation;

                % Store complete IL-MPC
                if k == 4

                    Uopt_history(:,j+1) = Uopt;

                    Vhorizon_history(:,j+1) = Vhorizon;

                end

            end
            
            
            % apply command to plant model
            [V(j+1,k),x_history(:,k)] = ...
                Pump_plant( ...
                    u(j+1,k), ...
                    x_history(:,k), ...
                    betaPlant, ...
                    Vtg, ...
                    w_sim(j+1), ...
                    dPlant);

            % online RLS update
            if k == 3 || k == 4

                phi = [
                    V(j,k);
                    u(j+1,k);
                    1
                ];

                [theta(:,k),P(:,:,k),epsilon(j+1,k)] = ...
                    RLS_update( ...
                        theta(:,k), ...
                        P(:,:,k), ...
                        phi, ...
                        V(j+1,k), ...
                        rho);

            elseif k == 2

                epsilon(j+1,k) = ...
                    V(j+1,k)-Vpred(j+1,k);

            end

            % Store updated ARX parameters
            theta_history(:,j+1,k) = theta(:,k);

        end

    end




    %% evaluate performance 
    idx = TW+1:N;

    tol = 0.02*Vtg;

    MeanVolume = zeros(nControllers,1);
    Bias = zeros(nControllers,1);
    AbsBias = zeros(nControllers,1);
    SD = zeros(nControllers,1);
    CV = zeros(nControllers,1);
    MAE = zeros(nControllers,1);
    RMSE = zeros(nControllers,1);
    Compliance = zeros(nControllers,1);
    OOS = zeros(nControllers,1);

    CommandSD = zeros(nControllers,1);
    DeltaU_SD = zeros(nControllers,1);
    MaxDeltaU = zeros(nControllers,1);

    MeanSolveTime = NaN(nControllers,1);
    FallbackCycles = zeros(nControllers,1);
    PredictedViolations = zeros(nControllers,1);

    for k = 1:nControllers

        Vk = V(idx,k);

        uk = u(idx,k);

        ek = Vk-Vtg;

        % Include first command adjustment after activation
        duk = diff(u(TW:N,k));

        % identify accuracy metrics

        MeanVolume(k) = mean(Vk);

        Bias(k) = mean(ek)*1000;

        AbsBias(k) = abs(Bias(k));

        % compute precision metrics

        SD(k) = std(Vk)*1000;

        CV(k) = std(Vk)/mean(Vk)*100;

        % tracking performance

        MAE(k) = mean(abs(ek))*1000;

        RMSE(k) = sqrt(mean(ek.^2))*1000;

        % Dose compliance

        Compliance(k) = ...
            mean(abs(ek)<=tol)*100;

        OOS(k) = ...
            mean(abs(ek)>tol)*100;

        % Command variability

        CommandSD(k) = std(uk)*1000;

        DeltaU_SD(k) = std(duk)*1000;

        MaxDeltaU(k) = max(abs(duk))*1000;

        % Optimization diagnostics

        if k > 1

            MeanSolveTime(k) = ...
                mean(solveTime(idx,k))*1000;

            FallbackCycles(k) = ...
                sum(solverFallback(idx,k));

            PredictedViolations(k) = ...
                sum(outputViolation(idx,k)>1e-7);

        end

    end

    % Performance table

    Results = table( ...
        MeanVolume, ...
        Bias, ...
        AbsBias, ...
        SD, ...
        CV, ...
        MAE, ...
        RMSE, ...
        Compliance, ...
        OOS, ...
        CommandSD, ...
        DeltaU_SD, ...
        MaxDeltaU, ...
        MeanSolveTime, ...
        FallbackCycles, ...
        PredictedViolations, ...
        'RowNames',controllerNames);

    fprintf('\nController performance comparison: gamma = %.2f (L = %.2f)\n', params.gamma, L);

    disp(Results);

    % absolute bias reduction

    if AbsBias(1) > eps

        BiasReduction = ...
            (AbsBias(1)-AbsBias)/AbsBias(1)*100;

    else

        BiasReduction = NaN(nControllers,1);

    end

    disp(table(BiasReduction, ...
        'RowNames',controllerNames));

    % Store each independent experiment
    GammaSweep(iGamma).gamma = params.gamma;
    GammaSweep(iGamma).L = L;
    GammaSweep(iGamma).params = params;
    GammaSweep(iGamma).V = V;
    GammaSweep(iGamma).u = u;
    GammaSweep(iGamma).Vpred = Vpred;
    GammaSweep(iGamma).epsilon = epsilon;
    GammaSweep(iGamma).theta_history = theta_history;
    GammaSweep(iGamma).eta_history = eta_history;
    GammaSweep(iGamma).u_ILC_history = u_ILC_history;
    GammaSweep(iGamma).J_history = J_history;
    GammaSweep(iGamma).solveTime = solveTime;
    GammaSweep(iGamma).Results = Results;
    GammaSweep(iGamma).BiasReduction = BiasReduction;
    GammaSweep(iGamma).Uopt_history = Uopt_history;
    GammaSweep(iGamma).Vhorizon_history = Vhorizon_history;
    GammaSweep(iGamma).solverFallback = solverFallback;
    GammaSweep(iGamma).solverConverged = solverConverged;
    GammaSweep(iGamma).outputViolation = outputViolation;
end

% Remaining original plots use the last tracking weight (gamma = 0.1).

%% closed loop performance

colors = [
    0.55 0.55 0.55;
    0.85 0.33 0.10;
    0.00 0.45 0.74;
    0.47 0.67 0.19
];

figure;

subplot(2,1,1);

hold on;

% Cumulative absolute dosing bias comparison

biasCycles = (TW+1:N)';

biasVolumes = [GammaSweep(1).V(biasCycles,3), ...
               GammaSweep(1).V(biasCycles,4), ...
               GammaSweep(2).V(biasCycles,4)];

% Calculate cumulative absolute bias in microliters
CumulativeAbsBias = abs(bsxfun(@rdivide, ...
    cumsum(biasVolumes-Vtg,1), ...
    (1:numel(biasCycles))'))*1000;

plot(biasCycles,CumulativeAbsBias(:,1), ...
    'Color',[0 0.45 0.74],'LineWidth',1.5);

plot(biasCycles,CumulativeAbsBias(:,2), ...
    'Color',[0.85 0.33 0.10],'LineWidth',1.3);

plot(biasCycles,CumulativeAbsBias(:,3), ...
    'Color',[0.47 0.67 0.19],'LineWidth',1.5);

xlabel('Filling Cycle');
ylabel('Cumulative Absolute Dosing Bias (\muL)');

title('Effects of ILC Reference Tracking Weight on Absolute Dosing Bias');

legend('RLS-MPC', ...
       'ILC-RLS-MPC (\gamma = 1)', ...
       'ILC-RLS-MPC (\gamma = 0.1)', ...
       'Location','best');

xlim([TW+1 N]);
grid on;


subplot(2,1,2);
hold on;

% Compare the same RLS-MPC baseline with both ILC reference tracking weights.
h(1) = plot(1:N,GammaSweep(1).u(:,3), ...
    'Color',[0 0.45 0.74],'LineWidth',1.5);
h(2) = plot(1:N,GammaSweep(1).u(:,4), ...
    'Color',[0.85 0.33 0.10],'LineWidth',1.3);
h(3) = plot(1:N,GammaSweep(2).u(:,4), ...
    'Color',[0.47 0.67 0.19],'LineWidth',1.5);

yline(Vtg,'--k','Nominal Command','HandleVisibility','off');
yline(params.umin,':r','HandleVisibility','off');
yline(params.umax,':r','HandleVisibility','off');
xline(TW+0.5,'--k','HandleVisibility','off');
xlabel('Filling Cycle');
ylabel('Pump Command (mL)');
title('Effects of ILC Reference Tracking Weight on Optimized Pump Commands');
legend(h,{'RLS-MPC', ...
    sprintf('ILC-RLS-MPC (\\gamma = %g)',gamma_values(1)), ...
    sprintf('ILC-RLS-MPC (\\gamma = %g)',gamma_values(2))}, ...
    'Location','northwest');
xlim([1 N]);
% Zoom to the actual command range without clipping any trajectory.
commands = [GammaSweep(1).u(:,3),GammaSweep(1).u(:,4),GammaSweep(2).u(:,4)];
ylim([min(commands(:))-0.002,max(commands(:))+0.002]);
grid on;

savefig(gcf,'IL_MPC_gamma_comparison.fig');
print(gcf,'IL_MPC_gamma_comparison.png','-dpng','-r300');


%% Command increment variability over filling cycles

% Filling cycles after controller activation
cycles = (TW+1:N)';

% Extract pump command trajectories
commands = [
    GammaSweep(1).u(TW:N,3), ...
    GammaSweep(1).u(TW:N,4), ...
    GammaSweep(2).u(TW:N,4)
];

% Calculate consecutive command increments (microliters)
DeltaU = diff(commands,1,1)*1000;

% Moving standard deviation window
windowSize = 20;

% Calculate trailing moving standard deviation
MovingDeltaU_SD = movstd(DeltaU, ...
    [windowSize-1 0],0,1);

% Exclude incomplete initial windows
%MovingDeltaU_SD(1:windowSize-1,:) = NaN;

% Controller colors
colors_compare = [
    0.00 0.45 0.74;
    0.85 0.33 0.10;
    0.47 0.67 0.19
];

% Generate figure
figure('Color','w');
hold on;

h(1) = plot(cycles,MovingDeltaU_SD(:,1), ...
    'Color',colors_compare(1,:), ...
    'LineWidth',1.5);

h(2) = plot(cycles,MovingDeltaU_SD(:,2), ...
    'Color',colors_compare(2,:), ...
    'LineWidth',1.5);

h(3) = plot(cycles,MovingDeltaU_SD(:,3), ...
    'Color',colors_compare(3,:), ...
    'LineWidth',1.5);

xlabel('Filling Cycle');
ylabel('Command Increment SD (\muL)');

title('Effect of ILC Reference Tracking Weight on Command Variability');

legend(h, ...
    {'RLS-MPC', ...
     'ILC-RLS-MPC (\gamma = 1)', ...
     'ILC-RLS-MPC (\gamma = 0.1)'}, ...
    'Location','best');

xlim([TW+1 N]);

grid on;
box on;
hold off;

% Save figure
savefig(gcf,'IL_MPC_gamma_command_variability.fig');

print(gcf,'IL_MPC_gamma_command_variability.png', ...
    '-dpng','-r300');

%% save results

save('IL_MPC_gamma_comparison_results.mat', ...
    'GammaSweep', 'gamma_values', ...
    'biasCycles', 'CumulativeAbsBias', ...
    'V', ...
    'u', ...
    'Vpred', ...
    'epsilon', ...
    'theta_history', ...
    'eta_history', ...
    'u_ILC_history', ...
    'J_history', ...
    'solveTime', ...
    'Results', ...
    'params', ...
    'L', ...
    'rho', ...
    'P0', ...
    'dPlant', ...
    'w_sim', ...
    'Uopt_history', ...
    'Vhorizon_history');

writetable(Results, ...
    'IL_MPC_gamma_last_performance.csv', ...
    'WriteRowNames',true);

% Export performance for both tracking weights.
GammaResults = table();
for iGamma = 1:numel(gamma_values)
    T = GammaSweep(iGamma).Results;
    T.Controller = T.Properties.RowNames;
    T.Properties.RowNames = {};
    T.Gamma = repmat(gamma_values(iGamma),height(T),1);
    T.BiasReduction = GammaSweep(iGamma).BiasReduction;
    GammaResults = [GammaResults; T];
end
writetable(GammaResults,'IL_MPC_gamma_all_performance.csv');

%%

function [Vactual,x_history,Vunc] = ...
    Pump_plant(u_next,x_history,betaPlant,Vtg,w,dPlant)

    % AR regressor
    phi = [1; x_history(:)];

    % Generate dynamic dispensing fluctuation
    x_next = phi'*betaPlant + w;

    % Include calibration-specific bias
    Vunc = Vtg + dPlant + x_next;

    % Response to pump command
    Vactual = (u_next/Vtg)*Vunc;

    % Update internal plant history
    x_history = [x_next; x_history(1:end-1)];

end

function [theta,P,epsilon] = ...
    RLS_update(theta,P,phi,Vactual,rho)

    % Predict delivered volume
    Vpred = phi'*theta;

    % Prediction error
    epsilon = Vactual-Vpred;

    % RLS adaptation gain
    K = P*phi/(rho+phi'*P*phi);

    % Candidate parameter update
    theta_new = theta+K*epsilon;

    % Candidate covariance update

    P_new = (P-K*phi'*P)/rho;

    % Maintain covariance symmetry

    P_new = (P_new+P_new')/2;

    % Basic parameter plausibility safeguard

    if all(isfinite(theta_new)) && ...
       all(isfinite(P_new(:))) && ...
       abs(theta_new(1)) < 0.99 && ...
       theta_new(2) > 0.01

        theta = theta_new;

        P = P_new;

    end

end

function [F,G,C] = ...
    MPC_prediction(theta,Np,Nc)

    % Extract ARX parameters
    a = theta(1);
    b = theta(2);
    c = theta(3);

    % Initialize matrices
    F = zeros(Np,1);
    G = zeros(Np,Nc);
    C = zeros(Np,1);

    % Initialize recursive coefficients
    f = 1;
    g = zeros(1,Nc);
    offset = 0;

    % Multi-step prediction
    for i = 1:Np

        f = a*f;

        g = a*g;

        offset = a*offset+c;

        k = min(i,Nc);

        g(k) = g(k)+b;

        F(i) = f;

        G(i,:) = g;

        C(i) = offset;

    end

end


function [u_next,Vpred,Uopt,J,info] = ...
    IL_MPC_controller( ...
        Vj,u_prev,theta,Vtg,u_ILC,params)

    % Extract parameters
    Np = params.Np;
    Nc = params.Nc;

    wb = params.wb;
    wV = params.wV;
    lambda = params.lambda;
    gamma = params.gamma;

    umin = params.umin;
    umax = params.umax;

    du_max = params.du_max;

    Vmin = params.Vmin;
    Vmax = params.Vmax;

    % Construct prediction matrices
    [F,G,C] = ...
        MPC_prediction(theta,Np,Nc);

    % Free response
    Vfree = F*Vj+C;

    % Target reference

    R = Vtg*ones(Np,1);
    q = Vfree-R;

    % Output weighting matrix
    Q = (wV/Np)*eye(Np) ...
        +(wb/Np^2)*ones(Np,Np);

    % Command increment matrix
    D = eye(Nc) ...
        -diag(ones(Nc-1,1),-1);

    d = zeros(Nc,1);

    d(1) = u_prev;

    % ILC reference vector
    U_ILC = u_ILC*ones(Nc,1);

    % quadratic objective function
    H = 2*( ...
        G'*Q*G ...
        +lambda*(D'*D) ...
        +gamma*eye(Nc));

    f = 2*( ...
        G'*Q*q ...
        -lambda*D'*d ...
        -gamma*U_ILC);

    % actuator constraints
    I = eye(Nc);

    Aact = [
         I;
        -I;
         D;
        -D
    ];

    bact = [
         umax*ones(Nc,1);
        -umin*ones(Nc,1);
         du_max*ones(Nc,1)+d;
         du_max*ones(Nc,1)-d
    ];

    % predicted volume constraints
    Avol = [
         G;
        -G
    ];

    bvol = [
         Vmax*ones(Np,1)-Vfree;
        -Vmin*ones(Np,1)+Vfree
    ];

    % Combine constraints
    Aineq = [Aact;Avol];
    bineq = [bact;bvol];

    %% solve unconstrained optimization
    [Uopt,info] = ...
        QP_solver(H,f,Aineq,bineq,3000,1e-8);

    info.fallback = false;

    % Handle optimization failure

    if ~info.converged || ~info.feasible

        % Retry without predicted-volume constraints

        [Uopt,fallbackInfo] = ...
            QP_solver(H,f,Aact,bact,3000,1e-8);

        info.fallback = true;

        info.fallbackInfo = fallbackInfo;

        % hold previous command
        if ~fallbackInfo.converged || ...
           ~fallbackInfo.feasible

            Uopt = u_prev*ones(Nc,1);

        end

    end

    % Predicted volume horizon
    Vpred = Vfree+G*Uopt;

    % Apply first optimized command
    u_next = Uopt(1);

    % Calculate complete objective function

    E = Vpred-R;
    deltaU = D*Uopt-d;
    E_ILC = Uopt-U_ILC;
    J = E'*Q*E ...
        +lambda*(deltaU'*deltaU) ...
        +gamma*(E_ILC'*E_ILC);

    % Final constraint diagnostics
    info.outputViolation = max([
        0;
        Vpred-Vmax;
        Vmin-Vpred
    ]);

    info.actuatorViolation = max([
        0;
        Aact*Uopt-bact
    ]);

end

function [U,info] = ...
    QP_solver(H,f,A,b,maxIter,tol)

    % Ensure symmetric Hessian
    H = (H+H')/2;

    % Check positive definiteness
    [~,flag] = chol(H);
    if flag ~= 0
        error('QP Hessian must be positive definite.');

    end

    % Unconstrained optimal solution
    U0 = -(H\f);

    % Initialize solver information
    info.converged = false;
    info.feasible = false;
    info.iterations = 0;

    % Check unconstrained solution

    if all(A*U0-b <= tol)

        U = U0;

        info.converged = true;
        info.feasible = true;

        info.maxViolation = max([0;A*U-b]);

        info.objective = 0.5*U'*H*U+f'*U;

        return;

    end

    % Construct dual optimization problem

    W = H\A';

    M = A*W;

    M = (M+M')/2;

    q = b-A*U0;

    % Initialize Lagrange multipliers

    m = size(A,1);
    mu = zeros(m,1);

    % Dual coordinate descent

    for iter = 1:maxIter

        for i = 1:m

            if M(i,i) > 1e-14

                gradient_i = M(i,:)*mu+q(i);

                mu(i) = max( ...
                    0, ...
                    mu(i)-gradient_i/M(i,i));

            end

        end

        % Recover primal solution

        U = U0-W*mu;

        % Check primal feasibility

        violation = max([0;A*U-b]);

        % Check dual optimality

        dualGradient = M*mu+q;

        projectedResidual = ...
            mu-max(0,mu-dualGradient);

        % Convergence criteria

        if violation <= tol && ...
           norm(projectedResidual,Inf) <= tol

            info.converged = true;

            break;

        end

    end

    % Final solution
    U = U0-W*mu;

    % Final diagnostics
    info.iterations = iter;

    info.maxViolation = max([0;A*U-b]);

    info.feasible = ...
        info.maxViolation <= 1e-7;

    info.objective = ...
        0.5*U'*H*U+f'*U;

end