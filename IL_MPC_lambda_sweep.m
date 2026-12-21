%% Heidi Eren
% hce2108
% ILC-MPC: evaluate lambda values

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
params.lambda = 5;         % Initial value (overridden during sweep)
params.gamma = 0.5;          % ILC reference tracking penalty

%% ILC parameters

L = 0.2;                   % Learning gain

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

%% Lambda sensitivity settings
lambda_values = [0.1 0.25 0.5 1 2 5 10];
selectedLambda = 5; % Detailed plots shown for this value
nLambda = numel(lambda_values);
assert(any(lambda_values == selectedLambda), ...
    'selectedLambda must be included in lambda_values.');
Sweep = struct([]);

for iLambda = 1:nLambda
    params.lambda = lambda_values(iLambda);
    fprintf('\nRunning lambda = %g (%d/%d)\n', ...
        params.lambda,iLambda,nLambda);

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

disp('controller performance comparison\n');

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



    % Store all controllers and trajectories for this lambda.
    Results.BiasReduction = BiasReduction;
    Sweep(iLambda).lambda = params.lambda;
    Sweep(iLambda).params = params;
    Sweep(iLambda).Results = Results;
    Sweep(iLambda).V = V;
    Sweep(iLambda).u = u;
    Sweep(iLambda).Vpred = Vpred;
    Sweep(iLambda).epsilon = epsilon;
    Sweep(iLambda).theta_history = theta_history;
    Sweep(iLambda).eta_history = eta_history;
    Sweep(iLambda).u_ILC_history = u_ILC_history;
    Sweep(iLambda).J_history = J_history;
    Sweep(iLambda).solveTime = solveTime;
    Sweep(iLambda).solverFallback = solverFallback;
    Sweep(iLambda).solverConverged = solverConverged;
    Sweep(iLambda).outputViolation = outputViolation;
    Sweep(iLambda).Uopt_history = Uopt_history;
    Sweep(iLambda).Vhorizon_history = Vhorizon_history;
end

%% Combine performance tables across all lambda values
AllResults = table();
for iLambda = 1:nLambda
    T = Sweep(iLambda).Results;
    T.Controller = T.Properties.RowNames;
    T.Properties.RowNames = {};
    T.Lambda = repmat(lambda_values(iLambda),height(T),1);
    T = movevars(T,{'Lambda','Controller'},'Before',1);
    if iLambda == 1
        AllResults = T;
    else
        AllResults = [AllResults; T];
    end
end
LambdaResults = AllResults(strcmp(AllResults.Controller,'IL-MPC'),:);
disp('IL-MPC lambda sensitivity results:');
disp(LambdaResults);

%% Plot lambda sensitivity (IL-MPC)
figSweep = figure('Name','Lambda sensitivity','Color','w', ...
    'Position',[100 100 1100 700]);

metricFields = {'AbsBias','RMSE','MaxDeltaU','DeltaU_SD', ...
    'CommandSD','Compliance'};

metricLabels = {'Absolute bias (\muL)','RMSE (\muL)', ...
    'Maximum command change (\muL)', ...
    'Command increment SD (\muL)', ...
    'Command SD (\muL)','Compliance (%)'};

for m = 1:numel(metricFields)
    subplot(2,3,m);
    semilogx(LambdaResults.Lambda,LambdaResults.(metricFields{m}), ...
        'o-','LineWidth',1.6,'MarkerSize',6);
    xlabel('Command smoothness penalty (\lambda)');
    ylabel(metricLabels{m});
    title(metricLabels{m});
    set(gca,'XTick',lambda_values,'XTickLabel', ...
        arrayfun(@(x) sprintf('%g',x),lambda_values,'UniformOutput',false));
    grid on;
    if m == 6, ylim([0 105]); end
end
sgtitle(sprintf('IL-MPC sensitivity to lambda (L = %g, gamma = %g)', ...
    L,params.gamma));

%% Save sweep outputs before generating detailed figures
save('IL_MPC_lambda_sweep.mat','Sweep','AllResults','LambdaResults', ...
    'lambda_values','selectedLambda','L','rho','P0','theta0', ...
    'dPlant','w_sim','Vtg','N','TW','betaPlant','pPlant','controllerNames');
writetable(AllResults,'IL_MPC_lambda_all_controllers.csv');
writetable(LambdaResults,'IL_MPC_lambda_sensitivity.csv');
savefig(figSweep,'IL_MPC_lambda_sensitivity.fig');
print(figSweep,'IL_MPC_lambda_sensitivity.png','-dpng','-r300');


%% save results

save('IL_MPC_selected_lambda_results.mat', ...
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
    'IL_MPC_selected_lambda_performance.csv', ...
    'WriteRowNames',true);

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