%% Heidi Eren
% hce2108
% MPC objective

function [u_next,Vpred,J,feasible] = ...
    MPC_controller(Vj,u_prev,theta,Vtg,params)

    % Extract ARX parameters

    a = theta(1);
    b = theta(2);
    c = theta(3);

    % Extract MPC parameters

    wV = params.wV;
    lambda = params.lambda;

    umin = params.umin;
    umax = params.umax;

    du_max = params.du_max;

    Vmin = params.Vmin;
    Vmax = params.Vmax;

    % Unconstrained optimal command

    u_star = ...
        (wV*b*(Vtg-a*Vj-c) + lambda*u_prev) ...
        / (wV*b^2 + lambda);

    % Command and rate constraints

    lower = max(umin,u_prev-du_max);

    upper = min(umax,u_prev+du_max);

    % Predicted volume constraints

    if b > 1e-8

        lower_V = (Vmin-a*Vj-c)/b;

        upper_V = (Vmax-a*Vj-c)/b;

    elseif b < -1e-8

        lower_V = (Vmax-a*Vj-c)/b;

        upper_V = (Vmin-a*Vj-c)/b;

    else

        lower_V = -Inf;
        upper_V = Inf;

    end

    % Combined feasible region

    lower_total = max(lower,lower_V);

    upper_total = min(upper,upper_V);

    feasible = lower_total <= upper_total;

    if abs(b) <= 1e-8

        feasible = feasible && ...
            (a*Vj+c >= Vmin) && ...
            (a*Vj+c <= Vmax);

    end

    % Apply constraints

    if feasible

        u_next = min(max(u_star,lower_total), ...
                     upper_total);

    else

        % prioritize actuator constraints
        u_next = min(max(u_star,lower),upper);

    end

    % Predicted delivered volume

    Vpred = a*Vj + b*u_next + c;

    % Objective function

    J = wV*(Vpred-Vtg)^2 ...
        + lambda*(u_next-u_prev)^2;

end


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


%% Load independent plant

load('Independent_plant.mat');
load('ARX_final_parameters.mat');

%% Initial ARX parameters

theta0 = theta;

%% Simulation parameters

N = 300;

TW = 100;

Vtg = 1.2;

%% MPC parameters

params.wV = 1;

params.lambda = 0.1;

params.umin = 1.170;

params.umax = 1.230;

params.du_max = 0.005;

params.Vmin = 0.98*Vtg;

params.Vmax = 1.02*Vtg;

%% Calibration-specific plant bias

dPlant = -0.007350;

%% Generate disturbances

rng(42);

w_sim = residualPlant( ...
    randi(length(residualPlant),N,1));


%% Initialize arrays

V_MPC = NaN(N,1);

u_MPC = Vtg*ones(N,1);

Vpred_MPC = NaN(N,1);

J_MPC = NaN(N,1);

feasible_MPC = true(N,1);

%% Uncompensated baseline

V_baseline = NaN(N,1);

u_baseline = Vtg*ones(N,1);

%% Initialize plant histories

x_history_MPC = zeros(pPlant,1);

x_history_baseline = zeros(pPlant,1);

%% Initial uncompensated filling period

for j = 1:TW

    [V_MPC(j),x_history_MPC] = ...
        Pump_plant(Vtg, ...
                   x_history_MPC, ...
                   betaPlant, ...
                   Vtg, ...
                   w_sim(j), ...
                   dPlant);

    [V_baseline(j),x_history_baseline] = ...
        Pump_plant(Vtg, ...
                   x_history_baseline, ...
                   betaPlant, ...
                   Vtg, ...
                   w_sim(j), ...
                   dPlant);

end

%% Closed-loop MPC simulation

for j = TW:N-1

    % STEP 1: Calculate optimal pump command

    [u_MPC(j+1), ...
     Vpred_MPC(j+1), ...
     J_MPC(j+1), ...
     feasible_MPC(j+1)] = ...
        MPC_controller(V_MPC(j), ...
                       u_MPC(j), ...
                       theta0, ...
                       Vtg, ...
                       params);

    % STEP 2: Apply command to independent plant

    [V_MPC(j+1),x_history_MPC] = ...
        Pump_plant(u_MPC(j+1), ...
                   x_history_MPC, ...
                   betaPlant, ...
                   Vtg, ...
                   w_sim(j+1), ...
                   dPlant);

    % STEP 3: Simulate uncompensated baseline

    [V_baseline(j+1),x_history_baseline] = ...
        Pump_plant(Vtg, ...
                   x_history_baseline, ...
                   betaPlant, ...
                   Vtg, ...
                   w_sim(j+1), ...
                   dPlant);

end

%% visualize mpc performance
figure;

subplot(3,1,1);

plot(V_baseline,'Color',[0.6 0.6 0.6]);

hold on;

plot(V_MPC,'b','LineWidth',1.2);

yline(Vtg,'--k','Target');

yline(params.Vmin,':r');

yline(params.Vmax,':r');

xline(TW+0.5,'--k','MPC activated');

xlabel('Filling Cycle');

ylabel('Volume (mL)');

title('Uncompensated Filling vs Fixed MPC');

legend('Uncompensated','Fixed MPC');

grid on;


subplot(3,1,2);

plot(u_MPC,'b','LineWidth',1.2);

hold on;

yline(Vtg,'--k','Nominal Command');

yline(params.umin,':r');

yline(params.umax,':r');

xline(TW+0.5,'--k');

xlabel('Filling Cycle');

ylabel('Command (mL)');

title('Optimal Pump Command');

grid on;


subplot(3,1,3);

prediction_error = V_MPC-Vpred_MPC;

plot(prediction_error*1000,'b');

hold on;

yline(0,'--k');

xlabel('Filling Cycle');

ylabel('Prediction Error (\muL)');

title('ARX Prediction Error');

grid on;

%% dispensing volume distribution

idx = TW+1:N;

Vb = V_baseline(idx);

Vm = V_MPC(idx);

edges = linspace( ...
    min([Vb;Vm;Vtg])*1000, ...
    max([Vb;Vm;Vtg])*1000,31);

figure;

histogram(Vb*1000,edges, ...
    'Normalization','probability', ...
    'FaceAlpha',0.5);

hold on;

histogram(Vm*1000,edges, ...
    'Normalization','probability', ...
    'FaceAlpha',0.5);

xline(Vtg*1000,'--k','Target', ...
    'LineWidth',2);

xline(mean(Vb)*1000,'--b','Baseline Mean');

xline(mean(Vm)*1000,'--r','MPC Mean');

xlabel('Delivered Volume (\muL)');

ylabel('Probability');

title('Effect of MPC on Dispensing Distribution');

legend('Uncompensated','Fixed MPC');

grid on;

%%

function metrics = Performance_metrics(V,u,Vtg,tol)

    % Tracking error

    e = V-Vtg;

    % Accuracy

    metrics.Mean = mean(V);

    metrics.Bias = mean(e)*1000;

    metrics.AbsBias = abs(mean(e))*1000;

    % Precision

    metrics.SD = std(V)*1000;

    metrics.CV = std(V)/mean(V)*100;

    % Overall tracking performance

    metrics.MAE = mean(abs(e))*1000;

    metrics.RMSE = sqrt(mean(e.^2))*1000;

    % Dose compliance

    metrics.WithinTolerance = ...
        mean(abs(e)<=tol)*100;

    metrics.OOS = ...
        mean(abs(e)>tol)*100;

    % Command variability

    du = diff(u);

    metrics.CommandSD = std(u)*1000;

    metrics.DeltaU_SD = std(du)*1000;

    metrics.MaxDeltaU = max(abs(du))*1000;

end

%%
%% Compare controller performance

idx = TW+1:N;

tol = 0.02*Vtg;

M_baseline = Performance_metrics( ...
    V_baseline(idx), ...
    u_baseline(idx), ...
    Vtg,tol);

M_MPC = Performance_metrics( ...
    V_MPC(idx), ...
    u_MPC(idx), ...
    Vtg,tol);

%% Create comparison table

Results = [
    struct2table(M_baseline);
    struct2table(M_MPC)
];

Results.Properties.RowNames = ...
    {'Uncompensated','Fixed MPC'};

disp(Results');

%% Bias reduction

BiasReduction = ...
    (M_baseline.AbsBias-M_MPC.AbsBias) ...
    / M_baseline.AbsBias*100;

fprintf('Absolute bias reduction: %.2f %%\n', ...
    BiasReduction);

fprintf('Infeasible MPC cycles: %d\n', ...
    sum(~feasible_MPC(idx)));

fprintf('Predicted volume violations: %d\n', ...
    sum(Vpred_MPC(idx)<params.Vmin | ...
        Vpred_MPC(idx)>params.Vmax));