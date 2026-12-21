%% Heidi Eren
% hce2108
% RLS-ARX model implementation
load('ARX_initial_parameters.mat')



function [theta,P,epsilon,K] = ...
    RLS_update(theta,P,phi,Vactual,rho)

    % Predict delivered volume
    Vpred = phi'*theta;

    % Prediction error
    epsilon = Vactual - Vpred;

    % Calculate RLS gain
    K = (P*phi)/(rho + phi'*P*phi);

    % Update parameter estimates
    theta = theta + K*epsilon;

    % Update covariance matrix
    P = (P - K*phi'*P)/rho;

    % Maintain numerical symmetry
    P = (P + P')/2;

end

%% Recursive Least Squares Initialization

% extract initial parameters (from five training sequences)
theta = theta0;

% set forgetting factor
rho_RLS = 0.99;

% define initial covariance matrix
P = diag([1, 0.01, 10]);

% Number of validation measurements
nVal = length(V_val);

% Store adaptive predictions
Vhat_RLS = NaN(nVal,1);

% Store prediction errors
e_RLS = NaN(nVal,1);

% Store parameter evolution
theta_history = NaN(3,nVal);

theta_history(:,1) = theta0;

%% Online RLS Parameter Estimation

for j = 1:nVal-1

    % Previous measured volume and next command
    phi = [V_val(j);
           u_val(j+1);
           1];

    % Predict next delivered volume BEFORE updating
    Vhat_RLS(j+1) = phi'*theta;

    % Receive actual delivered volume
    Vactual = V_val(j+1);

    % Update parameters using RLS
    [theta,P,epsilon,K] = ...
        RLS_update(theta,P,phi,Vactual,rho_RLS);

    % Store prediction error
    e_RLS(j+1) = epsilon;

    % Store updated parameters
    theta_history(:,j+1) = theta;

end

% print estimated parameters
fprintf('\nFinal RLS Parameters:\n');
fprintf('a = %.6f\n',theta(1));
fprintf('b = %.6f\n',theta(2));
fprintf('c = %.6f\n',theta(3));
save('ARX_final_parameters.mat','theta');
%% Compare Fixed ARX and Adaptive ARX

figure;

subplot(2,1,1);

plot(1:nVal,V_val,'b');
hold on;

plot(2:nVal,Vhat_val,'--r','LineWidth',1.2);

plot(1:nVal,Vhat_RLS,'g','LineWidth',1.2);

yline(Vtg,'--k','Target');
xline(100.5,'--k','Compensation Phase');

xlabel('Filling Cycle');
ylabel('Volume (mL)');
title('Fixed ARX vs Adaptive ARX');

legend('Actual Volume', ...
       'Fixed ARX', ...
       'Adaptive ARX (RLS)');

grid on;

subplot(2,1,2);

plot(2:nVal,e_val*1000,'r');
hold on;

plot(1:nVal,e_RLS*1000,'g');

yline(0,'--k');
xline(100.5,'--k');

xlabel('Filling Cycle');
ylabel('Prediction Error (\muL)');
title('Prediction Error Comparison');

legend('Fixed ARX','Adaptive ARX');

grid on;

%% Parameter Evolution

figure;

subplot(3,1,1);

plot(theta_history(1,:),'b','LineWidth',1.2);
hold on;
yline(theta0(1),'--k','Initial');
ylabel('a');
title('Online ARX Parameter Estimation');
grid on;

subplot(3,1,2);

plot(theta_history(2,:),'b','LineWidth',1.2);
hold on;
yline(theta0(2),'--k','Initial');
ylabel('b');
grid on;

subplot(3,1,3);

plot(theta_history(3,:),'b','LineWidth',1.2);
hold on;
yline(theta0(3),'--k','Initial');
ylabel('c');
xlabel('Filling Cycle');
grid on;

%% Fixed ARX vs Adaptive ARX Metrics

% Align both error vectors
ef = e_val(:);
er = e_RLS(2:end);

% Compare identical valid samples
valid = isfinite(ef) & isfinite(er);

ef = ef(valid)*1000;
er = er(valid)*1000;

Model = ["Fixed ARX";
         "Adaptive ARX (RLS)"];

MAE = [mean(abs(ef));
       mean(abs(er))];

RMSE = [sqrt(mean(ef.^2));
        sqrt(mean(er.^2))];

Bias = [mean(ef);
        mean(er)];

Results = table(Model,MAE,RMSE,Bias, ...
    'VariableNames', ...
    {'Model','MAE_uL','RMSE_uL','Bias_uL'});

disp(Results);

%% Fixed ARX vs Adaptive ARX Metrics

% Align both error vectors
ef = e_val(:);
er = e_RLS(2:end);

% Compare identical valid samples
valid = isfinite(ef) & isfinite(er);

ef = ef(valid)*1000;
er = er(valid)*1000;

Model = ["Fixed ARX";
         "Adaptive ARX (RLS)"];

MAE = [mean(abs(ef));
       mean(abs(er))];

RMSE = [sqrt(mean(ef.^2));
        sqrt(mean(er.^2))];

Bias = [mean(ef);
        mean(er)];

Results = table(Model,MAE,RMSE,Bias, ...
    'VariableNames', ...
    {'Model','MAE_uL','RMSE_uL','Bias_uL'});

disp(Results);

rho_values = [0.95 0.98 0.99 0.995 1.0];

MAE_rho = zeros(length(rho_values),1);
RMSE_rho = zeros(length(rho_values),1);
Bias_rho = zeros(length(rho_values),1);

for k = 1:length(rho_values)

    rho_RLS = rho_values(k);

    % Reset initial conditions for fair comparison
    theta = theta0;
    P = 100*eye(3);

    errors = NaN(nVal-1,1);

    for j = 1:nVal-1

        phi = [V_val(j);
               u_val(j+1);
               1];

        Vactual = V_val(j+1);

        [theta,P,epsilon] = ...
            RLS_update(theta,P,phi,Vactual,rho_RLS);

        errors(j) = epsilon;

    end

    MAE_rho(k) = mean(abs(errors))*1000;
    RMSE_rho(k) = sqrt(mean(errors.^2))*1000;
    Bias_rho(k) = mean(errors)*1000;

end

Results_rho = table(rho_values', ...
    MAE_rho,RMSE_rho,Bias_rho, ...
    'VariableNames', ...
    {'ForgettingFactor','MAE_uL','RMSE_uL','Bias_uL'});

disp(Results_rho);

%% Steady-state gain evolution

Gss_history = theta_history(2,:) ./ ...
             (1-theta_history(1,:));

figure;

plot(Gss_history,'b','LineWidth',1.5);

yline(b0/(1-a0),'--k','Initial Gain');

xlabel('Filling Cycle');
ylabel('Steady-State Gain');
title('Online Estimated Steady-State Gain');

grid on;


%% RLS Validation Across Calibration Sequences

nSeq = length(markers);

rho_RLS = 0.95;

P0 = 100*eye(3);

MAE_fixed = NaN(nSeq,1);
MAE_RLS = NaN(nSeq,1);

RMSE_fixed = NaN(nSeq,1);
RMSE_RLS = NaN(nSeq,1);

Bias_fixed = NaN(nSeq,1);
Bias_RLS = NaN(nSeq,1);

min_b = NaN(nSeq,1);
max_abs_a = NaN(nSeq,1);

for s = 2:nSeq

    startIdx = markers(s)+1;

    if s < nSeq
        endIdx = markers(s+1)-1;
    else
        endIdx = length(V);
    end

    Vseq = V(startIdx:endIdx);
    useq = u(startIdx:endIdx);

    n = length(Vseq);

    if n < 2
        continue;
    end

    % Reset RLS for each sequence
    theta = theta0;
    P = P0;

    ef = NaN(n-1,1);
    er = NaN(n-1,1);

    theta_hist = NaN(3,n);
    theta_hist(:,1) = theta0;

    for j = 1:n-1

        phi = [Vseq(j);
               useq(j+1);
               1];

        Vactual = Vseq(j+1);

        % Fixed ARX prediction error
        ef(j) = Vactual - phi'*theta0;

        % Adaptive ARX prediction error and update
        [theta,P,epsilon] = ...
            RLS_update(theta,P,phi,Vactual,rho_RLS);

        er(j) = epsilon;

        theta_hist(:,j+1) = theta;

    end

    % Performance metrics
    MAE_fixed(s) = mean(abs(ef))*1000;
    MAE_RLS(s) = mean(abs(er))*1000;

    RMSE_fixed(s) = sqrt(mean(ef.^2))*1000;
    RMSE_RLS(s) = sqrt(mean(er.^2))*1000;

    Bias_fixed(s) = mean(ef)*1000;
    Bias_RLS(s) = mean(er)*1000;

    % Parameter plausibility
    min_b(s) = min(theta_hist(2,:));
    max_abs_a(s) = max(abs(theta_hist(1,:)));

end

figure;

bar(2:nSeq,[RMSE_fixed(2:end), ...
            RMSE_RLS(2:end)]);

xlabel('Calibration Sequence');
ylabel('RMSE (\muL)');
title('Fixed vs Adaptive ARX Across Sequences');

legend('Fixed ARX','Adaptive ARX');
grid on;

%fprintf('Sequences with nonpositive b: %d\n', ...
    %sum(min_b(2:end) <= 0));

%fprintf('Sequences with unstable a: %d\n', ...
    %sum(max_abs_a(2:end) >= 1));

%% Overall Prediction Performance

valid = isfinite(RMSE_fixed) & isfinite(RMSE_RLS);

fixed = RMSE_fixed(valid);
adaptive = RMSE_RLS(valid);

mean_RMSE_fixed = mean(fixed);
mean_RMSE_RLS = mean(adaptive);

std_RMSE_fixed = std(fixed);
std_RMSE_RLS = std(adaptive);

improvement = (mean_RMSE_fixed - mean_RMSE_RLS) ...
               /mean_RMSE_fixed*100;

fprintf('Fixed ARX RMSE: %.3f +/- %.3f uL\n', ...
    mean_RMSE_fixed,std_RMSE_fixed);

fprintf('Adaptive ARX RMSE: %.3f +/- %.3f uL\n', ...
    mean_RMSE_RLS,std_RMSE_RLS);

fprintf('Overall RMSE improvement: %.2f %%\n', ...
    improvement);

fprintf('Sequences improved: %d/%d\n', ...
    sum(adaptive < fixed),length(fixed));

