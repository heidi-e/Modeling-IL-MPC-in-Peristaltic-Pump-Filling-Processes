%% Heidi Eren
% hce2108
% AR-ADCS Model Replicating 2023 Paper's Example
% part 2


function [Vset,Vc] = ADCS_controller(Vtg,Vp)

    % Volume compensation
    Vc = (Vtg/Vp)*(Vtg-Vp);

    % Adjusted pump command
    Vset = Vtg + Vc;

end

function [Vp,beta] = ARIMA_model(window,p)

    window = window(:);
    TW = length(window);

    % Construct regression matrix
    X = zeros(TW-p,p+1);

    % Training outputs
    Y = window(p+1:end);

    for k = 1:TW-p

        X(k,:) = [1, ...
            window(k+p-1:-1:k)'];

    end

    % Estimate AR coefficients
    beta = X\Y;

    % Construct prediction regressor
    phi = [1,window(end:-1:end-p+1)'];

    % Forecast next dispensed volume
    Vp = phi*beta;

end


function [Vp,beta] = ARIMA_YW(window,p)

    window = window(:);
    TW = length(window);

    % Estimate process mean
    mu = mean(window);

    % Center the data
    x = window - mu;

    % Estimate autocovariances
    r = zeros(p+1,1);

    for k = 0:p

        r(k+1) = sum(x(1:TW-k).*x(1+k:TW))/TW;

    end

    % Construct Yule-Walker matrix
    R = toeplitz(r(1:p));

    % Estimate AR coefficients
    a = R\r(2:p+1);

    % Calculate intercept
    c = mu*(1-sum(a));

    % Store parameters
    beta = [c; a];

    % Forecast next volume
    phi = [1; window(end:-1:end-p+1)];

    Vp = phi'*beta;

end

function [Vp,beta] = ARIMA_trend(window,p)

    window = window(:);
    TW = length(window);

    % Intercept + time trend + AR coefficients
    X = zeros(TW-p,p+2);

    Y = window(p+1:end);

    for k = 1:TW-p

        % Normalized time
        t = (k+p)/TW;

        X(k,:) = [1,t, ...
            window(k+p-1:-1:k)'];

    end

    % Estimate parameters
    beta = X\Y;

    % Next time step
    t_next = (TW+1)/TW;

    % Prediction regressor
    phi = [1,t_next, ...
           window(end:-1:end-p+1)'];

    % Forecast
    Vp = phi*beta;

end


%%


data = readtable('p10-1.2ml.csv', ...
    'VariableNamingRule','preserve');

Vtg = 1.2;
p = 10;
TW = 100;
rho = 1;

% Original commanded and delivered volumes
Vset_original = data.("Set volume");
m = data.("Actual weight");
Vd = m/rho;

% Original AR model predictions
Vp_original = string(data.("Prediction"));
Vp_original = erase(Vp_original, ["[", "]"]);
Vp_original = str2double(Vp_original);

% Identify calibration markers
markers = find(m == -1);

% Remove invalid measurements
Vd(m == -1) = NaN;
Vset_original(m == -1) = NaN;
Vp_original(Vp_original == -1) = NaN;

N = length(Vd);

% Initialize replicated model outputs
Vp_new = NaN(N,1);
Vset_new = NaN(N,1);
Vc_new = NaN(N,1);

% Estimate uncompensated delivered volume
%Vunc = Vd .* (Vtg ./ Vset_original);

% Loop through each calibration sequence
for s = 1:length(markers)

    startIdx = markers(s) + 1;

    if s < length(markers)
        endIdx = markers(s+1) - 1;
    else
        endIdx = N;
    end

    % Extract sequence
    Vseq = Vd(startIdx:endIdx);

    n = length(Vseq);

    % Initialize first 100 uncompensated doses
    nInitial = min(TW,n);

    Vset_new(startIdx:startIdx+nInitial-1) = Vtg;
    Vc_new(startIdx:startIdx+nInitial-1) = 0;

    % Moving training window
    for j = TW:n-1

        % Extract most recent 100 doses
        window = Vseq(j-TW+1:j);

        % Forecast next dispensing volume
        Vp = ARIMA_trend(window,p);

        % Convert local index to global index
        idx = startIdx+j-1;

        % Store prediction
        Vp_new(idx) = Vp;

        % Calculate next commanded volume
        [Vset_new(idx+1),Vc_new(idx+1)] = ...
            ADCS_controller(Vtg,Vp);

    end
end




%% plot ADCS models and compare between the given and my version

figure;

% Commanded fill volume
subplot(3,1,1)

plot(Vset_original,'b')
hold on
plot(Vset_new,'--r','LineWidth',1.2)
yline(Vtg,'--k')

ylabel('Set Volume (mL)')
title('Original vs Replicated Commanded Fill Volume')
legend('Original ADCS','Replicated ADCS','Target')
grid on

% Measured fill volume
subplot(3,1,2)

plot(Vd,'b')
hold on
yline(Vtg,'--k')

ylabel('Delivered Volume (mL)')
title('Recorded Measured Fill Volume')
legend('Measured Volume','Target')
grid on

% AR model predictions
subplot(3,1,3)

plot(Vp_original,'b')
hold on
plot(Vp_new,'--r','LineWidth',1.2)
yline(Vtg,'--k')

ylabel('Prediction (mL)')
xlabel('Filling Cycle')
title('Original AR vs Replicated ARIMA Model')
legend('Original AR','Replicated ARIMA','Target')
grid on

sgtitle('Comparison of Original and Replicated ADCS')

%% zoom into first 300 cycles
% comparing ADCS models of the data and my version

idx = markers(1)+1:markers(2)-1;
dose = 1:length(idx);

figure;

subplot(2,1,1)

plot(dose,Vset_original(idx),'b','LineWidth',1.2)
hold on
plot(dose,Vset_new(idx),'r','LineWidth',1.2)

yline(Vtg,'--k')
xline(100.5,'--k','Compensation Phase')

ylabel('Commanded Volume (mL)')
title('Command Comparison: First Calibration Sequence')
legend('Original','Replicated','Target')
grid on

subplot(2,1,2)

plot(dose,Vp_original(idx),'b','LineWidth',1.2)
hold on
plot(dose,Vp_new(idx),'r','LineWidth',1.2)

yline(Vtg,'--k')
xline(100.5,'--k','Compensation Phase')

ylabel('Predicted Volume (mL)')
xlabel('Filling Cycle')
title('Prediction Comparison: First Calibration Sequence')
legend('Original','Replicated','Target')
grid on

%% evaluate errors between the two models

e_prediction = Vp_original - Vp_new;
e_command = Vset_original - Vset_new;

figure;

subplot(2,1,1)

plot(e_prediction*1000)
yline(0,'--k')

ylabel('Prediction Error (\muL)')
title('AR Model Reconstruction Error')
grid on

subplot(2,1,2)

plot(e_command*1000)
yline(0,'--k')

ylabel('Command Error (\muL)')
xlabel('Filling Cycle')
title('ADCS Command Reconstruction Error')
grid on


%% evaluate performance errors

% AR-ADCS Reconstruction Performance

% Identify valid predictions
valid_pred = isfinite(Vp_original) & isfinite(Vp_new);

% Identify active compensation phase
active = [false; isfinite(Vp_original(1:end-1))];

% Identify valid commands during active compensation
valid_cmd = isfinite(Vset_original) & ...
            isfinite(Vset_new) & active;

% Reconstruction errors (convert mL to uL)
ep = (Vp_original(valid_pred) - ...
      Vp_new(valid_pred))*1000;

eu = (Vset_original(valid_cmd) - ...
      Vset_new(valid_cmd))*1000;

% Prediction Metrics

MAE_pred = mean(abs(ep));
RMSE_pred = sqrt(mean(ep.^2));
Bias_pred = mean(ep);

% Command Metrics
MAE_cmd = mean(abs(eu));
RMSE_cmd = sqrt(mean(eu.^2));

% Display Results

fprintf('Prediction MAE:  %.4f uL\n', MAE_pred);
fprintf('Prediction RMSE: %.4f uL\n', RMSE_pred);
fprintf('Prediction Bias: %.4f uL\n', Bias_pred);

fprintf('Command MAE:     %.4f uL\n', MAE_cmd);
fprintf('Command RMSE:    %.4f uL\n', RMSE_cmd);



