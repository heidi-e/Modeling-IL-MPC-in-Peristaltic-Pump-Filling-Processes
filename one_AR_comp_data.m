%% Heidi Eren
% hce2108
% Final Project
% part 1 

clear; clc; close all;
%% preview AR-ADCS model from paper

data = readtable('p10-1.2ml.csv', ...
    'VariableNamingRule','preserve');

% Extract commanded volume
u = data.("Set volume");

% Extract measured weight in grams
m = data.("Actual weight");

% Convert weight to volume
rho = 1; % Assumed fluid density (g/mL)
V = m/rho;

% Extract model prediction
prediction = string(data.("Prediction"));

% Remove square brackets
prediction = erase(prediction, ["[", "]"]);

% Convert strings to numerical values
prediction = str2double(prediction);

% Identify calibration boundaries
boundary = (m == -1);

% Replace invalid measurements
u(boundary) = NaN;
V(boundary) = NaN;
prediction(prediction == -1) = NaN;

Vtarget = 1.2;

% Plot data
figure;

subplot(3,1,1)
plot(u)
yline(Vtarget,'--r')
ylabel('Set Volume (mL)')
title('Commanded Fill Volume')
grid on

subplot(3,1,2)
plot(V)
yline(Vtarget,'--r')
ylabel('Delivered Volume (mL)')
title('Measured Fill Volume')
grid on

subplot(3,1,3)
plot(prediction)
yline(Vtarget,'--r')
ylabel('Prediction (mL)')
xlabel('Filling Cycle')
title('Existing AR Model Output')
grid on


%% replicate AR model and validate against data
clear;
clc;
close all;

data = readtable('p10-1.2ml.csv', ...
    'VariableNamingRule','preserve');

Vtarget = 1.2;
rho = 1;
p = 10;       % AR model order
TW = 100;     % Training window

u = data.("Set volume");
m = data.("Actual weight");

V = m/rho;

pred_original = string(data.("Prediction"));
pred_original = erase(pred_original, ["[", "]"]);
pred_original = str2double(pred_original);

% Identify initialization markers
markers = find(m == -1);

% Remove invalid values
V(m == -1) = NaN;
u(m == -1) = NaN;
pred_original(pred_original == -1) = NaN;

N = length(V);

u_reconstructed = NaN(N,1);

for j = 1:N-1

    if isfinite(pred_original(j)) && ...
            isfinite(V(j+1)) && pred_original(j) > 0

        u_reconstructed(j+1) = ...
            Vtarget^2/pred_original(j);

    end
end

valid = isfinite(u_reconstructed) & isfinite(u);

RMSE_command = sqrt(mean( ...
    (u(valid)-u_reconstructed(valid)).^2));

fprintf('Command RMSE: %.10f mL\n', RMSE_command);

figure;

plot(u,'b','LineWidth',1.5)
hold on
plot(u_reconstructed,'--r')
yline(Vtarget,'--k')

legend('Original ADCS Command', ...
       'Reconstructed ADCS Command', ...
       'Target Volume')

xlabel('Filling Cycle')
ylabel('Commanded Volume (mL)')
title('Validation of ADCS Compensation Equation')

xlim([1 301])
grid on

%% replicate ADCS compensation 
% compare with existing data

pred_AR = NaN(N,1);
u_AR = NaN(N,1);

for s = 1:length(markers)

    startIdx = markers(s)+1;

    if s < length(markers)
        endIdx = markers(s+1)-1;
    else
        endIdx = N;
    end

    % Extract individual calibration sequence
    Vseq = V(startIdx:endIdx);

    % First 100 commands are uncompensated
    nInitial = min(TW,length(Vseq));

    u_AR(startIdx:startIdx+nInitial-1) = Vtarget;

    for j = TW:length(Vseq)-1

        % Most recent 100 measured volumes
        window = Vseq(j-TW+1:j);

        % Regression matrix
        X = zeros(TW-p,p+1);

        % Training outputs
        Y = window(p+1:end);

        for k = 1:TW-p

            X(k,:) = [1, ...
                window(k+p-1:-1:k)'];

        end

        % Estimate AR coefficients
        beta = X\Y;

        % Most recent 10 measurements
        phi = [1, window(end:-1:end-p+1)'];

        % Predict next volume
        Vpred = phi*beta;

        % Convert local index to global index
        idx = startIdx+j-1;

        pred_AR(idx) = Vpred;

        % Calculate compensation command
        if Vpred > 0
            u_AR(idx+1) = Vtarget^2/Vpred;
        end

    end
end

%% compare ADCS compensation model with current data

figure;

subplot(3,1,1)

plot(u,'b')
hold on
plot(u_AR,'r')
yline(Vtarget,'k')

ylabel('Command (mL)')
title('Original vs Replicated ADCS Commands')
legend('Original','Replicated','Target')
xlim([1 301])
grid on

subplot(3,1,2)

plot(V,'b')
yline(Vtarget,'--k')

ylabel('Volume (mL)')
title('Recorded Delivered Volume')
xlim([1 301])
grid on

subplot(3,1,3)

plot(pred_original,'b')
hold on
plot(pred_AR,'r')
yline(Vtarget,'k')

ylabel('Prediction (mL)')
xlabel('Filling Cycle')
title('Original vs Replicated AR Predictions')
legend('Original','Replicated','Target')
xlim([1 301])
grid on


%%

clear;
clc;
close all;

%% Load core dataset

data = readtable('1.2 ml.csv', ...
    'VariableNamingRule','preserve');

%% Experimental parameters

Vtg = 1.2;              % Target volume (mL)
density = 1;            % Water density (g/mL)

Vmin = 0.98*Vtg;
Vmax = 1.02*Vtg;
