%% Heidi Eren
% hce2108
% Plant Model

clear;
clc;
close all;

%% Load uncompensated experimental data

data = readtable('1.2 ml.csv', ...
    'VariableNamingRule','preserve');

Vtg = 1.2;

% Measured weight in grams
m = data{:,1};

% Convert mass to volume
density = 1; % g/mL, approximate water density

V = m/density;

% Identify calibration markers
markers = find(m == -99);

nSeq = length(markers);

fprintf('Number of calibration markers: %d\n',nSeq);

%% Split calibration sequences

nTrain = floor(0.6*nSeq);
nValidation = floor(0.2*nSeq);

trainSeq = 1:nTrain;

valSeq = nTrain+1:nTrain+nValidation;

testSeq = nTrain+nValidation+1:nSeq;

%% Identify independent AR plant

pPlant = 10;

Xplant = [];
Yplant = [];

sequenceMeans = NaN(nSeq,1);

for s = trainSeq

    startIdx = markers(s)+1;

    if s < nSeq
        endIdx = markers(s+1)-1;
    else
        endIdx = length(V);
    end

    Vseq = V(startIdx:endIdx);

    n = length(Vseq);

    if n <= pPlant || any(~isfinite(Vseq))
        continue;
    end

    % Calculate sequence-specific mean
    mu_s = mean(Vseq);

    sequenceMeans(s) = mu_s;

    % Center around sequence mean
    xseq = Vseq - mu_s;

    for j = pPlant:n-1

        % Remove intercept from regressor
        phi = xseq(j:-1:j-pPlant+1)';

        Xplant = [Xplant; phi];
        Yplant = [Yplant; xseq(j+1)];

    end

end

% Estimate AR parameters

aPlant = Xplant\Yplant;

% Set AR intercept to zero
cPlant = 0;

betaPlant = [cPlant; aPlant];

% Estimate residual disturbances

YhatPlant = Xplant*aPlant;
residualPlant = Yplant - YhatPlant;
residualPlant = residualPlant - mean(residualPlant);

sigmaPlant = std(residualPlant);

% Characterize calibration-specific biases

biasPlant = sequenceMeans(trainSeq) - Vtg;

biasPlant = biasPlant(isfinite(biasPlant));

fprintf('Mean calibration bias: %.4f uL\n', ...
    mean(biasPlant)*1000);

fprintf('Calibration bias SD: %.4f uL\n', ...
    std(biasPlant)*1000);

fprintf('Residual disturbance SD: %.4f uL\n', ...
    sigmaPlant*1000);




%% Check plant model stability

plantPoles = roots([1; -aPlant]);

disp('Plant poles:');
disp(plantPoles);

maxPole = max(abs(plantPoles));

fprintf('Maximum pole magnitude: %.6f\n',maxPole);

if maxPole < 1
    disp('Independent AR plant is stable.');
else
    error('AR plant is unstable. Revise model identification.');
end

%% plot on unit circle
figure;

t = linspace(0,2*pi,300);

plot(cos(t),sin(t),'--k');
hold on;

plot(real(plantPoles),imag(plantPoles), ...
    'rx','MarkerSize',10,'LineWidth',2);

axis equal;
grid on;

xlabel('Real Axis');
ylabel('Imaginary Axis');
title('Independent AR Plant Stability');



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


%% Validate simulated plant

s = valSeq(1);

startIdx = markers(s)+1;

if s < nSeq
    endIdx = markers(s+1)-1;
else
    endIdx = length(V);
end

V_exp = V(startIdx:endIdx);

N = length(V_exp);

%% Initial characterization period

TW = 100;

assert(N > TW && TW >= pPlant, ...
    'Validation sequence is too short.');

% Estimate operating point
mu_val = mean(V_exp(1:TW));

% Estimate calibration-specific bias
dPlant = mu_val - Vtg;

% Center history around estimated operating point
x_history = V_exp(TW:-1:TW-pPlant+1) - mu_val;

% Initialize simulation

V_sim = NaN(N,1);

u_sim = Vtg*ones(N,1);

rng(42);

w_sim = residualPlant( ...
    randi(length(residualPlant),N,1));

%% Free-running simulation

for j = TW:N-1

    [V_sim(j+1),x_history] = ...
        Pump_plant(u_sim(j+1), ...
                   x_history, ...
                   betaPlant, ...
                   Vtg, ...
                   w_sim(j+1), ...
                   dPlant);

end

figure;

subplot(2,1,1);

plot(V_exp,'b');
hold on;

plot(V_sim,'--r');

yline(Vtg,'--k','Target');

xlabel('Filling Cycle');
ylabel('Volume (mL)');
title('Experimental vs Simulated Plant');

legend('Experimental','Simulated');
grid on;

subplot(2,1,2);

histogram(V_exp(pPlant+1:end)*1000, ...
    30,'Normalization','probability');

hold on;

histogram(V_sim(pPlant+1:end)*1000, ...
    30,'Normalization','probability');

xlabel('Delivered Volume (\muL)');
ylabel('Probability');
title('Dispensing Volume Distribution');

legend('Experimental','Simulated');
grid on;

%% Plant statistical validation
% Experimental vs simulated plant

Ve = V_exp(TW+1:end);
Vs = V_sim(TW+1:end);

figure;

subplot(2,1,1);

plot(V_exp,'b');
hold on;

plot(V_sim,'--r');

xline(TW+0.5,'--k','Simulation Start');

yline(Vtg,'--k','Target');

xlabel('Filling Cycle');
ylabel('Volume (mL)');
title('Experimental vs Simulated Plant');

legend('Experimental','Simulated');
grid on;

subplot(2,1,2);

% Use common histogram bins
edges = linspace(min([Ve;Vs])*1000, ...
                 max([Ve;Vs])*1000,31);

histogram(Ve*1000,edges, ...
    'Normalization','probability');

hold on;

histogram(Vs*1000,edges, ...
    'Normalization','probability');

xlabel('Delivered Volume (\muL)');
ylabel('Probability');

title('Dispensing Volume Distribution');

legend('Experimental','Simulated');
grid on;
%%
% Updated plant validation metrics

meanPlant = Vtg + dPlant;

fprintf('Estimated calibration bias: %.3f uL\n', ...
    dPlant*1000);

fprintf('Theoretical plant mean: %.6f mL\n', ...
    meanPlant);

fprintf('Experimental mean: %.6f mL\n', ...
    mean(Ve));

fprintf('Simulated mean: %.6f mL\n', ...
    mean(Vs));

fprintf('Mean discrepancy: %.3f uL\n', ...
    abs(mean(Vs)-mean(Ve))*1000);

fprintf('Experimental SD: %.3f uL\n', ...
    std(Ve)*1000);

fprintf('Simulated SD: %.3f uL\n', ...
    std(Vs)*1000);

MeanError = abs(mean(Vs)-mean(Ve))*1000;

SD_exp = std(Ve)*1000;
SD_sim = std(Vs)*1000;

SD_ratio = SD_sim/SD_exp;

SD_error_pct = (SD_sim-SD_exp)/SD_exp*100;

RMSE_exp = sqrt(mean((Ve-Vtg).^2))*1000;

RMSE_sim = sqrt(mean((Vs-Vtg).^2))*1000;

Tolerance = 0.02*Vtg;

Compliance_exp = mean(abs(Ve-Vtg)<=Tolerance)*100;

Compliance_sim = mean(abs(Vs-Vtg)<=Tolerance)*100;


% Print Plant Validation Metrics

fprintf('\n===== Plant Validation Results =====\n');

fprintf('Mean discrepancy: %.3f uL\n', MeanError);

fprintf('\n--- Dispensing Variability ---\n');

fprintf('Experimental SD: %.3f uL\n', SD_exp);
fprintf('Simulated SD: %.3f uL\n', SD_sim);
fprintf('SD ratio: %.4f\n', SD_ratio);
fprintf('SD percentage error: %.2f %%\n', SD_error_pct);

fprintf('\n--- Dispensing Accuracy ---\n');

fprintf('Experimental RMSE: %.3f uL\n', RMSE_exp);
fprintf('Simulated RMSE: %.3f uL\n', RMSE_sim);

fprintf('\n--- Dose Compliance ---\n');

fprintf('Tolerance: +/- %.3f uL\n', Tolerance*1000);
fprintf('Experimental compliance: %.2f %%\n', Compliance_exp);
fprintf('Simulated compliance: %.2f %%\n', Compliance_sim);

fprintf('Experimental out-of-specification: %.2f %%\n', ...
    100-Compliance_exp);

fprintf('Simulated out-of-specification: %.2f %%\n', ...
    100-Compliance_sim);



%%
save('Independent_plant.mat', ...
     'betaPlant', ...
     'residualPlant', ...
     'sigmaPlant', ...
     'biasPlant', ...
     'pPlant', ...
     'Vtg');