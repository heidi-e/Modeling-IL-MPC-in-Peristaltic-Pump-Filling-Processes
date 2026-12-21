%% Heidi Eren
% hce2108
% ARX Model Implementation

clear; clc; close all;

%%
% Load experimental data

data = readtable('p10-1.2ml.csv', ...
    'VariableNamingRule','preserve');

Vtg = 1.2;
rho = 1;  % Assumed density (g/mL)

u = data.("Set volume");
m = data.("Actual weight");

% Convert measured weight to volume
V = m/rho;

% Identify calibration markers
markers = find(m == -1);

% Remove invalid measurements
V(m == -1) = NaN;
u(m == -1) = NaN;

N = length(V);

% Select training sequence

startIdx = markers(1)+1;
endIdx = markers(2)-1;

V_train = V(startIdx:endIdx);
u_train = u(startIdx:endIdx);

nTrain = length(V_train);

% build ARX regression matrix
X = [V_train(1:end-1), ...
     u_train(2:end), ...
     ones(nTrain-1,1)];

Y = V_train(2:end);

% estimate initial parameters
% ordinary least squares estimation

theta0 = X\Y;

a0 = theta0(1);
b0 = theta0(2);
c0 = theta0(3);

fprintf('Initial ARX Parameters:\n');
fprintf('a = %.6f\n',a0);
fprintf('b = %.6f\n',b0);
fprintf('c = %.6f\n',c0);


% check whether parameters are within reason

fprintf('Regression matrix rank: %d\n',rank(X));
fprintf('Condition number: %.4f\n',cond(X));

if abs(a0) < 1
    disp('Estimated fixed ARX model is stable.');
else
    disp('Estimated fixed ARX model is unstable.');
end

if b0 > 0
    disp('Positive input-output relationship.');
else
    disp('Warning: Nonpositive input gain.');
end

Gss = b0/(1-a0);
fprintf('Steady-state gain: %.6f\n',Gss);



%% evaluate these parameters on training data
% training predictions

Vhat_train = X*theta0;

% Prediction error
e_train = Y - Vhat_train;

% Performance metrics in uL
MAE_train = mean(abs(e_train))*1000;
RMSE_train = sqrt(mean(e_train.^2))*1000;
Bias_train = mean(e_train)*1000;

fprintf('\nTraining Performance:\n');
fprintf('MAE: %.4f uL\n',MAE_train);
fprintf('RMSE: %.4f uL\n',RMSE_train);
fprintf('Bias: %.4f uL\n',Bias_train);

% Plot training results

figure;

subplot(2,1,1);

plot(2:nTrain,Y,'b');
hold on;

plot(2:nTrain,Vhat_train,'--r','LineWidth',1.2);

yline(Vtg,'--k','Target');
xline(100.5,'--k','Compensation Phase');

xlabel('Filling Cycle');
ylabel('Volume (mL)');
title('ARX Model Training Performance');

legend('Actual Volume','Predicted Volume');
grid on;

subplot(2,1,2);

plot(2:nTrain,e_train*1000);
yline(0,'--k');

xlabel('Filling Cycle');
ylabel('Prediction Error (\muL)');
title('ARX Training Prediction Error');
grid on;


%% Validation on second calibration sequence

startIdx = markers(2)+1;
endIdx = markers(3)-1;

V_val = V(startIdx:endIdx);
u_val = u(startIdx:endIdx);

nVal = length(V_val);

X_val = [V_val(1:end-1), ...
         u_val(2:end), ...
         ones(nVal-1,1)];

Y_val = V_val(2:end);

% Predict using previously estimated parameters
Vhat_val = X_val*theta0;

% Validation error
e_val = Y_val - Vhat_val;

MAE_val = mean(abs(e_val))*1000;
RMSE_val = sqrt(mean(e_val.^2))*1000;
Bias_val = mean(e_val)*1000;

fprintf('\nValidation Performance:\n');
fprintf('MAE: %.4f uL\n',MAE_val);
fprintf('RMSE: %.4f uL\n',RMSE_val);
fprintf('Bias: %.4f uL\n',Bias_val);

figure;

subplot(2,1,1);

plot(2:nVal,Y_val,'b');
hold on;

plot(2:nVal,Vhat_val,'--r','LineWidth',1.2);

yline(Vtg,'--k','Target');
xline(100.5,'--k','Compensation Phase');

xlabel('Filling Cycle');
ylabel('Volume (mL)');
title('ARX Model Validation Performance');

legend('Actual Volume','Predicted Volume');
grid on;

subplot(2,1,2);

plot(2:nVal,e_val*1000);
yline(0,'--k');

xlabel('Filling Cycle');
ylabel('Prediction Error (\muL)');
title('ARX Validation Prediction Error');
grid on;

save('ARX_initial_parameters.mat','theta0');

% %% ARX Training Using Five Calibration Sequences
% 
% % concatenates the five sequences 
% 
% nTrainSeq = 5;
% 
% % Initialize combined regression matrices
% X = [];
% Y = [];
% 
% for s = 1:nTrainSeq
% 
%     % Identify calibration sequence boundaries
%     startIdx = markers(s)+1;
%     endIdx = markers(s+1)-1;
% 
%     % Extract measured and commanded volumes
%     Vseq = V(startIdx:endIdx);
%     useq = u(startIdx:endIdx);
% 
%     n = length(Vseq);
% 
%     % Construct regression matrix for each sequence
%     Xseq = [Vseq(1:end-1), ...
%             useq(2:end), ...
%             ones(n-1,1)];
% 
%     Yseq = Vseq(2:end);
% 
%     % Append to combined training dataset
%     X = [X; Xseq];
%     Y = [Y; Yseq];
% 
% end
% 
% % Remove invalid observations
% valid = all(isfinite(X),2) & isfinite(Y);
% 
% X = X(valid,:);
% Y = Y(valid);
% 
% % Estimate initial ARX parameters
% 
% theta0 = X\Y;
% 
% a0 = theta0(1);
% b0 = theta0(2);
% c0 = theta0(3);
% 
% fprintf('Initial ARX Parameters:\n');
% fprintf('a = %.6f\n',a0);
% fprintf('b = %.6f\n',b0);
% fprintf('c = %.6f\n',c0);
% 
% fprintf('Number of training samples: %d\n',length(Y));
% fprintf('Regression matrix rank: %d\n',rank(X));
% fprintf('Condition number: %.4f\n',cond(X));
% fprintf('Steady-state gain: %.6f\n',b0/(1-a0));
% 
% % Training performance
% 
% Vhat_train = X*theta0;
% 
% e_train = Y - Vhat_train;
% 
% MAE_train = mean(abs(e_train))*1000;
% RMSE_train = sqrt(mean(e_train.^2))*1000;
% Bias_train = mean(e_train)*1000;
% 
% fprintf('\nTraining Performance:\n');
% fprintf('MAE: %.4f uL\n',MAE_train);
% fprintf('RMSE: %.4f uL\n',RMSE_train);
% fprintf('Bias: %.4f uL\n',Bias_train);
% 
% figure;
% 
% subplot(2,1,1);
% 
% plot(Y,'b');
% hold on;
% plot(Vhat_train,'--r','LineWidth',1.2);
% 
% yline(Vtg,'--k','Target');
% 
% xlabel('Training Sample');
% ylabel('Volume (mL)');
% title('ARX Training Performance - Five Sequences');
% 
% legend('Actual Volume','Predicted Volume');
% grid on;
% 
% subplot(2,1,2);
% 
% plot(e_train*1000);
% yline(0,'--k');
% 
% xlabel('Training Sample');
% ylabel('Prediction Error (\muL)');
% title('ARX Training Prediction Error');
% 
% grid on;
% 
% %% Evaluate on validation set on sixth calibration sequence
% 
% s = 6;
% 
% startIdx = markers(s)+1;
% endIdx = markers(s+1)-1;
% 
% V_val = V(startIdx:endIdx);
% u_val = u(startIdx:endIdx);
% 
% nVal = length(V_val);
% 
% % Construct validation regression matrix
% X_val = [V_val(1:end-1), ...
%          u_val(2:end), ...
%          ones(nVal-1,1)];
% 
% Y_val = V_val(2:end);
% 
% % Predict using parameters from first five sequences
% Vhat_val = X_val*theta0;
% 
% % Validation errors
% e_val = Y_val - Vhat_val;
% 
% MAE_val = mean(abs(e_val))*1000;
% RMSE_val = sqrt(mean(e_val.^2))*1000;
% Bias_val = mean(e_val)*1000;
% 
% fprintf('\nValidation Performance:\n');
% fprintf('MAE: %.4f uL\n',MAE_val);
% fprintf('RMSE: %.4f uL\n',RMSE_val);
% fprintf('Bias: %.4f uL\n',Bias_val);
% 
% save('ARX_initial_parameters.mat','theta0');