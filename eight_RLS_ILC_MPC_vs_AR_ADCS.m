%% Heidi Eren
% Complete AR-ADCS vs RLS-IL-MPC Model Performance Evaluation

clear; clc; close all;
load('Independent_plant.mat');
load('ARX_final_parameters.mat');
theta0=theta(:);
Vtg=1.2; N=300; TW=100; pADCS=10; TW_ADCS=100;
rho=0.995; P0=diag([1,0.01,10]);
L=0.05;
params=struct('Np',10,'Nc',5,'wb',10,'wV',1,'lambda',5, ...
    'gamma',0.1,'umin',1.170,'umax',1.230,'du_max',0.005, ...
    'Vmin',0.98*Vtg,'Vmax',1.02*Vtg);
% Reconstructed raw-history AR-ADCS; optional matched actuator limits.
% Set true for a separate matched-constraints experiment.
constrainADCS=false;
% Optional nominal-equivalent history (modified ADCS, not original baseline).
normalizeADCS=false;
baseBias=-0.007350; stepCycle=201; biasStep=-0.010;
window=20; biasTol=0.001; dwell=20; nSeeds=10;
labels={'RLS-ILC-MPC','AR-ADCS'};
conditions={'Nominal noise','Double noise','Bias step'};
colors=[0 0.45 0.74;0.85 0.33 0.10];
idx=(TW+1:N)';
Runs=struct([]); rows=cell(0,19);
for s=1:numel(conditions)
    d=baseBias*ones(N,1); scale=ones(N,1);
    if s==2, scale(TW+1:end)=2; end
    if s==3, d(stepCycle:end)=baseBias+biasStep; end
    for seed=1:nSeeds
        rng(41+seed);
        w=residualPlant(randi(numel(residualPlant),N,1));
        w=w(:).*scale;
        V=NaN(N,2); u=Vtg*ones(N,2); timing=NaN(N,2);
        x=zeros(pPlant,2); th=theta0; P=P0; eta=0;
        fallback=false(N,2); invalid=false(N,2);
        for j=1:N
            if j>TW
                tic;
                eta=eta+L*(Vtg-V(j-1,1));
                eta=min(max(eta,params.umin-Vtg),params.umax-Vtg);
                [u(j,1),~,~,~,info]=IL_MPC_controller( ...
                    V(j-1,1),u(j-1,1),th,Vtg,Vtg+eta,params);
                timing(j,1)=toc; fallback(j,1)=info.fallback;
                tic;
                ii=j-TW_ADCS:j-1;
                hist=V(ii,2);
                if normalizeADCS, hist=hist.*Vtg./u(ii,2); end
                Vp=AR_forecast(hist,pADCS);
                if isfinite(Vp) && Vp>0
                    cmd=Vtg^2/Vp;
                else
                    cmd=u(j-1,2); invalid(j,2)=true;
                end
                if constrainADCS
                    lo=max(params.umin,u(j-1,2)-params.du_max);
                    hi=min(params.umax,u(j-1,2)+params.du_max);
                    cmd=min(max(cmd,lo),hi);
                end
                u(j,2)=cmd; timing(j,2)=toc;
            end
            for k=1:2
                [V(j,k),x(:,k)]=Pump_plant(u(j,k),x(:,k), ...
                    betaPlant,Vtg,w(j),d(j));
            end
            if j>1
                [th,P]=RLS_update(th,P,[V(j-1,1);u(j,1);1],V(j,1),rho);
            end
        end
        E=V(idx,:)-Vtg; DU=diff(u(TW:N,:),1,1)*1000;
        count=(1:numel(idx))';
        cumRMSE=sqrt(bsxfun(@rdivide,cumsum(E.^2,1),count))*1000;
        cumBias=abs(bsxfun(@rdivide,cumsum(E,1),count))*1000;
        localBias=abs(movmean(E,[window-1 0],1))*1000;
        localSD=movstd(DU,[window-1 0],0,1);
        localBias(1:window-1,:)=NaN; localSD(1:window-1,:)=NaN;
        over=max(E,0)*1000; peakOver=cummax(over,1);
        Runs(s,seed).V=V; Runs(s,seed).u=u;
        Runs(s,seed).cumRMSE=cumRMSE; Runs(s,seed).cumBias=cumBias;
        Runs(s,seed).localBias=localBias; Runs(s,seed).localSD=localSD;
        Runs(s,seed).peakOver=peakOver; Runs(s,seed).w=w;
        Runs(s,seed).d=d; Runs(s,seed).timing=timing;
        for k=1:2
            % Convergence: first full trailing window within tolerance
            % followed by dwell consecutive qualifying windows.
            % For step recovery, use only post-step observations.
            conv=settle_cycles(E(:,k),window,biasTol,dwell);
            recovery=NaN;
            if s==3
                conv=settle_cycles(E(idx<stepCycle,k),window,biasTol,dwell);
                recovery=settle_cycles(E(idx>=stepCycle,k),window,biasTol,dwell);
            end
            uss=mean(u(end-window+1:end,k));
            rows(end+1,:)={conditions{s},seed,labels{k}, ...
                mean(E(:,k))*1000,abs(mean(E(:,k)))*1000, ...
                sqrt(mean(E(:,k).^2))*1000,mean(abs(E(:,k)))*1000, ...
                std(V(idx,k))*1000,max(over(:,k)), ...
                max(0,max(u(idx,k)-uss))*1000,conv,recovery, ...
                std(u(idx,k))*1000,std(DU(:,k)), ...
                100*mean(abs(E(:,k))<=0.02*Vtg), ...
                sum(u(idx,k)<params.umin-1e-7 | u(idx,k)>params.umax+1e-7), ...
                sum(abs(DU(:,k))>1000*params.du_max+1e-4), ...
                mean(timing(idx,k))*1000,sum(fallback(idx,k)|invalid(idx,k))};
        end
    end
    % Plot representative paired seed; all seeds retained in Runs and table.
    R=Runs(s,1);
    figure('Color','w','Position',[100 100 1100 850]);
    data={R.V(idx,:),R.u(idx,:),R.cumRMSE,R.cumBias,R.localBias,R.localSD,R.peakOver};
    titles={'Delivered volume','Pump commands','Cumulative RMS tracking error', ...
        'Cumulative absolute bias','Moving absolute bias','Moving command increment SD','Running peak overfill'};
    units={'mL','mL','\muL','\muL','\muL','\muL','\muL'};
    for p=1:7
        subplot(4,2,p); hold on;
        for k=1:2
            plot(idx,data{p}(:,k),'Color',colors(k,:),'LineWidth',1.3);
        end
        if p==1, yline(Vtg,'--k','HandleVisibility','off'); end
        if p==5, yline(biasTol*1000,':k','HandleVisibility','off'); end
        if s==3, xline(stepCycle,'--k','HandleVisibility','off'); end
        xlabel('Filling cycle'); ylabel(units{p}); title(titles{p});
        xlim([TW+1 N]); grid on;
        if p==1, legend(labels,'Location','best'); end
    end
    sgtitle([conditions{s},' | paired seed 1']);
    savefig(gcf,sprintf('Controller_comparison_%d.fig',s));
    print(gcf,sprintf('Controller_comparison_%d.png',s),'-dpng','-r300');
end
Results=cell2table(rows,'VariableNames',{'Condition','Seed','Controller', ...
    'Bias_uL','AbsBias_uL','RMSE_uL','MAE_uL','DoseSD_uL','Overshoot_uL', ...
    'CommandOvershoot_uL','ConvergenceCycles','RecoveryCycles','CommandSD_uL', ...
    'DeltaU_SD_uL','Compliance_pct','CommandViolations','RateViolations', ...
    'MeanTime_ms','FallbackOrInvalid'});
disp(Results);
% Mean and SD across paired runs; convergence failures retained as NaN.
Summary=groupsummary(Results,{'Condition','Controller'},{'mean','std'}, ...
    Results.Properties.VariableNames(4:end));
% Explicit convergence success counts (NaN means not observed).
Success=groupsummary(addvars(Results,~isnan(Results.ConvergenceCycles), ...
    ~isnan(Results.RecoveryCycles),'NewVariableNames',{'Converged','Recovered'}), ...
    {'Condition','Controller'},'sum',{'Converged','Recovered'});
disp(Summary); disp(Success);

%writetable(Results,'Controller_comparison_runs.csv');
%writetable(Summary,'Controller_comparison_summary.csv');
%writetable(Success,'Controller_comparison_convergence.csv');
save('Controller_comparison.mat','Runs','Results','Summary','Success', ...
    'params','L','conditions','labels','constrainADCS','normalizeADCS', ...
    'window','biasTol','dwell','stepCycle','biasStep');

%% Precision gain and RMSE performance comparison

% nConditions = numel(conditions);
% 
% % Initialize performance metrics
% AvgRMSE_MPC = zeros(nConditions,1);
% AvgRMSE_ADCS = zeros(nConditions,1);
% 
% SD_RMSE_MPC = zeros(nConditions,1);
% SD_RMSE_ADCS = zeros(nConditions,1);
% 
% AvgSD_MPC = zeros(nConditions,1);
% AvgSD_ADCS = zeros(nConditions,1);
% 
% SD_SD_MPC = zeros(nConditions,1);
% SD_SD_ADCS = zeros(nConditions,1);
% 
% PrecisionGain = NaN(nConditions,1);
% RMSEReduction = NaN(nConditions,1);
% 
% for s = 1:nConditions
% 
%     % Extract results for each operating condition
%     idxMPC = strcmp(Results.Condition,conditions{s}) & ...
%              strcmp(Results.Controller,'RLS-ILC-MPC');
% 
%     idxADCS = strcmp(Results.Condition,conditions{s}) & ...
%               strcmp(Results.Controller,'AR-ADCS');
% 
%     % Extract RMSE across all simulations
%     RMSE_MPC = Results.RMSE_uL(idxMPC);
%     RMSE_ADCS = Results.RMSE_uL(idxADCS);
% 
%     % Extract dosing standard deviations
%     DoseSD_MPC = Results.DoseSD_uL(idxMPC);
%     DoseSD_ADCS = Results.DoseSD_uL(idxADCS);
% 
%     % Average RMSE
%     AvgRMSE_MPC(s) = mean(RMSE_MPC);
%     AvgRMSE_ADCS(s) = mean(RMSE_ADCS);
% 
%     % Standard deviation of RMSE across simulations
%     SD_RMSE_MPC(s) = std(RMSE_MPC);
%     SD_RMSE_ADCS(s) = std(RMSE_ADCS);
% 
%     % Average dosing standard deviation
%     AvgSD_MPC(s) = mean(DoseSD_MPC);
%     AvgSD_ADCS(s) = mean(DoseSD_ADCS);
% 
%     % Variability in dosing SD across simulations
%     SD_SD_MPC(s) = std(DoseSD_MPC);
%     SD_SD_ADCS(s) = std(DoseSD_ADCS);
% 
%     % Precision gain relative to AR-ADCS
%     if AvgSD_ADCS(s) > 0
%         PrecisionGain(s) = ...
%             (AvgSD_ADCS(s)-AvgSD_MPC(s)) ...
%             /AvgSD_ADCS(s)*100;
%     end
% 
%     % RMSE reduction relative to AR-ADCS
%     if AvgRMSE_ADCS(s) > 0
%         RMSEReduction(s) = ...
%             (AvgRMSE_ADCS(s)-AvgRMSE_MPC(s)) ...
%             /AvgRMSE_ADCS(s)*100;
%     end
% 
% end

%% Generate performance comparison table
% 
% PerformanceComparison = table( ...
%     conditions(:), ...
%     AvgRMSE_MPC, ...
%     SD_RMSE_MPC, ...
%     AvgRMSE_ADCS, ...
%     SD_RMSE_ADCS, ...
%     AvgSD_MPC, ...
%     SD_SD_MPC, ...
%     AvgSD_ADCS, ...
%     SD_SD_ADCS, ...
%     PrecisionGain, ...
%     RMSEReduction, ...
%     'VariableNames',{ ...
%         'Condition', ...
%         'MPC_MeanRMSE_uL', ...
%         'MPC_SD_RMSE_uL', ...
%         'ADCS_MeanRMSE_uL', ...
%         'ADCS_SD_RMSE_uL', ...
%         'MPC_MeanDoseSD_uL', ...
%         'MPC_SD_DoseSD_uL', ...
%         'ADCS_MeanDoseSD_uL', ...
%         'ADCS_SD_DoseSD_uL', ...
%         'PrecisionGain_pct', ...
%         'RMSEReduction_pct'});
% 
% disp('Precision and tracking performance comparison');
% disp(PerformanceComparison);
% 
% % Export results
% writetable(PerformanceComparison, ...
%     'Controller_precision_comparison.csv');


%% Report-ready performance table

% ReportTable = table( ...
%     conditions(:), ...
%     compose('%.3f +/- %.3f',AvgRMSE_MPC,SD_RMSE_MPC), ...
%     compose('%.3f +/- %.3f',AvgRMSE_ADCS,SD_RMSE_ADCS), ...
%     compose('%.3f +/- %.3f',AvgSD_MPC,SD_SD_MPC), ...
%     compose('%.3f +/- %.3f',AvgSD_ADCS,SD_SD_ADCS), ...
%     round(PrecisionGain,2), ...
%     round(RMSEReduction,2), ...
%     'VariableNames',{ ...
%         'Condition', ...
%         'MPC_RMSE', ...
%         'ADCS_RMSE', ...
%         'MPC_DoseSD', ...
%         'ADCS_DoseSD', ...
%         'PrecisionGain_pct', ...
%         'RMSEReduction_pct'});
% 
% disp(ReportTable);

%writetable(ReportTable,'Controller_report_table.csv');
%%


function t=settle_cycles(e,M,tol,dwell)
    t=NaN;
    if numel(e)<M+dwell-1, return; end
    b=abs(movmean(e,[M-1 0]));
    for j=M:numel(e)-dwell+1
        if all(b(j:j+dwell-1)<=tol), t=j; return; end
    end
end

function Vp=AR_forecast(y,p)
    y=y(:); n=numel(y); X=ones(n-p,p+1);
    for i=1:n-p, X(i,2:end)=y(i+p-1:-1:i)'; end
    beta=X\y(p+1:end);
    Vp=[1,y(end:-1:end-p+1)']*beta;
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