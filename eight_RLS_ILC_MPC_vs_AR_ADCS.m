%% Heidi Eren
% hce2108
% Complete AR-ADCS vs RLS-IL-MPC Model Performance Evaluation

clear; clc; close all;
% upload saved parameters
load('Independent_plant.mat');
load('ARX_final_parameters.mat');

% load initial ARX parameter estimates
% (simulation duration, target dispensing volume, 
% and uncompensated initialization period)

theta0=theta(:);
Vtg=1.2; N=300; TW=100; pADCS=10; TW_ADCS=100;
%RLS forgetting factor, initial covariance matrix, and ILC gain
rho=0.995; P0=diag([1,0.01,10]);
L=0.05;
% define MPC prediction and control horizons, objective function weights,
% and operational constraints on pump commands and dispensing volumes
params=struct('Np',10,'Nc',5,'wb',10,'wV',1,'lambda',5, ...
    'gamma',0.1,'umin',1.170,'umax',1.230,'du_max',0.005, ...
    'Vmin',0.98*Vtg,'Vmax',1.02*Vtg);

% Reconstructed raw-history AR-ADCS
% Set true for a separate matched-constraints experiment
constrainADCS=false;
normalizeADCS=false;
% system bias
% disturbance magnitude & onset
baseBias=-0.007350; stepCycle=201; biasStep=-0.010;
window=20; biasTol=0.001; dwell=20; nSeeds=10;

labels={'RLS-ILC-MPC','AR-ADCS'};
conditions={'Nominal noise','Double noise','Bias step'};
colors=[0 0.45 0.74;0.85 0.33 0.10];

% evaluate controller performance only during active closed-loop control
idx=(TW+1:N)';
Runs=struct([]); rows=cell(0,19);

% Simulate controllers under different operating conditions
for s=1:numel(conditions)

    % define conditions
    % condition 1: nominal noise
    % condition 2: double noise begins at cycle 101
    % condition 3: systematic bias at cycle 201 and maintained

    d=baseBias*ones(N,1); scale=ones(N,1);
    if s==2, scale(TW+1:end)=2; end
    if s==3, d(stepCycle:end)=baseBias+biasStep; end
    for seed=1:nSeeds

        % sample
        rng(41+seed);
        w=residualPlant(randi(numel(residualPlant),N,1));
        w=w(:).*scale;
        % initialize conditions
        V=NaN(N,2); u=Vtg*ones(N,2); timing=NaN(N,2);
        x=zeros(pPlant,2); th=theta0; P=P0; eta=0;
        fallback=false(N,2); invalid=false(N,2);

        % run dose-to-dose closed-loop simulation
        for j=1:N
            % maintain nominal pump commands during the first 100 cycles
            if j>TW
                % update ILC compensation using the previous tracking error
                tic;
                eta=eta+L*(Vtg-V(j-1,1));
                eta=min(max(eta,params.umin-Vtg),params.umax-Vtg);
                % optimize next pump command with ARX model 
                [u(j,1),~,~,~,info]=IL_MPC_controller( ...
                    V(j-1,1),u(j-1,1),th,Vtg,Vtg+eta,params);
                timing(j,1)=toc; fallback(j,1)=info.fallback;

                % define AR-ADCS: extract the most recent 100 dispensing volumes
                % and generate a prediction
                tic;
                ii=j-TW_ADCS:j-1;
                hist=V(ii,2);
                if normalizeADCS, hist=hist.*Vtg./u(ii,2); end
                Vp=AR_forecast(hist,pADCS);

                % calculate compensated pump command using the ADCS
                % compensation law
                if isfinite(Vp) && Vp>0
                    cmd=Vtg^2/Vp;
                else
                    cmd=u(j-1,2); invalid(j,2)=true;
                end

                % apply same actuator magnitude and rate
                % constraints used by IL-MPC for a matched comparison
                if constrainADCS
                    lo=max(params.umin,u(j-1,2)-params.du_max);
                    hi=min(params.umax,u(j-1,2)+params.du_max);
                    cmd=min(max(cmd,lo),hi);
                end
                u(j,2)=cmd; timing(j,2)=toc;
            end

            % apply each controller's pump command to its corresponding
            % instance of the independent simulation plant using the 
            % same stochastic innovation and systematic bias
            for k=1:2
                [V(j,k),x(:,k)]=Pump_plant(u(j,k),x(:,k), ...
                    betaPlant,Vtg,w(j),d(j));
            end

            % update ARX model parameters using RLS after obtaining
            % the latest simulated dispensing measurement
            if j>1
                [th,P]=RLS_update(th,P,[V(j-1,1);u(j,1);1],V(j,1),rho);
            end
        end

        % Calculate closed-loop performance metrics

        % extract tracking errors and dose-to-dose command increments
        % during active control
        E=V(idx,:)-Vtg; DU=diff(u(TW:N,:),1,1)*1000;
        count=(1:numel(idx))';

        % calculate cumulative RMSE and absolute mean tracking error
        cumRMSE=sqrt(bsxfun(@rdivide,cumsum(E.^2,1),count))*1000;
        cumBias=abs(bsxfun(@rdivide,cumsum(E,1),count))*1000;

        % calculate moving absolute bias and command increment variability
        localBias=abs(movmean(E,[window-1 0],1))*1000;
        localSD=movstd(DU,[window-1 0],0,1);
        % exclude incomplete moving windows and calculate max
        % positive dispensing error observed up to each filling cycle
        localBias(1:window-1,:)=NaN; localSD(1:window-1,:)=NaN;
        over=max(E,0)*1000; peakOver=cummax(over,1);

        % save simulation trajectories and performance histories
        Runs(s,seed).V=V; Runs(s,seed).u=u;
        Runs(s,seed).cumRMSE=cumRMSE; Runs(s,seed).cumBias=cumBias;
        Runs(s,seed).localBias=localBias; Runs(s,seed).localSD=localSD;
        Runs(s,seed).peakOver=peakOver; Runs(s,seed).w=w;
        Runs(s,seed).d=d; Runs(s,seed).timing=timing;

        % evaluate convergence and summarize individual simulation runs
        for k=1:2

            
            % set first full trailing window within tolerance
            conv=settle_cycles(E(:,k),window,biasTol,dwell);
            recovery=NaN;
            if s==3
                conv=settle_cycles(E(idx<stepCycle,k),window,biasTol,dwell);
                recovery=settle_cycles(E(idx>=stepCycle,k),window,biasTol,dwell);
            end
            % estimate the steady-state pump command (from final 20 cycles)
            uss=mean(u(end-window+1:end,k));
            % record metrics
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
    % visualize comparative controller performance
    R=Runs(s,1);
    figure('Color','w','Position',[100 100 1100 850]);
    % organize into comparative subplots for each operating condition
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
    % save in matlab
    sgtitle([conditions{s},' | paired seed 1']);
    savefig(gcf,sprintf('Controller_comparison_%d.fig',s));
    print(gcf,sprintf('Controller_comparison_%d.png',s),'-dpng','-r300');
end

% aggregate performance metrics across repeated simulations
Results=cell2table(rows,'VariableNames',{'Condition','Seed','Controller', ...
    'Bias_uL','AbsBias_uL','RMSE_uL','MAE_uL','DoseSD_uL','Overshoot_uL', ...
    'CommandOvershoot_uL','ConvergenceCycles','RecoveryCycles','CommandSD_uL', ...
    'DeltaU_SD_uL','Compliance_pct','CommandViolations','RateViolations', ...
    'MeanTime_ms','FallbackOrInvalid'});
disp(Results);
% calculate mean and standard deviation of each performance metric
% across repeated simulations
Summary=groupsummary(Results,{'Condition','Controller'},{'mean','std'}, ...
    Results.Properties.VariableNames(4:end));
% determine the number of successful convergence and recovery events
Success=groupsummary(addvars(Results,~isnan(Results.ConvergenceCycles), ...
    ~isnan(Results.RecoveryCycles),'NewVariableNames',{'Converged','Recovered'}), ...
    {'Condition','Controller'},'sum',{'Converged','Recovered'});
disp(Summary); disp(Success);

% Export simulation results

%writetable(Results,'Controller_comparison_runs.csv');
%writetable(Summary,'Controller_comparison_summary.csv');
%writetable(Success,'Controller_comparison_convergence.csv');
save('Controller_comparison.mat','Runs','Results','Summary','Success', ...
    'params','L','conditions','labels','constrainADCS','normalizeADCS', ...
    'window','biasTol','dwell','stepCycle','biasStep');

%% define model functions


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