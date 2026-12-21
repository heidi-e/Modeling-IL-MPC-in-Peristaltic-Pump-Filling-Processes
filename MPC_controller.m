%% Heidi Eren
% hce2108
% MPC controller

function u_next = MPC_controller( ...
    Vcurrent,u_previous,beta,Vtarget, ...
    wV,lambda,umin,umax,du_max)

    % Updated RLS coefficients
    a = beta(1);
    b = beta(2);
    c = beta(3);

    % Unconstrained optimal MPC command
    u_opt = (wV*b*(Vtarget-a*Vcurrent-c) ...
            + lambda*u_previous) ...
            /(wV*b^2 + lambda);

    % Combine command and rate constraints
    lower = max(umin,u_previous-du_max);
    upper = min(umax,u_previous+du_max);

    % Apply constraints
    u_next = min(max(u_opt,lower),upper);

end