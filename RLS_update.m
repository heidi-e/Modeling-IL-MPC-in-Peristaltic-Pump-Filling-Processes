%% Heidi Eren
% RLS online parameter estimation
% returns updated coefficients, 
% covariance matrix, and prediction error after each dose

function [beta,P,epsilon] = RLS_update( ...
    beta,P,phi,Vactual,rho)

    % Predict current output
    Vpred = phi' * beta;

    % Prediction error
    epsilon = Vactual - Vpred;

    % RLS gain
    K = (P*phi)/(rho + phi'*P*phi);

    % Update model parameters
    beta = beta + K*epsilon;

    % Update covariance matrix
    P = (P - K*phi'*P)/rho;

    % Maintain numerical symmetry
    P = (P + P')/2;

end