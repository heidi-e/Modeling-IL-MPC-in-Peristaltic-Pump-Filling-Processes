%% Heidi Eren
% hce2108
% ARIMA (10) model based on 2023 paper
% uses ordinary least squares

function [Vp,beta] = ARIMA_model(window,p)

    window = window(:);
    TW = length(window);

    % Construct regression matrix
    X = zeros(TW-p,p+1);

    % Training outputs
    Y = window(p+1:end);

    for k = 1:TW-p

        X(k,:) = [1,window(k+p-1:-1:k)'];

    end

    % Estimate AR coefficients
    beta = X\Y;

    % Construct prediction regressor
    phi = [1,window(end:-1:end-p+1)'];

    % Forecast next dispensed volume
    Vp = phi*beta;

end