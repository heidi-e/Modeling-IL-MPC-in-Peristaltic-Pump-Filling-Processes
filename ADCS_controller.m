%% Heidi Eren
% hce2108
% ADCS compensation controller
% inverse ratio compensation equations


function [Vset,Vc] = ADCS_controller(Vtg,Vp)

    % Volume compensation
    Vc = (Vtg/Vp)*(Vtg-Vp);

    % Adjusted pump command
    Vset = Vtg + Vc;

end