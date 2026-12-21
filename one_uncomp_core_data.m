%% Heidi Eren
% hce2108
% visualize uncomp core dataset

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

%% Extract measurements

m = data{:,1};

% Identify calibration markers
markers = find(m == -99);

nSeq = length(markers);

% Convert measured weight to volume
V = m/density;

% Replace calibration markers with NaN
V(m == -99) = NaN;

% Extract valid filling measurements
Vvalid = V(isfinite(V));

N = length(Vvalid);

fprintf('Number of calibration sequences: %d\n',nSeq);
fprintf('Number of valid fillings: %d\n',N);
fprintf('Target volume: %.3f mL\n',Vtg);

%% plot overall dispensing behavior

figure;

plot(V,'b','LineWidth',0.8);

hold on;

yline(Vtg,'--k','Target Volume', ...
    'LineWidth',1.5);

yline(Vmin,'--r','Lower Limit');
yline(Vmax,'--r','Upper Limit');

yline(mean(Vvalid),'--g','Overall Mean', ...
    'LineWidth',1.5);

xlabel('Measurement Index');
ylabel('Delivered Volume (mL)');

title('Uncompensated Filling Behavior - 1.2 mL Core Dataset');

grid on;

figure;

plot(Vvalid,'b');

hold on;

yline(Vtg,'--k','Target');
yline(Vmin,'--r');
yline(Vmax,'--r');

xlabel('Filling Cycle');
ylabel('Delivered Volume (mL)');

title('Overall Uncompensated Dispensing Behavior');

grid on;

%% Figure 3: Multiple calibration sequences

figure;

for s = 1:min(6,nSeq)

    subplot(3,2,s);

    Vseq = V_sequences{s};

    plot(Vseq,'b','LineWidth',1);

    hold on;

    yline(Vtg,'--k','Target');

    yline(mean(Vseq),'--r','Mean');

    xlabel('Filling Cycle');
    ylabel('Volume (mL)');

    title(sprintf('Calibration Sequence %d',s));

    ylim([1.16 1.24]);

    grid on;

end

sgtitle('Comparison of Uncompensated Calibration Sequences');