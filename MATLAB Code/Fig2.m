clc;
clear;
close all;

%% Figure 2: Minimum rate and sum rate versus number of users

% System parameters used in the paper.
frequency = 2.4e9;
lambda = 3e8 / frequency;
apertureArea = 0.25;
Lx = sqrt(apertureArea);
Ly = sqrt(apertureArea);

eta = 120*pi;
userPolarization = [0; 1; 0];
capaPolarization = [0; 1; 0];

xLimit = 5;
yLimit = 5;
zMinimum = 15;
zMaximum = 30;

transmitPower = 0.1;
noiseVariance = 5.6e-3;
quadratureOrder = 20;
convergenceTolerance = 1e-5;
numRealizations = 500;

numUsers = [10, 12, 14];
maxUsers = max(numUsers);

methodNames = {'SMR (Proposed)', 'GMR (Proposed)', 'SR [12]'};
numMethods = numel(methodNames);

% Generate one common set of locations and use subsets for smaller U.
userLocations = zeros(3, maxUsers, numRealizations);
userLocations(1,:,:) = -xLimit + 2*xLimit*rand(1, maxUsers, numRealizations);
userLocations(2,:,:) = -yLimit + 2*yLimit*rand(1, maxUsers, numRealizations);
userLocations(3,:,:) = zMinimum + ...
    (zMaximum - zMinimum)*rand(1, maxUsers, numRealizations);

minimumRate = zeros(numel(numUsers), numMethods);
sumRate = zeros(numel(numUsers), numMethods);

for userIndex = 1:numel(numUsers)
    U = numUsers(userIndex);

    fprintf('Figure 2: evaluating U = %d users...\n', U);

    minimumRateRealizations = zeros(numRealizations, numMethods);
    sumRateRealizations = zeros(numRealizations, numMethods);

    parfor realization = 1:numRealizations
        locations = userLocations(:,1:U,realization);

        [minimumRateRow, sumRateRow] = evaluateMethods( ...
            locations, U, noiseVariance, transmitPower, Lx, Ly, ...
            quadratureOrder, userPolarization, capaPolarization, ...
            eta, lambda, convergenceTolerance);

        minimumRateRealizations(realization,:) = minimumRateRow;
        sumRateRealizations(realization,:) = sumRateRow;
    end

    minimumRate(userIndex,:) = mean(minimumRateRealizations, 1);
    sumRate(userIndex,:) = mean(sumRateRealizations, 1);
end

%% Plot Figure 2

fontSize = 15;
lineWidth = 1.2;
methodColors = [
    0.0000, 0.4470, 0.7410
    0.8500, 0.3250, 0.0980
    0.9290, 0.6940, 0.1250
];

figureHandle = figure( ...
    'Color', 'w', ...
    'Position', [100, 100, 1200, 455]);

layout = tiledlayout(1, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

% Figure 2(a): Minimum user rate.
axisMinimum = nexttile(layout);
minimumBars = bar(axisMinimum, numUsers, minimumRate, ...
    'grouped', 'LineWidth', lineWidth);

for methodIndex = 1:numMethods
    minimumBars(methodIndex).FaceColor = methodColors(methodIndex,:);
end

xlabel(axisMinimum, 'Number of Users ($U$)', ...
    'Interpreter', 'latex', 'FontSize', fontSize);
ylabel(axisMinimum, 'Minimum Rate (bit/s/Hz)', ...
    'Interpreter', 'latex', 'FontSize', fontSize);

xticks(axisMinimum, numUsers);
xlim(axisMinimum, [9, 15]);
ylim(axisMinimum, [0, 3.5]);
yticks(axisMinimum, 0:0.5:3.5);
grid(axisMinimum, 'on');
box(axisMinimum, 'on');

set(axisMinimum, ...
    'FontSize', fontSize, ...
    'TickLabelInterpreter', 'latex');

legend(axisMinimum, minimumBars, methodNames, ...
    'Location', 'northwest', ...
    'Interpreter', 'latex', ...
    'FontSize', fontSize, ...
    'Box', 'on');

% Identify the SR value at U = 14, as shown in the paper.
drawnow;
arrowX = minimumBars(3).XEndPoints(end);
arrowY = minimumBars(3).YEndPoints(end);
arrowStartY = 0.75;

text(axisMinimum, arrowX - 0.05, 1.05, ...
    {'$\mathrm{SR}\,(U=14)$', sprintf('$=%.2g$', arrowY)}, ...
    'Interpreter', 'latex', ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', ...
    'FontSize', fontSize, ...
    'Color', 'k');

hold(axisMinimum, 'on');
quiver(axisMinimum, arrowX, arrowStartY, 0, arrowY - arrowStartY, 0, ...
    'Color', 'k', ...
    'LineWidth', 1.5, ...
    'MaxHeadSize', 0.18, ...
    'HandleVisibility', 'off');
hold(axisMinimum, 'off');

% Figure 2(b): Sum rate.
axisSum = nexttile(layout);
sumBars = bar(axisSum, numUsers, sumRate, ...
    'grouped', 'LineWidth', lineWidth);

for methodIndex = 1:numMethods
    sumBars(methodIndex).FaceColor = methodColors(methodIndex,:);
end

xlabel(axisSum, 'Number of Users ($U$)', ...
    'Interpreter', 'latex', 'FontSize', fontSize);
ylabel(axisSum, 'Sum Rate (bit/s/Hz)', ...
    'Interpreter', 'latex', 'FontSize', fontSize);

xticks(axisSum, numUsers);
xlim(axisSum, [9, 15]);
ylim(axisSum, [0, 80]);
yticks(axisSum, 0:20:80);
grid(axisSum, 'on');
box(axisSum, 'on');

set(axisSum, ...
    'FontSize', fontSize, ...
    'TickLabelInterpreter', 'latex');

legend(axisSum, sumBars, methodNames, ...
    'Location', 'southeast', ...
    'Interpreter', 'latex', ...
    'FontSize', fontSize, ...
    'Box', 'on');

scriptDirectory = fileparts(mfilename('fullpath'));
repositoryDirectory = fileparts(scriptDirectory);
figuresDirectory = fullfile(repositoryDirectory, 'figures');

if ~exist(figuresDirectory, 'dir')
    mkdir(figuresDirectory);
end

exportgraphics(figureHandle, ...
    fullfile(figuresDirectory, 'Figure_2.png'), ...
    'Resolution', 300);
save('Figure_2_results.mat', ...
    'numUsers', 'minimumRate', 'sumRate', 'numRealizations');

fprintf('Figure 2 saved as Figure_2.png.\n');

%% Local function

function [minimumRates, sumRates] = evaluateMethods( ...
    locations, U, noiseVariance, transmitPower, Lx, Ly, ...
    quadratureOrder, userPolarization, capaPolarization, ...
    eta, lambda, convergenceTolerance)

noiseVector = noiseVariance*ones(U,1);
userWeights = ones(U,1)/U;

[~, ~, ~, ~, rateSMR] = BCD_CoV_SMR( ...
    locations, U, noiseVector, transmitPower, Lx, Ly, ...
    quadratureOrder, userPolarization, capaPolarization, ...
    eta, lambda, convergenceTolerance);

[~, ~, ~, ~, rateGMR] = BCD_CoV_GMR( ...
    locations, U, noiseVector, transmitPower, Lx, Ly, ...
    quadratureOrder, userPolarization, capaPolarization, ...
    eta, lambda, convergenceTolerance);

[~, ~, ~, ~, rateSR] = BCD_CoV_SR( ...
    locations, U, noiseVector, transmitPower, userWeights, ...
    Lx, Ly, quadratureOrder, userPolarization, ...
    capaPolarization, eta, lambda, convergenceTolerance);

rateSMR = real(rateSMR(:));
rateGMR = real(rateGMR(:));
rateSR = real(rateSR(:));

minimumRates = [min(rateSMR), min(rateGMR), min(rateSR)];
sumRates = [sum(rateSMR), sum(rateGMR), sum(rateSR)];

end
