clc;
clear;
close all;

%% Figure 3: Power and aperture-size studies

% System parameters used in the paper.
frequency = 2.4e9;
lambda = 3e8 / frequency;
defaultApertureArea = 0.25;
defaultTransmitPower = 0.1;

eta = 120*pi;
userPolarization = [0; 1; 0];
capaPolarization = [0; 1; 0];

xLimit = 5;
yLimit = 5;
zMinimum = 15;
zMaximum = 30;

noiseVariance = 5.6e-3;
quadratureOrder = 20;
convergenceTolerance = 1e-5;
numRealizations = 500;

userLoads = [10, 12];
powerMilliwatts = 100:100:500;
powerValues = powerMilliwatts/1000;
apertureAreas = 0.1:0.1:0.5;

methodNames = {'SMR (Proposed)', 'GMR (Proposed)', 'SR [12]'};
numMethods = numel(methodNames);
maxUsers = max(userLoads);

% Generate common user locations for all power and aperture evaluations.
userLocations = zeros(3, maxUsers, numRealizations);
userLocations(1,:,:) = -xLimit + 2*xLimit*rand(1, maxUsers, numRealizations);
userLocations(2,:,:) = -yLimit + 2*yLimit*rand(1, maxUsers, numRealizations);
userLocations(3,:,:) = zMinimum + ...
    (zMaximum - zMinimum)*rand(1, maxUsers, numRealizations);

% Dimensions: operating point x method x user load.
minimumRatePower = zeros(numel(powerValues), numMethods, numel(userLoads));
sumRateAperture = zeros(numel(apertureAreas), numMethods, numel(userLoads));

%% Figure 3(a): Minimum rate versus transmit power

defaultLength = sqrt(defaultApertureArea);

for loadIndex = 1:numel(userLoads)
    U = userLoads(loadIndex);

    for powerIndex = 1:numel(powerValues)
        transmitPower = powerValues(powerIndex);

        fprintf(['Figure 3(a): evaluating U = %d users, ' ...
            'P = %d mA^2...\n'], U, powerMilliwatts(powerIndex));

        minimumRateRealizations = zeros(numRealizations, numMethods);

        parfor realization = 1:numRealizations
            locations = userLocations(:,1:U,realization);

            [minimumRateRow, ~] = evaluateMethods( ...
                locations, U, noiseVariance, transmitPower, ...
                defaultLength, defaultLength, quadratureOrder, ...
                userPolarization, capaPolarization, eta, lambda, ...
                convergenceTolerance);

            minimumRateRealizations(realization,:) = minimumRateRow;
        end

        minimumRatePower(powerIndex,:,loadIndex) = ...
            mean(minimumRateRealizations, 1);
    end
end

%% Figure 3(b): Sum rate versus aperture area

for loadIndex = 1:numel(userLoads)
    U = userLoads(loadIndex);

    for apertureIndex = 1:numel(apertureAreas)
        apertureLength = sqrt(apertureAreas(apertureIndex));

        fprintf(['Figure 3(b): evaluating U = %d users, ' ...
            'aperture area = %.1f m^2...\n'], ...
            U, apertureAreas(apertureIndex));

        sumRateRealizations = zeros(numRealizations, numMethods);

        parfor realization = 1:numRealizations
            locations = userLocations(:,1:U,realization);

            [~, sumRateRow] = evaluateMethods( ...
                locations, U, noiseVariance, defaultTransmitPower, ...
                apertureLength, apertureLength, quadratureOrder, ...
                userPolarization, capaPolarization, eta, lambda, ...
                convergenceTolerance);

            sumRateRealizations(realization,:) = sumRateRow;
        end

        sumRateAperture(apertureIndex,:,loadIndex) = ...
            mean(sumRateRealizations, 1);
    end
end

%% Plot Figure 3

fontSize = 15;
lineWidth = 3;
markerSize = 8;
legendFontSize = 10;

methodColors = [
    0.0000, 0.4470, 0.7410
    0.8500, 0.3250, 0.0980
    0.9290, 0.6940, 0.1250
];

markers = {
    'v', 'o', '^'
    '>', 's', '<'
};

figureHandle = figure( ...
    'Color', 'w', ...
    'Position', [100, 100, 1200, 455]);

layout = tiledlayout(1, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

legendLabels = cell(1, numMethods*numel(userLoads));

% Figure 3(a): Minimum rate versus transmit power.
axisPower = nexttile(layout);
hold(axisPower, 'on');
powerLines = gobjects(1, numMethods*numel(userLoads));
lineIndex = 0;

for loadIndex = 1:numel(userLoads)
    for methodIndex = 1:numMethods
        lineIndex = lineIndex + 1;

        powerLines(lineIndex) = plot(axisPower, powerMilliwatts, ...
            minimumRatePower(:,methodIndex,loadIndex), ...
            'Color', methodColors(methodIndex,:), ...
            'LineStyle', '-', ...
            'LineWidth', lineWidth, ...
            'Marker', markers{loadIndex,methodIndex}, ...
            'MarkerSize', markerSize, ...
            'MarkerFaceColor', methodColors(methodIndex,:));

        legendLabels{lineIndex} = sprintf('%s ($U=%d$)', ...
            methodNames{methodIndex}, userLoads(loadIndex));
    end
end

xlabel(axisPower, 'Total Power (mW)', ...
    'Interpreter', 'latex', 'FontSize', fontSize);
ylabel(axisPower, 'Minimum Rate (bit/s/Hz)', ...
    'Interpreter', 'latex', 'FontSize', fontSize);

xlim(axisPower, [100, 500]);
xticks(axisPower, powerMilliwatts);
ylim(axisPower, [0, 6]);
yticks(axisPower, 0:1:6);
grid(axisPower, 'on');
box(axisPower, 'on');

set(axisPower, ...
    'FontSize', fontSize, ...
    'TickLabelInterpreter', 'latex');

legend(axisPower, powerLines, legendLabels, ...
    'Location', 'northoutside', ...
    'NumColumns', 2, ...
    'Interpreter', 'latex', ...
    'FontSize', legendFontSize, ...
    'Box', 'on');

hold(axisPower, 'off');

% Figure 3(b): Sum rate versus aperture area.
axisAperture = nexttile(layout);
hold(axisAperture, 'on');
apertureLines = gobjects(1, numMethods*numel(userLoads));
lineIndex = 0;

for loadIndex = 1:numel(userLoads)
    for methodIndex = 1:numMethods
        lineIndex = lineIndex + 1;

        apertureLines(lineIndex) = plot(axisAperture, apertureAreas, ...
            sumRateAperture(:,methodIndex,loadIndex), ...
            'Color', methodColors(methodIndex,:), ...
            'LineStyle', '-', ...
            'LineWidth', lineWidth, ...
            'Marker', markers{loadIndex,methodIndex}, ...
            'MarkerSize', markerSize, ...
            'MarkerFaceColor', methodColors(methodIndex,:));
    end
end

xlabel(axisAperture, 'Aperture Size ($\mathrm{m}^2$)', ...
    'Interpreter', 'latex', 'FontSize', fontSize);
ylabel(axisAperture, 'Sum Rate (bit/s/Hz)', ...
    'Interpreter', 'latex', 'FontSize', fontSize);

xlim(axisAperture, [0.1, 0.5]);
xticks(axisAperture, apertureAreas);
ylim(axisAperture, [20, 100]);
yticks(axisAperture, 20:20:100);
grid(axisAperture, 'on');
box(axisAperture, 'on');

set(axisAperture, ...
    'FontSize', fontSize, ...
    'TickLabelInterpreter', 'latex');

legend(axisAperture, apertureLines, legendLabels, ...
    'Location', 'northoutside', ...
    'NumColumns', 2, ...
    'Interpreter', 'latex', ...
    'FontSize', legendFontSize, ...
    'Box', 'on');

hold(axisAperture, 'off');

scriptDirectory = fileparts(mfilename('fullpath'));
repositoryDirectory = fileparts(scriptDirectory);
figuresDirectory = fullfile(repositoryDirectory, 'figures');

if ~exist(figuresDirectory, 'dir')
    mkdir(figuresDirectory);
end

exportgraphics(figureHandle, ...
    fullfile(figuresDirectory, 'Figure_3.png'), ...
    'Resolution', 300);
save('Figure_3_results.mat', ...
    'userLoads', 'powerMilliwatts', 'apertureAreas', ...
    'minimumRatePower', 'sumRateAperture', 'numRealizations');

fprintf('Figure 3 saved as Figure_3.png.\n');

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
