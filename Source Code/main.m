clc;
clear;
close all;

%% Date Input
% txt file (3 columns/line): Longitude (deg), Latitude (deg), Elevation (Depth) or Density
programFolder = fileparts(mfilename('fullpath'));
addpath(programFolder, '-begin');

modelInput.folder = fullfile(programFolder, '..', '..', 'CRUST1.0');

modelInput.boundaryFiles = [];
modelInput.densityFiles  = [];
modelInput.boundaryType = 'height'; 
modelInput.boundaryUnit = 'km';     
modelInput.densityUnit = 'g/cm3';  

% Subtract the reference density from the input density to obtain the density contrast used in the calculation.
modelInput.densityMode = 'reference-minus-density';
modelInput.referenceDensity = 2.67; 

%% Parameter input
settings.nmax = [];                 % spherical harmonics degree
settings.observationHeightKm = 100; % observation/caculation height，km
settings.alphaKm = 5;               % alpha，km
settings.sigmaKm = 3;               % sigma，km
settings.targetSlope = 0.05;        % Starget
settings.referenceStepKm = 10;      % deltatarget

%% Gravity Forward Modeling use our Algorithm
result = adaptive_forward(modelInput, settings);
gravity_mGal = result.gravityAttraction_mGal;
gradient_E = result.gravityGradient_Eotvos;
gravityPotential = result.gravityPotential;

%% Plot the results
plot_field(result.grid,gravity_mGal,'Gravity disturbance (mGal)');
plot_field(result.grid,gradient_E,'Vertical gravity gradient (E)');

function plot_field(grid,field,label)
figure('Color','w');
imagesc(grid.lonVector,grid.latVector,field);
set(gca,'YDir','normal');
axis image;
xlabel('Longitude (deg)');
ylabel('Latitude (deg)');
title(label);
colormap turbo;
cb = colorbar;
ylabel(cb,label);
end
