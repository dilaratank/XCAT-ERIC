%% Script to compare XCAT5D_RP_9_CP_1 with multiple warped XCAT patients
% Assumptions:
% - You run this script from the folder that contains:
%       XCAT_MAT_RESP
%       XCAT_MAT_RESP_WARPED
% - Original file is: XCAT_MAT_RESP/XCAT5D_RP_9_CP_1.mat
% - Each .mat file contains a 3D volume with organ labels (integers).
% - The liver is labeled as 13.
% - The volume has at least 149 slices in the 3rd dimension.

clear; clc;

%% Parameters
sliceIdx        = 100;   % slice number to show
liverLabel      = 13;    % label value for the liver
nWarpedPatients = 4;     % number of random warped patients to show

%% ----- 1. Load specific original file -----
origFolder   = 'XCAT_MAT_RESP';
origFileName = 'XCAT5D_RP_9_CP_1.mat';   % AANGEPAST

origFilePath = fullfile(origFolder, origFileName);
if ~isfile(origFilePath)
    error('File %s not found in folder %s', origFileName, origFolder);
end

origData = load(origFilePath);

% Identify the 3D label volume variable
varNames = fieldnames(origData);
volName = '';
for k = 1:numel(varNames)
    if ndims(origData.(varNames{k})) == 3
        volName = varNames{k};
        break;
    end
end
if isempty(volName)
    error('No 3D volume found in %s', origFilePath);
end

origVol = origData.(volName);

if size(origVol,3) < sliceIdx
    error('Original volume has only %d slices, but sliceIdx=%d.', ...
          size(origVol,3), sliceIdx);
end

origSlice     = origVol(:,:,sliceIdx);
origLiverMask = (origSlice == liverLabel);

%% ----- 2. Select random warped patients and load XCAT5D_RP_9_CP_1 from each -----
warpedRoot = 'XCAT_MAT_RESP_WARPED';

d = dir(warpedRoot);
isSub = [d.isdir] & ~ismember({d.name},{'.','..'});
subFolders = d(isSub);

if isempty(subFolders)
    error('No subfolders (patients) found in %s', warpedRoot);
end

% If there are fewer patients than requested, adjust
if numel(subFolders) < nWarpedPatients
    warning('Requested %d warped patients, but only %d found. Using all.', ...
        nWarpedPatients, numel(subFolders));
    nWarpedPatients = numel(subFolders);
end

rng('shuffle');
randIdx = randperm(numel(subFolders), nWarpedPatients);

% Preallocate cell arrays to store slices and masks
warpedSlices     = cell(1, nWarpedPatients);
warpedLiverMasks = cell(1, nWarpedPatients);
warpedInfo       = cell(1, nWarpedPatients); % store patient & file names

targetFileName = 'XCAT5D_RP_9_CP_1.mat';   % AANGEPAST: zelfde bestand zoeken in warped folders

for i = 1:nWarpedPatients
    thisIdx   = randIdx(i);
    thisSub   = subFolders(thisIdx);
    patientFolder = fullfile(warpedRoot, thisSub.name);

    warpedFiles = dir(fullfile(patientFolder, '*.mat'));
    if isempty(warpedFiles)
        error('No .mat files found in warped patient folder: %s', patientFolder);
    end

    % Zoek specifiek naar XCAT5D_RP_9_CP_1.mat
    matchIdx = find(strcmp({warpedFiles.name}, targetFileName), 1);

    if isempty(matchIdx)
        error('Bestand %s niet gevonden in warped patient folder: %s', ...
              targetFileName, patientFolder);
    end

    thisFilePath = fullfile(patientFolder, warpedFiles(matchIdx).name);
    warpedData   = load(thisFilePath);

    varNamesW = fieldnames(warpedData);
    volNameW = '';
    for k = 1:numel(varNamesW)
        if ndims(warpedData.(varNamesW{k})) == 3
            volNameW = varNamesW{k};
            break;
        end
    end
    if isempty(volNameW)
        error('No 3D volume found in %s', thisFilePath);
    end

    warpedVol = warpedData.(volNameW);

    if size(warpedVol,3) < sliceIdx
        error('Warped volume (patient %s) has only %d slices, but sliceIdx=%d.', ...
            thisSub.name, size(warpedVol,3), sliceIdx);
    end

    thisSlice     = warpedVol(:,:,sliceIdx);
    thisLiverMask = (thisSlice == liverLabel);

    warpedSlices{i}     = thisSlice;
    warpedLiverMasks{i} = thisLiverMask;
    warpedInfo{i}       = struct('patient', thisSub.name, ...
                                 'file', warpedFiles(matchIdx).name);
end

%% ----- 3. Plot original + multiple warped patients -----
nCols = 1 + nWarpedPatients;  % original + warped patients

figure('Name','Original (XCAT5D_RP_9_CP_1) vs multiple warped livers','Color','w');
tiledlayout(1, nCols, 'Padding','compact','TileSpacing','compact');

% Column 1: original
nexttile;
imagesc(origSlice);
axis image off;
colormap(gray);
title(sprintf('Original\n%s (slice %d)', origFileName, sliceIdx), ...
      'Interpreter','none');
hold on;
contour(origLiverMask, [0.5 0.5], 'r', 'LineWidth', 1.5);
hold off;

% Columns 2..nCols: warped
for i = 1:nWarpedPatients
    nexttile;
    imagesc(warpedSlices{i});
    axis image off;
    colormap(gray);
    info = warpedInfo{i};
    title(sprintf('Warped #%d\n%s\n%s (slice %d)', ...
          i, info.patient, info.file, sliceIdx), ...
          'Interpreter','none', 'FontSize', 8);
    hold on;
    contour(warpedLiverMasks{i}, [0.5 0.5], 'r', 'LineWidth', 1.5);
    hold off;
end

sgtitle(sprintf('Liver (label %d) comparison, slice %d', liverLabel, sliceIdx));
