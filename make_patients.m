%% generate_random_XCAT_patients_organsOnly.m
% For each patient:
%   - Only true anatomical organs are transformed
%   - Bones, vessels, body shell, fat, muscle, etc. are kept fixed
%   - Small organs: almost rigid motion only
%   - Large organs: slight shape deformation (anisotropic scaling)
%   - Same transforms are applied to all respiratory phases
%
% Goal:
% More realistic synthetic anatomy variation with stable global anatomy.

clear; clc;

%% USER PARAMETERS

basePath = '/home/rnga/dtank/my-rdisk/r-divi/RNG/Projects/dce_rim/DCE-phantom/XCAT-ERIC/utilities/XCAT_MAT_RESP/';
outputBasePath = '/home/rnga/dtank/my-rdisk/r-divi/RNG/Projects/dce_rim/DCE-phantom/XCAT-ERIC/utilities/XCAT_MAT_RESP_WARPED';

respFrames = 20;
cardPhase  = 1;
N_PATIENTS = 13;

background_label = 0;

%% ============================================================
% ONLY ORGAN LABELS (transform these)
%
% Excluded:
% body, muscle, bone, marrow, vessels, fat, airway shell,
% cartilage, lymph, intestine cavity, etc.
%% ============================================================

organs_all = [ ...
     1  2  3  4 ...   % myocardium chambers
     5  6  7  8 ...   % heart blood pools
    11 ...            % brain
    13 14 ...         % liver, gall bladder
    15 16 ...         % lungs
    17 18 19 ...      % esophagus / pharynx
    20 21 ...         % stomach
    22 ...            % pancreas
    23 24 25 26 ...   % kidneys
    27 ...            % adrenal
    28 29 ...         % renal pelvis
    30 ...            % spleen
    38 ...            % bladder
    39 ...            % prostate
    40 41 42 43 44 ...% intestines + rectum
    45 46 47 48 49 ...% male reproductive
    53 54 ...         % ureter, urethra
    57 58 ...         % trachea / bronchus / airway
    59 60 61 62 63 ...% female reproductive
    64 65 66 67 68 ...% endocrine glands
    69 70 ...         % eyes
    71 ...            % lesion
    73];              % pancreas tumor

%% Gentle deformation parameters

maxTranslation_vox = 0.8;   % small translations only
maxRotation_deg    = 2;     % tiny in-plane rotation
maxIsoScale        = 0.01;  % tiny global scaling
maxShapeChange     = 0.03;  % slight shape variation for big organs
minSizeFactor      = 0.25;  % tiny organs barely move

rng(12345);

if ~exist(outputBasePath, 'dir')
    mkdir(outputBasePath);
end

%% Load reference anatomy once

fprintf('Loading reference anatomy...\n');

refVolName = fullfile(basePath, ...
    sprintf('XCAT5D_RP_%d_CP_%d.mat', 1, cardPhase));

Sref = load(refVolName, 'IMG');
XCAT_ref = Sref.IMG;

%% MAIN LOOP

for p = 1:N_PATIENTS
    fprintf('\n========================================\n');
    fprintf('Generating patient %d / %d\n', p, N_PATIENTS);
    fprintf('========================================\n');

    patientFolder = fullfile(outputBasePath, ...
        sprintf('patient_%02d', p));

    if ~exist(patientFolder, 'dir')
        mkdir(patientFolder);
    end

    %% ------------------------------------------------------------
    % Generate one transform per organ for this patient
    %% ------------------------------------------------------------

    fprintf('\nGenerating organ transforms...\n');

    organ_tforms = cell(73, 1);

    for lab = organs_all

        organ_mask = (XCAT_ref == lab);

        if ~any(organ_mask(:))
            fprintf('Label %2d not present -> skipped\n', lab);
            continue;
        end

        %% Organ size

        organ_size = nnz(organ_mask);

        % normalized size factor
        sizeFactor = organ_size / 50000;
        sizeFactor = min(1.0, max(minSizeFactor, sizeFactor));

        %% --------------------------------------------------------
        % Small translation
        %% --------------------------------------------------------

        tx = (2*rand - 1) * maxTranslation_vox * sizeFactor;
        ty = (2*rand - 1) * maxTranslation_vox * sizeFactor;
        tz = (2*rand - 1) * maxTranslation_vox * sizeFactor;

        %% --------------------------------------------------------
        % Tiny rotation (z-axis only)
        %% --------------------------------------------------------

        theta = deg2rad( ...
            (2*rand - 1) * maxRotation_deg * sizeFactor);

        c = cos(theta);
        s = sin(theta);

        %% --------------------------------------------------------
        % Tiny isotropic scaling
        %% --------------------------------------------------------

        globalScale = 1 + ...
            (2*rand - 1) * maxIsoScale * sizeFactor;

        %% --------------------------------------------------------
        % Slight shape change for large organs only
        %% --------------------------------------------------------

        if organ_size > 20000
            % noticeable but still gentle

            sx = 1 + ...
                (2*rand - 1) * maxShapeChange * sizeFactor;

            sy = 1 + ...
                (2*rand - 1) * maxShapeChange * sizeFactor;

            sz = 1 + ...
                (2*rand - 1) * maxShapeChange * sizeFactor;
        else
            % small organs nearly rigid

            sx = 1;
            sy = 1;
            sz = 1;
        end

        %% --------------------------------------------------------
        % Final affine transform
        %
        % translation
        % + tiny rotation
        % + tiny global scale
        % + slight anisotropic shape change
        %
        % NO SHEAR
        %% --------------------------------------------------------

        T = [ ...
            globalScale * sx * c,   -globalScale * sy * s, 0, 0; ...
            globalScale * sx * s,    globalScale * sy * c, 0, 0; ...
            0,                       0, globalScale * sz,  0; ...
            tx,                      ty, tz,               1];

        organ_tforms{lab} = affine3d(T);

        fprintf(['Label %2d | vox=%8d | factor=%.2f | ' ...
                 'shape=(%.3f %.3f %.3f)\n'], ...
                 lab, organ_size, sizeFactor, sx, sy, sz);
    end

    %% ------------------------------------------------------------
    % Apply same transforms to all respiratory phases
    %% ------------------------------------------------------------

    for rp = 1:respFrames
        fprintf('\nRP %d / %d\n', rp, respFrames);

        volNameIn = fullfile(basePath, ...
            sprintf('XCAT5D_RP_%d_CP_%d.mat', rp, cardPhase));

        S = load(volNameIn, 'IMG');
        XCAT = S.IMG;

        XCAT_mod = XCAT;
        R = imref3d(size(XCAT));

        %% Warp only selected organs

        for lab = organs_all

            organ_mask = (XCAT == lab);

            if ~any(organ_mask(:))
                continue;
            end

            tform = organ_tforms{lab};

            if isempty(tform)
                continue;
            end

            organ_warped = imwarp( ...
                organ_mask, ...
                R, ...
                tform, ...
                'OutputView', R, ...
                'InterpolationMethod', 'nearest');

            % remove original organ
            XCAT_mod(organ_mask) = background_label;

            % only write into free background
            add_mask = organ_warped & ...
                       (XCAT_mod == background_label);

            XCAT_mod(add_mask) = lab;
        end

        %% Save output

        IMG = XCAT_mod; %#ok<NASGU>

        volNameOut = fullfile(patientFolder, ...
            sprintf('XCAT5D_RP_%d_CP_%d.mat', rp, cardPhase));

        save(volNameOut, 'IMG', '-v7.3');

        %% Quick sanity check

        zMid = round(size(IMG,3)/2);

        figure(1);
        clf;

        imagesc(squeeze(IMG(:,:,zMid)));
        axis image;
        colormap(gray);
        colorbar;

        title(sprintf( ...
            'Patient %02d | RP %d | z=%d', ...
            p, rp, zMid));

        drawnow;
        pause(0.05);
    end
end

fprintf('\n========================================\n');
fprintf('DONE\n');
fprintf('Synthetic patients saved under:\n%s\n', outputBasePath);
fprintf('========================================\n');