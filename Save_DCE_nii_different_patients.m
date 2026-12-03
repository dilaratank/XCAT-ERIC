%% Code taken from MRXCATwERIC to 'quick and dirty' generate a test dataset for DCE-NET work of Dilara and Renske

addpath("utilities/")

% grab parameters
FA = 25;
TR = 5.1;
TE = 1.7;
b0 = 3;
rel = 3.5;
Contrast = 'GRE';       % options - 'bSSFP','GRE'
contrast_time = 12;
contrast_samp_time =1;
length_scan = 3*60;
acqRes = [1.7,1.7, 3];

leftrightRes = acqRes(2);
anteriorposteriorRes = acqRes(1);
footheadRes = acqRes(3);
% initialize some variables
matrixRL = round(374/leftrightRes);
matrixAP = round(258/anteriorposteriorRes);
matrixFH = round(105/footheadRes);

% % briefly load expiration IMG, let user decide start and stop
% % axial locations, this is performed using a separate smaller
% % app for FOV selection
% volName = ['utilities/XCAT_MAT_RESP/XCAT5D_RP_7_CP_1.mat'];
% load(volName,'IMG')
% IMG = IMG/max(IMG(:));
%  % Open the options dialog and pass inputs

stSlice = 200; endSlice = 100;
%stSlice = size(IMG,3)-stSlice; endSlice = size(IMG,3)-endSlice;
FHind = stSlice:endSlice;
if endSlice<stSlice
    FHind = endSlice:stSlice;
end

% update FH matrix size
matrixFH = floor(length(FHind)/acqRes(3));
if matrixFH == 0
    matrixFH = 1;
end
matrixSize.Text = sprintf('matrix size: RL=%i, AP=%i, FH=%i',matrixRL,matrixAP,matrixFH);
msgbox(sprintf('New number of slices =  %i',matrixFH))

% Array with time points of each DCE frame, in seconds
timing = (0:contrast_samp_time:length_scan);

% if IncluderespiratorymotionCheckBox.Value
%     RespIntervals = round(generate_RR(100,0.28,length_scan*1000,1000*RespPeriod.Value));
%     RespWaveTimes=cumsum([0,RespIntervals]);
% 
%     % generate sample indices for each unique motion state, 20
%     % respiratory phases
%     spokePhases = RespRadKspaceSort(length(timing),timing*1000, RespWaveTimes,20);
%     RespGT_waveform = reorder_spokePhases(spokePhases);
%     respFrames = 9;
% else    % no respiratory motion in simulation
    spokePhases = ones(length(timing),1);
    respFrames = 1;
%                 respFrames = 2;
% end
%% Load in all resp frames, then downsample
% t_z = [56, 55, 53, 51, 47, 44, 41, 39, 38];
% t_x = [123, 122, 121, 119, 117, 115, 114, 113, 112];

for patientno = 1:20


    % Calculation of contrast curve based on DCE parameter values
    [enhanced_tissue,C,~] = contrast_curve_calc_randvar(contrast_time,timing);

    for rp = 1:respFrames
    %             for rp = 2:respFrames
    
    %                 volName = [appPath 'utilities/XCAT_MAT_RESP/XCAT5D_RP_' sprintf('%i',rp) '_CP_' sprintf('%i',1) '.mat'];
        volName = ['utilities/XCAT_MAT_RESP/XCAT5D_RP_' num2str(patientno) '_CP_1.mat'];
        disp(volName)
        load(volName,'IMG')
    
        %     which has an FOV:
        %     220 RL at 1.7 mm = 374; 152 AP at 1.7 mm = 258
        IMG = padarray(IMG,[0 11 0]); % padarray AP
        IMG = IMG(37:410,:,:);   % assume our x oversampling cuts out arms
        IMG = IMG(:,:,FHind);
    
        %                 %     Create spherical tumor region in IMG
        %                 [px,py,pz] = meshgrid(1:size(IMG,2),1:size(IMG,1),1:size(IMG,3));
        %                 radius = 8;
        %
        %                 xc = t_x(rp); zc = t_z(rp); yc = 212;
        %                 logicalSphere = (px-xc).^2 + (py-yc).^2 +(pz-zc).^2 <= radius*radius;
        %                 IMG(logicalSphere) = 73;
    
        IMG_RP(:,:,:,rp) = IMG;
    end
    clear IMG

    
    T1map = single(XCAT_to_MR_T1map(IMG_RP(:,:,:,1),b0,1));

    
    % if IncluderespiratorymotionCheckBox.Value
    %     % fill in other resp phases
    %     IMG_RP(:,:,:,10:17) = IMG_RP(:,:,:,8:-1:1);
    %     IMG_RP = cat(4,IMG_RP(:,:,:,1),IMG_RP(:,:,:,1),IMG_RP,IMG_RP(:,:,:,1));
    %     IMG_RP(:,:,:,11:20) = IMG_RP(:,:,:,10:-1:1);
    % end
    
    % set matrix size
    nFrames = length(timing);
    RL = round(374/acqRes(2));
    if mod(RL,2)==1
        RL = RL-1;
    end
    AP = round(258/acqRes(1));
    if mod(AP,2)==1
        AP = AP-1;
    end
    FH = matrixFH;
    outputSize = [RL,AP,FH];
    IMG_CPtmp = zeros([outputSize, nFrames],'single');
    tmpTiming = timing;
    
    %% Convert to MRI contrast using a parfor loop to speed it up
    delete(gcp('nocreate'));
    parpool();
    
    % make a waitbar for the parfor loop
    WaitMessage = parfor_wait(nFrames, 'Waitbar', true);
    parfor t_idx = 1 : nFrames
        name = ['Generating contrast phase ' sprintf('%i',t_idx) ' of ' sprintf('%i',nFrames)];
        disp(name)
    %                 WaitMessage.Send;
    
        time = tmpTiming(t_idx);
        if time >= contrast_time
            dyn = true;  % If contrast is injected, dyn should be equal to true
        else
            dyn = false;
        end
    
        % grab current respiratory state, need to average if multiple states
        % exist as a result of DCE sampling time
        tmpIMG = IMG_RP(:,:,:,spokePhases(t_idx));

        % convert to MR+DCE contrast
        tmp = single(XCAT_to_MR_DCE(tmpIMG,FA,TR,TE,Contrast,b0,1,dyn,enhanced_tissue,C(:,t_idx),rel));
    
        % downsample IMG to our resolution
        if outputSize(3) == 1
            tmp_ds = imresize(tmp,outputSize(1:2));
        else
            tmp_ds = imresize3(tmp,outputSize);
        end
        IMG_CPtmp(:,:,:,t_idx) = tmp_ds;
    end
    clear IMG_RP
    IMG_CP = IMG_CPtmp;
    delete(gcp('nocreate'));
    % Destroy the WaitMessage
    WaitMessage.Destroy;
    
    % correct orientation
    IMG_CP = fliplr(rot90(IMG_CP,-1))/max(IMG_CP(:));
    IMG_CP = flip(IMG_CP,3);
    
    % view
    [xx,yy,zz,nFrames] = size(IMG_CP);
    currentX_GT = round(xx/2);
    currentY_GT = round(yy/2);
    currentSl_GT = round(zz/2);
    currentFrame_GT = 1;
    % updateFigureAxes(app);
    % updateTimeAxes(app);
    [xx, yy, zz, nFrames] = size(IMG_CP);

%     % turn on compressed sensing
%                     app.CompressedsensingreconCheckBox.Value = 1;
%                     app.CompressedsensingreconCheckBox.Enable = 'on';
%                     app.CalculatetrajectoryButton.Icon = 'radial.png';
%                     app.isCartesian = 0;
%                     app.MotioncorrectionCheckBox.Enable = 'on';
%                     app.MotioncorrectionCheckBox.Text = 'Motion correction - soft-gating';
% 
%                     % set resolution equal to smaller of RL/AP
%                     minRes = min([app.leftrightRes.Value app.anteriorposteriorRes.Value]);
%                     app.leftrightRes.Value  = minRes;
%                     app.anteriorposteriorRes.Value  = minRes;
%                     % adjust matrix accordingly, zero-padding during
%                     % sampling
%                     app.matrixRL = round(374/minRes);
%                     if mod(app.matrixRL,2)==1
%                         app.matrixRL = app.matrixRL-1;
%                     end
%                     app.matrixAP = app.matrixRL;    % square matrix
% %                     % even number of slices for nufft
% %                     if mod(app.matrixFH,2)==1
% %                         app.matrixFH = app.matrixFH-1;
% %                         % also make sure IMG_CP slices are even
% %                         if ~isempty(app.IMG_CP) && mod(size(app.IMG_CP,3),2)==1
% %                             app.IMG_CP(:,:,end,:) = [];
% %                         end
% %                     end
%                     app.matrixSize.Text = sprintf('matrix size: RL=%i, AP=%i, FH=%i',app.matrixRL,app.matrixAP,app.matrixFH);
% % grab relevant parameters
%             DCETimeResolution = app.DCE_frameLength.Value;      % in seconds
%             TR = app.TR_sim.Value;                              % in ms
%             TE = app.TE_sim.Value;                              % in ms
%             length_scan = app.scanTime.Value*60;                % in seconds
% 
%             kx = linspace(-app.matrixRL/2,app.matrixRL/2,app.matrixRL)/app.matrixRL;
%                     % one arm takes TR
%                     nArms = ceil(length_scan/(TR/1000));
%                     [kx, ky, kz, nArms, nSlcs] = calculateRSOSTraj(kx, nArms, app.matrixFH);
% 
%                     % update scan time
%                     app.scanTime.Value = (nArms*TR/1000)/60;
% 
%                     % calculate and report undersampling per frame
%                     timePerStack = nSlcs * (TR/1000);    % in seconds
%                     nStacksperFrame = floor(DCETimeResolution/timePerStack);
%                     app.nROperFrame = nStacksperFrame*nSlcs;
%                     app.nt = floor(app.scanTime.Value*60/(timePerStack*nStacksperFrame));
%                     app.numberOfDCEframes.Text = sprintf('number of frames=%i',app.nt);
%                     app.numberOfDCEframes.Visible = 'on';
%                     % update DCETimeResolution
%                     app.DCE_frameLength.Value = timePerStack*nStacksperFrame;
% 
%                     % approximate R calculation, fully sampled radial
%                     % is pi/2*Nphase(Cartesian), note this assumes
%                     % each radial projection is unique per frame (should
%                     % be with golden angle ordering!)
%                     NyquistSampling = pi/2*app.matrixRL;
%                     R = NyquistSampling/nStacksperFrame;
%                     app.accelerationFactor.Text = sprintf('R per frame=%0.1f',round(R,1));
%                     app.accelerationFactor.Visible = 'on';
% 
%                     if app.PlottrajectoryCheckBox.Value
%                         viewTrajRSOS(cat(3,kx,ky,kz), nSlcs, nStacksperFrame, app);
%                     end
% 
%                     % store the kx,ky,kz coordinates
%                     app.kx_samples = kx;
%                     app.ky_samples = ky;
%                     app.kz_samples = kz;
% 
%                     [kspace] = sampleKSpace(app, app.isCartesian, app.SNR);
%   % sort into DCE frames
%                 [kspaceDCESorted, trajDCESorted] = sortDCEKspace(kspace, app, app.isCartesian);
%                 app.kspace = kspace;
%                 app.kspaceDCESorted = kspaceDCESorted;
    addpath(['/appdata/modules/apps/matlab/toolboxes/nifti_20140122/'])
    patientID = num2str(patientno)
    outDir = '/net/beegfs/groups/rng-mri/epiq/data/Phantom_data_New/' 
    niftiwrite(IMG_CP, fullfile(outDir, [patientID '_dce']));
    info=niftiinfo(fullfile(outDir, [patientID '_dce']));
    disp(info);
    info.Description = 'Phantom for DCE MRI';
    info.ImageSize = size(IMG_CP);
    info.PixelDimensions = [acqRes contrast_samp_time];   % <- pull actual voxel size / temporal res from the app
    info.Datatype = class(IMG_CP);
    info.SpaceUnits = 'Millimeter';
    info.TimeUnits = 'Second';
    niftiwrite(IMG_CP, fullfile(outDir, [patientID '_dce']), info);
    
    T1map_rs =imresize3(T1map, outputSize)
        % correct orientation
    T1map_rs = fliplr(rot90(T1map_rs,-1));
    T1map_rs = flip(T1map_rs,3);

    niftiwrite(T1map_rs, fullfile(outDir, [patientID '_T1map']));

end


