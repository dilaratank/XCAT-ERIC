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
    
    patientID = num2str(patientno)
    outDir = '/home/rnga/rmerton/my-rdisk/r-divi/RNG/Projects/epiq/data/Phantom_data/' 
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
    %addpath(['/home/' getenv('USER') '/lood_storage/divi/Pub/Software/matlab/toolbox_common/nifti/20140122/'])

    niftiwrite(T1map, fullfile(outDir, [patientID '_T1map']));

end


