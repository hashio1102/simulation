%% Batch simulation for phantom thickness (DCS/SCOS & PMDF, CNR included) — Robust & Complete Version
close all; clear; clc;

%% =========================================================================
% 1) Path settings (modify according to your environment)
% =========================================================================
addpath(genpath("C:\monte_re\MCXStudio2025\MATLAB\iso2mesh"));  % iso2mesh
addpath(genpath("C:\monte_re\MCXStudio2025"));                  % MCX package
addpath("C:\monte_re\FW__code_request");                        % for generate_g1_mcxlab etc.
addpath("C:\monte_re\scatterBrains-main\dcs_scos");             % scatterBrains utilities
cd("C:\monte_re\MCXStudio2025\MCXSuite\mcxcl\bin");             % working directory for execution

rand_seed = randi([1 2^31-1], 1, 1);

%% =========================================================================
% 2) MCX basic configuration (everything fixed except thickness)
% =========================================================================
cfg = struct();
cfg.nphoton   = 1e8;           % adjust as needed (1e6–1e7 recommended for first test)
cfg.unitinmm  = 1;             % 1 voxel = 1 mm
dimx=200; dimy=200; dimz=60;
[xi,yi,zi] = meshgrid(1:dimx,1:dimy,1:dimz);
cfg.vol     = 3*ones(size(xi),'uint8');      % default = muscle (3)
cfg.srcpos  = [100,80,0];
cfg.srcdir  = [0 0 1];
cfg.tstart  = 0; cfg.tend = 1e-8; cfg.tstep = 1e-8;
cfg.seed    = rand_seed;

% Detectors (ρ = 20, 30, 40 mm)
cfg.detpos  = [100 100 0 1.3;
               100 110 0 1.5;
               100 120 0 2.0];
cfg.savedetflag = 'dspm';

% GPU settings
cfg.gpuid      = 1;
cfg.autopilot  = 1;
cfg.isreflect  = 1;
cfg.debuglevel = 'P';

% Calculate source–detector separations
numdet = size(cfg.detpos,1);
sdsep  = zeros(1,numdet);
for d=1:numdet, sdsep(d) = norm(cfg.srcpos - cfg.detpos(d,1:3)); end

%% =========================================================================
% 3) Optical properties ([mua mus g n]; mus here refers to reduced scattering μs')
% =========================================================================
cfg.prop = [ ...
    0      0     1    1.00;   % 0: ambient
    0.0138 1.02  0.01 1.37;   % 1: optical phantom
    0.0204 1.34  0.01 1.37;   % 2: skin
    0.0255 0.92  0.01 1.37];  % 3: muscle
    skin_th = 4;               % skin thickness [mm]

%% =========================================================================
% 4) Basic parameters for g1/g2 generation and fitting
% =========================================================================
mtau        = logspace(-9,-1,502);  % τ array (common for DCS/SCOS)
tauRow      = mtau(:).';            % convert to row vector [1 x nTau]
disp_model  = 'brownian';
lambda   = 785;                     % nm
assumed_beta = 0.5;                 % used for g1→g2 conversion (not measured β)

% Range of g2–1 used for SNR evaluation (below β: 0.8–0.6 × β)
noise_range_snr = [0.8*assumed_beta, 0.6*assumed_beta];

% BFi for each layer [mm^2/s] [phantom, skin, muscle]
DV = [0, 1e-8, 5e-6];

% Semi-infinite fitting parameters
fit_mua    = 0.017;     % mm^-1
fit_msp    = 0.8;       % mm^-1 (μs')
fit_n      = 1.37;
fit_lambda = 785e-6;    % mm
fit_range  = [0.9999, 0.05]; % g2–1 upper/lower limits


%% =========================================================================
% 5) SCOS/DCS detection and exposure settings
% =========================================================================
% SCOS
scosQE          = 0.20;
scosFiberModes  = 1.5e7;
scosPixelNumber = 2.5e6;
scosReadNoise   = 2;         % e-
scosSPRatio     = 1;
scosMaxFrameRate= 150;       % Hz
scosExpT        = 10e-3;     % s
fs_bfi          = 10;        % output rate of BFi [Hz]

% DCS
dcsQE           = 0.55;
dcsNFiberModes  = 1;
nPolarizations  = 2;

% Laser power
beta0           = 1;
laserMaxPower   = 300;       % mW
ansi_reference  = 38;        % mW
nSources        = 1;
if laserMaxPower/ansi_reference<=nSources
    nSources = laserMaxPower/ansi_reference;
elseif nSources<1
    nSources = 1;
end

% Mode dilution of β
dcsNModes = nPolarizations*dcsNFiberModes;
dcsBeta   = beta0/dcsNModes;

if scosSPRatio < sqrt(scosPixelNumber/scosFiberModes)
    scosSPRatio = sqrt(scosPixelNumber/scosFiberModes);
end
scosNModes = (1+scosSPRatio.^2)./(scosSPRatio.^2)*nPolarizations;
scosBeta   = beta0/scosNModes;

% Count rate normalization reference
sds_reference = 30;            % mm
cr_reference  = 10e3;          % cps
wv_reference  = 850;           % nm (used for noise model parameters)

%% =========================================================================
% 6) Phantom thicknesses to iterate over
% =========================================================================
phantom_list = [0 5 ];

% Semi-infinite model fitting options
fit_options.lambda_dcs = 785*1e-6; % mm
fit_options.n    = 1.37;
fit_options.mu_a = 0.01;           % mm^-1 (representative)
fit_options.mu_s = 0.8;            % mm^-1 (reduced scattering)
fit_options.alpha= 1;

x0 = [0.5, 2];    % [beta, Db*1e9]
lb = [0, 0]; ub=[];


%========================= Loop start =========================
for k = 1:numel(phantom_list)
    phantom_th = phantom_list(k);

    fprintf('\n==== Run %d/%d: phantom_th = %d mm ====\n', ...
        k, numel(phantom_list), phantom_th);

    % ----- Redefine layers (must reset each iteration) -----
    cfg.vol(:) = uint8(3); % default = muscle
    % Phantom layer
    idx_z_phantom = 1:floor(phantom_th/cfg.unitinmm);
    if ~isempty(idx_z_phantom)
        cfg.vol(:,:,idx_z_phantom) = uint8(1);
    end
    % Skin layer (immediately below phantom + 4 mm)
    idx_z_skin = (1+floor(phantom_th/cfg.unitinmm)) : ((phantom_th+skin_th)/cfg.unitinmm);
    if ~isempty(idx_z_skin)
        cfg.vol(:,:,idx_z_skin) = uint8(2);
    end

    % ----- Run MCX simulation -----
    [flux, detpos] = mcxlab(cfg); % detpos used below

    % ----- Generate g1/g2 (pass lambda_nm) -----
    [mtau, g1] = generate_g1_mcxlab(cfg, detpos, mtau, disp_model, DV, lambda);
    g2 = 1 + assumed_beta*(g1.^2);

    % ----- DCS fitting + SCOS BFi (loop over each SD) -----
    ft = 1; lt = size(g2,2);
    test_DCS = zeros(numdet, numel(x0));
    SCOS_BFi = zeros(1, numdet);
    opts = optimoptions('lsqcurvefit','Display','off');

    for d = 1:numdet
        % ---- DCS: g2 fitting (pass taus correctly and exclude non-finite) ----
        fit_options.rho = sdsep(d);
        test_DCS(d,:) = lsqcurvefit(@(x,taus) semi_infinite_g2(x, mtau(ft:lt), fit_options), ...
                                  x0, mtau(ft:lt), g2(d,ft:lt)', lb, ub);
        
        % ---- SCOS: compute BFi (a.u.) from g1 for this SD ----
        % g1 assumed [nDet x nTau]. Pass the row vector for this SD
        kf2_d   = compute_speckle_contrast(g1(d, :), tauRow, scosExpT);
        kf2_2_d = kf2_d.^2;
        % kf2: shot:read :spatial: quantization noise 100:64:1.1:1.3:7.7e-3
        corrK_d = kf2_2_d * (1 - 1/64 - 1/1.1 - 1/1.3 - 1/(7.7e-3));  
        SCOS_BFi(d) = 1 ./ max(corrK_d, eps);  % a.u.
    end
    fit_beta = test_DCS(:,1);
    fit_BFi  = test_DCS(:,2) / 1e10;  % convert Db → BFi (mm^2/s)

    % ----- Plot g2 curves (ρ = 20, 30, 40) with SCOS annotation -----
    figure('Name',sprintf('g2 curves (phantom=%dmm)',phantom_th),'Color','w');
    semilogx(mtau, g2'); grid on; hold on;
    xlabel('\tau [s]'); ylabel('g_2(\tau)');
    legend(arrayfun(@(r)sprintf('\\rho = %.0f mm', r), sdsep, 'UniformOutput', false), 'Location','best');
    title(sprintf('DV = [%g %g %g] mm^2/s   (phantom=%d mm)', DV(1),DV(2),DV(3), phantom_th));
    set(gca,'FontSize',12);

    % --- Annotate DCS and SCOS BFi values on the same plot ---
    yl = ylim; yBase = 1; ySpan = (yl(2) - yBase);
    y_step = 0.03 * ySpan; y_dcs0 = yBase + 0.35*ySpan; y_scos0 = yBase + 0.18*ySpan;

    % DCS (×1e-7 notation)
    text(2e-3, y_dcs0, 'DCS BFI (×10^{-7} mm^2/s)', 'FontSize',12,'FontWeight','bold');
    for d = 1:numdet
        text(2e-3, y_dcs0 - d*y_step, ...
            sprintf('\\rho = %.0f mm : %.3f', sdsep(d), fit_BFi(d)*1e7), ...
            'FontSize',11, 'Color',[0 0.2 0.7]);
    end

    % SCOS (a.u.)
    text(2e-3, y_scos0, 'SCOS BFI (a.u.)', 'FontSize',12,'FontWeight','bold');
    for d = 1:numdet
        text(2e-3, y_scos0 - d*y_step, ...
            sprintf('\\rho = %.0f mm : %.3g', sdsep(d), SCOS_BFi(d)), ...
            'FontSize',11, 'Color',[0.1 0.55 0.1]);
    end

    % ===== PMDF (Y–Z cross-section) =====
    % Reconfiguration for time-integrated PMDF
    cfg_fw = cfg;
    if isfield(cfg_fw,'detpos'),      cfg_fw = rmfield(cfg_fw,'detpos');      end
    if isfield(cfg_fw,'savedetflag'), cfg_fw = rmfield(cfg_fw,'savedetflag'); end
    cfg_fw.outputtype = 'flux';
    cfg_fw.isreflect  = 1;
    cfg_fw.tstart = 0; cfg_fw.tstep = 5e-9; cfg_fw.tend = 5e-7;

    [flux_src_struct, ~] = mcxlab(cfg_fw);
    flux_src = double(flux_src_struct.data);
    if ndims(flux_src)==4, flux_src = sum(flux_src,4); end  % integrate over time

    PMDFs = cell(1,numdet);
    for d=1:numdet
        fprintf("  adjoint for Det #%d (rho=%.1f mm)\n", d, sdsep(d));
        cfg_adj = cfg_fw;
        cfg_adj.srcpos = cfg.detpos(d,1:3);   % virtual source at detector position
        cfg_adj.srcdir = [0 0 1];

        [flux_det_struct, ~] = mcxlab(cfg_adj);
        flux_det = double(flux_det_struct.data);
        if ndims(flux_det)==4, flux_det = sum(flux_det,4); end

        PMDF = flux_src .* flux_det;
        PMDF = PMDF ./ max(PMDF(:)+eps);
        PMDFs{d} = PMDF;
    end

    % Y–Z cross-section (x-averaged)
    mmY = (0:size(PMDFs{1},2)) * cfg.unitinmm;   % y [mm]
    mmZ = (0:size(PMDFs{1},3)) * cfg.unitinmm;   % z [mm]

    figure('Name',sprintf('PMDF Y–Z (phantom=%dmm)',phantom_th), ...
           'Color','w','Position',[100 100 1400 420]);
    tiledlayout(1,numdet,'Padding','compact','TileSpacing','compact');
    for d=1:numdet
        Myz = squeeze(mean(PMDFs{d},1)).';  % average along x-axis
        nexttile;
        imagesc(mmY, mmZ, log10(Myz + 1e-12));
        axis image ij; colormap(parula); clim([-10 0]); colorbar;
        xlim([50 150]);ylim([0 50]);
        xlabel('y [mm]'); ylabel('z [mm]');
        title(sprintf('Det #%d  (\\rho = %.0f mm)', d, sdsep(d)));

        hold on;
        % Layer boundary lines (vertical = z [mm])
        yline(phantom_th,           'w--','LineWidth',1.2);
        yline(phantom_th+skin_th,   'w--','LineWidth',1.2);
        % Source/Detector markers
        src_y = cfg.srcpos(2) * cfg.unitinmm; src_z = cfg.srcpos(3) * cfg.unitinmm;
        det_y = cfg.detpos(d,2)* cfg.unitinmm; det_z = cfg.detpos(d,3)* cfg.unitinmm;
        plot(src_y, src_z,'o','MarkerFaceColor','b','MarkerEdgeColor','w','MarkerSize',8);
        plot(det_y, det_z,'s','MarkerFaceColor','r','MarkerEdgeColor','w','MarkerSize',8);
        hold off; set(gca,'FontSize',11);
    end
    sgtitle(sprintf('PMDF (Y–Z) for Detectors #1–3   [phantom thickness = %d mm]', phantom_th), ...
            'FontWeight','bold','FontSize',13);

    % ----- Save results for this thickness -----
    runres = struct();
    runres.phantom_th = phantom_th;
    runres.sdsep      = sdsep;
    runres.fit_beta   = fit_beta;
    runres.fit_BFi    = fit_BFi;
    runres.DV         = DV;
    runres.mtau       = mtau;
    runres.g2         = g2;    % [det x tau]
    results.run{k}    = runres;

end
