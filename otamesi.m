% MCXCL 動作確認用シンプルスクリプト

clear; clc;

% パスの追加
addpath(genpath('C:/Users/HSME_/OneDrive/ドキュメント/monte/MCXStudio2025/MATLAB/iso2mesh'));
addpath(genpath('C:/Users/HSME_/OneDrive/ドキュメント/monte/MCXStudio2025'));
cd('C:/Users/HSME_/OneDrive/ドキュメント/monte/MCXStudio2025/MCXSuite/mcxcl/bin');

% 基本設定
cfg.nphoton   = 1e6;
cfg.unitinmm  = 1;
cfg.gpuid     = 1;
cfg.seed      = randi([1 2^31-1], 1);
cfg.dim       = [100 100 100];

% ボリュームと媒質定義（全体を媒質1に）
cfg.vol       = ones(cfg.dim);
cfg.mediabyte = 4;
cfg.medianum  = 2;

% 光学特性
% 媒質0: 空気、媒質1: 組織
cfg.prop = [0     0     1   1;
            0.01  1.0   0.9 1.4];

% 光源位置（x, y, z, radius）
cfg.srcpos = [50 50 1 1];
cfg.srcdir = [0 0 1 0];  % z方向

% 検出器位置（x, y, z, radius）
cfg.detpos = [50 50 80 0.5];

% 時間ゲート設定
cfg.tstart = 0;
cfg.tend   = 5e-8;
cfg.tstep  = 5e-9;

cfg.savedetflag = 'dp';  % パス長保存

% シミュレーション実行
[~, det] = mcxcl(cfg);

% パス長データの表示
if isfield(det(1), 'p') && ~isempty(det(1).p)
    disp('Photon pathlength data:');
    disp(det(1).p(1:min(end,5),:));  % 最初の5行だけ表示
else
    warning('No photons detected.');
end
