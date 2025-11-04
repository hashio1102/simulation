%%ここでkf^2を出す

function kf2=compute_speckle_contrast(g1,tau,expT)
%% Computes the fundamental speckle contrast
%=== 概要 ======================================================================
% 基本（fundamental）スペックルコントラストの二乗 K_f^2 を計算する。
% g1(τ) の二乗を、露光時間 expT 内での線形ランプ（積分カーネル）で重み付け積分し、
% K_f^2 = (2/expT) * ∫_0^{expT} g1(τ)^2 * (1 - τ/expT) dτ を数値積分で求める。
%==============================================================================

% author: Mitchell Robinson (robinson.mitchell.b <at> gmail.com)

% Inputs
% g1: Matrix of g1 curves of size [nTau,nSDS]
%      g1(τ) 曲線の行列（行: τサンプル数 nTau、列: SDS ごとの系列）
% tau: Array of autocorrelation lags of size [1,nTau]
%      自己相関の遅延時間 τ の配列（サイズ [1, nTau]）
% expT: Exposure time used to make the contrast measurement
%      コントラスト計算に用いる露光時間（秒）

% Outputs
% kf2: Fundamental squared speckle contrast of size [1,nSDS]
%      基本スペックルコントラストの二乗 K_f^2（各 SDS について 1 要素）

arguments
    g1 double
    tau double
    expT (1,1) double
end

%=== g1 の行数（τサンプル数）と tau の長さが一致するかを確認 ====================
if ~(size(g1,1)==size(tau,2))
    error('Length of the correlation function array should match the length of the tau array for speckle contrast calculations');
end

%=== 露光時間 expT が tau 配列に含まれているかをチェック ========================
if sum(tau==expT)==0
    % Add the exposure time into the tau array
    %--- expT を tau に挿入して昇順に整列し、g1 も補間して合わせる ---------------
    tauNew=sort([tau,expT]);
    g1New=zeros([length(tauNew),size(g1,2)]);
    for g1_iter=1:size(g1,2)
        g1New(:,g1_iter)=interp1(tau,g1(:,g1_iter),tauNew);
    end
    
    % Replace the tau and g1 arrays
    %--- 以降の計算のため、tau/g1 を更新 ---------------------------------------
    tau=tauNew;
    g1=g1New;
end

%=== 露光時間 expT に最も近いインデックスを取得（積分上限に使用） ===============
[~,exptInd]=min(abs(tau-expT));

%=== 0 ～ expT の範囲に対応する τ と g1 を抽出 ==================================
selIndex=1:exptInd;
selTau=tau(selIndex);
selg1=g1(selIndex,:);

%=== 積分ランプ関数（1 - τ/expT）を生成 =======================================
%    露光時間内で後半ほど寄与が小さくなる三角形カーネル
integrationRamp=1-selTau/expT;

%=== スペックルコントラストの二乗 K_f^2 を計算（台形則で数値積分） ==============
%    K_f^2 = (2/expT) * ∫ g1(τ)^2 * (1 - τ/expT) dτ
%    selg1.^2 .* integrationRamp' は [nTau×nSDS] の要素積
kf2=2./expT*trapz(selTau',selg1.^2.*integrationRamp',1);
end
