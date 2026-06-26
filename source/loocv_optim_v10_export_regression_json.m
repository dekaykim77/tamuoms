%% loocv_optim_v10_Final_AllPlots_Complete_WITH_InterpolationWeightImportance
% Copy-paste ready version.
% Added output:
%   1) interpolation_weight_component_importance.csv
%   2) interpolation_weight_grouped_importance.csv
%   3) selected_neighbor_descriptor_summary.csv
%   4) interpolation_weight_grouped_importance.png
%   5) interpolation_weight_component_importance.png
%
% The added section analyzes the LOOCV interpolation weighting function:
% distance, drainage-area similarity, HUC similarity, and USGS gage ID similarity.

clear; clc; close all;
warning('off','all');

% =========================================================================
% [Global Settings]
% =========================================================================
riFile   = 'master_RI_Matrix_new.csv';
metaFile = 'TX_50km_lp3.csv';

% --- Data Filtering ---
FILTER_MIN_N     = 20;
FILTER_REGULATED = 'no';

% --- HUC Level ---
REG_HUC_LEVEL    = 4;

% --- Regression Options ---
REG_RI_MIN = 1.01;
REG_RI_MAX = 2000;
REG_MAX_SAMPLES = 800000;
MIN_HUC_COUNT   = 50;

% --- DA optimization ---
USE_INT_LNRI_LNDA  = true;
OPTIMIZE_DA_POWER  = true;

% --- Optimization knobs ---
NCAND=250; K_GRID=[12]; MIN_EVENT_COUNT=10; T_TRAIN_MAX=2000; TOP_EXTREME_KEEP=1000;
N_SEED=20; N_LOCAL=2; MAX_ITER=120; TOLX=1e-3;
SAMPLE_N_DENS = 250000;

% --- WLS weighting ---
RI_W0_HI=50; PWR_HI=1.5; RI_W0_LO=10; PWR_LO=1.0; W_MAX=50;
USE_FIXED_PARAMS = false;
FIXED_k=12;
FIXED_p=[0.9974; 0.0002; 0.0011; 0.3018; 0.0007; 0.4207; 0.0209; 0.3747];
FIXED_ab=[0.0020; 0.9460];

fprintf('================================================\n');
fprintf('[v10_Final_AllPlots + WeightImportance] HUC%d | OptDA=%d\n', REG_HUC_LEVEL, OPTIMIZE_DA_POWER);

% -------------------------------------------------------------------------
% 1) Load & Filter
% -------------------------------------------------------------------------
opts = detectImportOptions(riFile); opts = setvartype(opts,'string'); try opts.VariableNamingRule='preserve'; catch; end
riTable = readtable(riFile, opts);
optsMeta = detectImportOptions(metaFile); optsMeta = setvartype(optsMeta,'string'); try optsMeta.VariableNamingRule='preserve'; catch; end
metaTable = readtable(metaFile, optsMeta);

n_idx = find(strcmpi(metaTable.Properties.VariableNames,'n'),1);
if ~isempty(n_idx)
    vals = str2double(string(table2array(metaTable(:,n_idx))));
    metaTable = metaTable(isfinite(vals) & (vals > FILTER_MIN_N), :);
end
reg_idx = find(strcmpi(metaTable.Properties.VariableNames,'regulated'),1);
if ~isempty(reg_idx)
    rv = lower(strtrim(string(table2array(metaTable(:,reg_idx)))));
    if strcmpi(FILTER_REGULATED,'no')
        metaTable = metaTable(rv=="no",:);
    elseif strcmpi(FILTER_REGULATED,'yes')
        metaTable = metaTable(rv=="yes",:);
    end
end

riTable.Properties.VariableNames{1}='gage_id';
metaTable.Properties.VariableNames{1}='gage_id';
riTable.gage_id = pad(string(riTable.gage_id),8,'left','0');
metaTable.gage_id = pad(string(metaTable.gage_id),8,'left','0');
joinedTable = innerjoin(metaTable, riTable, 'Keys','gage_id');
n = height(joinedTable);
if n==0, error('No Data'); end

% -------------------------------------------------------------------------
% 2) Matrices
% -------------------------------------------------------------------------
cols = joinedTable.Properties.VariableNames;
lcols = lower(cols);
riCols = setdiff(cols, metaTable.Properties.VariableNames, 'stable');
Y_raw = str2double(table2array(joinedTable(:, riCols)));
T = size(Y_raw,2);
Z_nan = log10(Y_raw);
M = isfinite(Z_nan);

daIdx = find(contains(lcols,'drainage') & contains(lcols,'area'),1);
if isempty(daIdx)
    DA_g=ones(n,1);
else
    DA_g=str2double(joinedTable{:,daIdx});
end
medDA = median(DA_g(isfinite(DA_g)&DA_g>0));
if ~isfinite(medDA), medDA=100; end
DA_g(~isfinite(DA_g)|DA_g<=0)=medDA;
lnDA_g = log(DA_g/medDA);

hucIdx = find(contains(lcols,'huc'),1);
if isempty(hucIdx)
    HUC_ID_g=repmat("000",n,1);
else
    hStr = regexprep(string(joinedTable{:,hucIdx}),'[^0-9]','');
    lens = strlength(hStr);
    hStr(mod(lens,2)==1) = "0"+hStr(mod(lens,2)==1);
    for i=1:n
        if strlength(hStr(i))<REG_HUC_LEVEL
            hStr(i)=pad(hStr(i),REG_HUC_LEVEL,'right','0');
        end
    end
    HUC_ID_g = extractBetween(hStr,1,REG_HUC_LEVEL);
end

latIdx=find(ismember(lcols,{'lat','latitude'}),1);
lonIdx=find(ismember(lcols,{'lon','long','longitude'}),1);
lat=str2double(joinedTable{:,latIdx});
lon=str2double(joinedTable{:,lonIdx});
vg = isfinite(lat)&isfinite(lon);
if any(~vg)
    joinedTable=joinedTable(vg,:);
    Z_nan=Z_nan(vg,:);
    M=M(vg,:);
    lat=lat(vg);
    lon=lon(vg);
    DA_g=DA_g(vg);
    lnDA_g=lnDA_g(vg);
    HUC_ID_g=HUC_ID_g(vg);
    n=height(joinedTable);
end

R=6371;
lat_r=lat*pi/180;
lon_r=lon*pi/180;
dlat=bsxfun(@minus,lat_r,lat_r');
dlon=bsxfun(@minus,lon_r,lon_r');
aa=sin(dlat/2).^2+cos(lat_r).*cos(lat_r').*sin(dlon/2).^2;
D_km=max(R*2*atan2(sqrt(aa),sqrt(1-aa)), 0.1);
LogDist=log(D_km);

% Optimization setup
NCAND=min(NCAND,n-1);
Dtmp=D_km;
Dtmp(eye(n)==1)=Inf;
[~,cand_idx]=mink(Dtmp,NCAND,2);
LogD_c=zeros(n,NCAND);
for i=1:n
    LogD_c(i,:)=LogDist(i,cand_idx(i,:));
end

hucIdx2 = find(contains(lcols,'huc'), 1);
if isempty(hucIdx2)
    HUC = repmat("00000000", n, 1);
else
    HUC = string(joinedTable{:,hucIdx2});
end
for i=1:n
    if strlength(HUC(i))<8
        HUC(i)=pad(HUC(i),8,'left','0');
    end
end
HUC_Char = char(HUC);
HUC4 = string(HUC_Char(:,1:min(4,size(HUC_Char,2))));
HUC8 = string(HUC_Char(:,1:min(8,size(HUC_Char,2))));
Is_HUC4 = double(HUC4 == HUC4');
Is_HUC8 = double(HUC8 == HUC8');
GageID_Char = char(string(joinedTable.gage_id));
ID_Len = zeros(n,n);
for i=1:n
    m_=(GageID_Char==GageID_Char(i,:));
    ID_Len(:,i)=sum(cumprod(m_,2),2);
end

IDL_c=zeros(n,NCAND);
H8_c=zeros(n,NCAND);
H4_c=zeros(n,NCAND);
DlogDA_c=zeros(n,NCAND);
AbsDeltaLogDA=abs(bsxfun(@minus,log(DA_g),log(DA_g)'));
LogDA_Norm=log(DA_g/medDA);
for i=1:n
    idx=cand_idx(i,:);
    IDL_c(i,:)=ID_Len(i,idx);
    H8_c(i,:)=Is_HUC8(i,idx);
    H4_c(i,:)=Is_HUC4(i,idx);
    DlogDA_c(i,:)=AbsDeltaLogDA(i,idx);
end

cnt_ev=sum(M,1);
max_ev=max(Z_nan,[],1,'omitnan');
max_ev(~isfinite(max_ev))=-Inf;
dp=find(cnt_ev>=MIN_EVENT_COUNT);
[~,ih]=sort(max_ev,'descend');
ih=ih(1:min(TOP_EXTREME_KEEP,numel(ih)));
rng(1);
if numel(dp)>T_TRAIN_MAX
    dp=dp(randperm(numel(dp),T_TRAIN_MAX));
end
ev_tr=unique([dp(:); ih(:)]);
ev_tr=sort(ev_tr);
Ztr=Z_nan(:,ev_tr);
Mtr=isfinite(Ztr);
Ztr0=Ztr;
Ztr0(~Mtr)=0;
[oi, ot]=find(Mtr);
olin=sub2ind([n,numel(ev_tr)],oi,ot);
lobs=Ztr(olin);
sumZtr=sum(Ztr,1,'omitnan');
cntZtr=sum(Mtr,1);
mug=mean(lobs,'omitnan');
so=sumZtr(ot).';
co=cntZtr(ot).';
cex=max(co-1,0);
muex=mug*ones(size(lobs));
msk=(co>1);
muex(msk)=(so(msk)-lobs(msk))./(co(msk)-1);

P=struct('n',n,'NCAND',NCAND,'cand_idx',cand_idx,'LogD_c',LogD_c, ...
    'IDL_c',IDL_c,'H8_c',H8_c,'H4_c',H4_c,'DlogDA_c',DlogDA_c, ...
    'LogDA_Norm',LogDA_Norm,'Z0',Ztr0,'M',Mtr,'sumZ',sumZtr, ...
    'cntZ',cntZtr,'obs_lin',olin,'log_obs',lobs,'mu_global',mug, ...
    'mu_excl_raw_obs',muex,'cnt_excl_obs',cex);

% -------------------------------------------------------------------------
% 6) Optimization (LOOCV Shrinkage)
% -------------------------------------------------------------------------
fprintf('Optimization running...\n');
best = struct('cost', Inf, 'k', NaN, 'q', [], 'a', 0, 'b', 1);
opt = optimset('Display','off', 'TolX', TOLX, 'MaxIter', MAX_ITER);

if USE_FIXED_PARAMS
    best.k=FIXED_k;
    best.q=log(FIXED_p);
    [c,a,b]=obj_event_shrinkage(best.q,best.k,P);
    best.cost=c;
    best.a=a;
    best.b=b;
else
    for kk=1:numel(K_GRID)
        k=min(K_GRID(kk),n-1);
        Qs=zeros(8,N_SEED);
        Cs=Inf(1,N_SEED);
        for s=1:N_SEED
             p_rnd=[10^(log10(0.3)+rand*1.2); 10^(-3+rand*2.7); 10^(-3+rand*3.3); 10^(-2+rand*2.4); 10^(-3+rand*3.3); 10^(-2+rand*2.4); 10^(-1.7+rand*1.7); 10^(-0.3+rand*1.78)];
             q0=log(p_rnd);
             Qs(:,s)=q0;
             Cs(s)=obj_event_shrinkage(q0,k,P);
        end
        [~,ord]=sort(Cs);
        sids=ord(1:min(N_LOCAL,numel(ord)));
        for si=1:numel(sids)
            [q_opt,c_opt]=fminsearch(@(q) obj_event_shrinkage(q,k,P),Qs(:,sids(si)),opt);
            if c_opt<best.cost
                [~,a,b]=decode_ab(q_opt,k,P);
                best.cost=c_opt;
                best.k=k;
                best.q=q_opt;
                best.a=a;
                best.b=b;
            end
        end
    end
end
fprintf('Best cost=%.5f, k=%d\n', best.cost, best.k);

% -------------------------------------------------------------------------
% 6b) NEW: Interpolation weight-factor importance
% -------------------------------------------------------------------------
fprintf('================================================\n');
fprintf('Analyzing interpolation weight factors...\n');

[InterpolationImportanceTable, SelectedNeighborDescriptorTable, ...
    GroupedInterpolationImportanceTable, WeightParameterTable] = ...
    analyze_interpolation_weight_importance(best, P);

disp(WeightParameterTable);
disp(InterpolationImportanceTable);
disp(GroupedInterpolationImportanceTable);
disp(SelectedNeighborDescriptorTable);

writetable(WeightParameterTable, 'interpolation_weight_parameters.csv');
writetable(InterpolationImportanceTable, 'interpolation_weight_component_importance.csv');
writetable(GroupedInterpolationImportanceTable, 'interpolation_weight_grouped_importance.csv');
writetable(SelectedNeighborDescriptorTable, 'selected_neighbor_descriptor_summary.csv');

plot_interpolation_importance(GroupedInterpolationImportanceTable, ...
    'interpolation_weight_grouped_importance.png', ...
    'Grouped importance of interpolation weight factors');

plot_interpolation_importance(InterpolationImportanceTable(:, {'Component','RelativeWeightWeightedContribution'}), ...
    'interpolation_weight_component_importance.png', ...
    'Component importance of interpolation weight factors');

fprintf('Saved: interpolation_weight_parameters.csv\n');
fprintf('Saved: interpolation_weight_component_importance.csv\n');
fprintf('Saved: interpolation_weight_grouped_importance.csv\n');
fprintf('Saved: selected_neighbor_descriptor_summary.csv\n');
fprintf('Saved: interpolation_weight_grouped_importance.png\n');
fprintf('Saved: interpolation_weight_component_importance.png\n');

% -------------------------------------------------------------------------
% 7) Final LOOCV
% -------------------------------------------------------------------------
W=build_W_sparse(exp(best.q),best.k,P);
sumZ=sum(Z_nan,1,'omitnan');
cntZ=sum(M,1);
[oi, ot]=find(M);
lobs_f=Z_nan(sub2ind([n,T],oi,ot));
mug_f=mean(lobs_f,'omitnan');
lpred_cv=NaN(numel(lobs_f),1,'single');
log_pred_full = NaN(n,T,'single');
CHUNK=1200;
ts=exp(best.q(7));
te=exp(best.q(8));
for c1=1:CHUNK:T
    c2=min(T,c1+CHUNK-1);
    cols=c1:c2;
    Zc=Z_nan(:,cols);
    Mc=isfinite(Zc);
    Zc0=Zc;
    Zc0(~Mc)=0;
    num=W*Zc0;
    den=W*double(Mc);

    cnt_c = cntZ(cols);
    sum_c = sumZ(cols);
    mu_ev = (cnt_c./(cnt_c+te)).*(sum_c./max(cnt_c,1)) + (te./(cnt_c+te)).*mug_f;
    lp = repmat(mu_ev, n, 1);
    use_f = (den > 0);
    lam_f = den(use_f)./(den(use_f)+ts);
    lp(use_f) = lam_f.*(num(use_f)./den(use_f)) + (1-lam_f).*lp(use_f);
    log_pred_full(:,cols) = best.a + best.b * lp;

    sel=(ot>=c1)&(ot<=c2);
    if ~any(sel), continue; end
    ii=oi(sel);
    tt=ot(sel);
    y=lobs_f(sel);
    tloc=tt-c1+1;
    lin=sub2ind([n,numel(cols)],ii,tloc);
    do=den(lin);
    no=num(lin);
    co=cntZ(tt).';
    so=sumZ(tt).';
    mx=mug_f*ones(size(y));
    msk=(co>1);
    mx(msk)=(so(msk)-y(msk))./(co(msk)-1);
    cx=max(co-1,0);
    mev=(cx./(cx+te)).*mx + (te./(cx+te)).*mug_f;
    pr=mev;
    use=(do>0);
    lam=do(use)./(do(use)+ts);
    pr(use)=lam.*(no(use)./do(use))+(1-lam).*mev(use);
    lpred_cv(sel)=best.a+best.b*pr;
end

rmse_full=sqrt(mean((lpred_cv-lobs_f).^2,'omitnan'));
r2_full=1-sum((lpred_cv-lobs_f).^2,'omitnan')/sum((lobs_f-mean(lobs_f,'omitnan')).^2,'omitnan');

% -------------------------------------------------------------------------
% Plot 1: Density/Scatter
% -------------------------------------------------------------------------
obs_lin_full = sub2ind([n, T], oi, ot);
if numel(obs_lin_full) > SAMPLE_N_DENS
    rng(2);
    pick = randperm(numel(obs_lin_full), SAMPLE_N_DENS);
else
    pick = 1:numel(obs_lin_full);
end
log_obs_vec  = double(lobs_f(pick));
log_pred_vec = double(log_pred_full(obs_lin_full(pick)));
obs_vec  = 10.^log_obs_vec;
pred_vec = 10.^log_pred_vec;

figure('Color','w','Position',[50 50 900 750],'Name','Figure 1: Density/Scatter');
binscatter(log10(obs_vec), log10(pred_vec), [120 120]);
ax = gca; ax.ColorScale = 'log';
colormap jet; colorbar; hold on;
plot([0 3],[0 3],'k--','LineWidth',1.5);
axis square; grid on; xlim([0 3]); ylim([0 3]);
title(sprintf('Density (log10) | RMSE=%.3f, R^2=%.3f', rmse_full, r2_full));

% -------------------------------------------------------------------------
% 9) B Regression (Optimized DA Power)
% -------------------------------------------------------------------------
fprintf('================================================\n');
fprintf('B Regression (Optimizing DA Power)...\n');
RI_obs=10.^double(Z_nan(sub2ind([n,T],oi,ot)));
RI_cv=10.^double(lpred_cv);
lnDA_pair=lnDA_g(oi);
HUC_ID_pair=HUC_ID_g(oi);

mu=str2double(joinedTable.mu(oi));
sig=str2double(joinedTable.sigma(oi));
sk=str2double(joinedTable.skew(oi));
q100=str2double(joinedTable.Q100_cfs(oi));
p=1-1./max(RI_obs,1.0001);
p=min(max(p,1e-10),1-1e-10);
lq=lp3_log10_quantile_monotone(p,mu,sig,sk);
ratio_true=(10.^lq)./q100;

good=isfinite(RI_obs)&(RI_obs>REG_RI_MIN)&isfinite(ratio_true)&(ratio_true>0)&isfinite(lnDA_pair);
RIf=RI_obs(good);
ratf=ratio_true(good);
lndf=lnDA_pair(good);
hucf=HUC_ID_pair(good);
if numel(RIf)>REG_MAX_SAMPLES
    idx=randperm(numel(RIf),REG_MAX_SAMPLES);
    RIf=RIf(idx);
    ratf=ratf(idx);
    lndf=lndf(idx);
    hucf=hucf(idx);
end

[hucFit, hCats, bCat]=collapse_huc(hucf, MIN_HUC_COUNT);
y_reg=log(ratf);

best_da_p = 2.0;
if OPTIMIZE_DA_POWER
    cost_fun = @(p) regression_obj_da(p, RIf, lndf, hucFit, hCats, bCat, y_reg, USE_INT_LNRI_LNDA);
    [best_da_p, min_err] = fminbnd(cost_fun, 0.1, 6.0);
    fprintf('   -> Optimized DA Power: p = %.4f (Error=%.4f)\n', best_da_p, min_err);
else
    fprintf('   -> Using Fixed DA Power: p = 2.0\n');
end

[X, w] = build_X_and_W(best_da_p, RIf, lndf, hucFit, hCats, bCat, USE_INT_LNRI_LNDA);
beta=(X'*(w.*X))\(X'*(w.*y_reg));
[yhat, R2w]=wls_predict_R2(X,y_reg,w,beta);

fprintf('B Regression R2w=%.4f (Double Log + DA^%.2f)\n', R2w, best_da_p);

% -------------------------------------------------------------------------
% Export RI-to-Q ratio regression model for TAMU-OMS web app
% -------------------------------------------------------------------------
% The web app expects this JSON to evaluate Q(RI)/Q100 at a target bridge
% using the same feature construction as build_X_ActiveDA_Optimized():
%   llRI = log(log(RI)) - log(log(100))
%   y = ln(Q/Q100) = X * beta
%   Q/Q100 = exp(y)
% where X includes llRI, optional llRI*lnDA, llRI*abs(lnDA)^p, and
% HUC-category interaction terms.
regressionModel = struct();
regressionModel.model_name = 'TAMU_OMS_RI_to_Q_ratio_WLS_OptDA';
regressionModel.model_type = 'ri_to_q_ratio_regression';
regressionModel.response = 'ln_Q_over_Q100';
regressionModel.formula = 'ln(Q/Q100) = beta * [llRI, llRI*lnDA, llRI*abs(lnDA)^p, llRI*HUC_dummy_terms]';
regressionModel.llRI_definition = 'llRI = log(log(RI)) - log(log(100))';
regressionModel.lnDA_definition = 'lnDA = log(DA / median_DA)';
regressionModel.huc_level = REG_HUC_LEVEL;
regressionModel.da_power = best_da_p;
regressionModel.use_interaction_lnri_lnda = USE_INT_LNRI_LNDA;
regressionModel.median_drainage_area_sqmi = medDA;
regressionModel.beta = beta(:)';
regressionModel.r2w = R2w;
regressionModel.min_huc_count = MIN_HUC_COUNT;
regressionModel.reg_ri_min = REG_RI_MIN;
regressionModel.reg_ri_max = REG_RI_MAX;
regressionModel.base_huc_category = char(string(bCat));
regressionModel.huc_categories = cellstr(string(hCats(:)))';
regressionModel.huc_dummy_categories = cellstr(string(hCats(string(hCats) ~= string(bCat))))';

featureNames = {'llRI'};
if USE_INT_LNRI_LNDA
    featureNames{end+1} = 'llRI_x_lnDA';
end
featureNames{end+1} = sprintf('llRI_x_abs_lnDA_power_%.6g', best_da_p);
for ii = 1:numel(regressionModel.huc_dummy_categories)
    featureNames{end+1} = ['llRI_x_HUC_' char(regressionModel.huc_dummy_categories{ii})];
end
regressionModel.feature_names = featureNames;

try
    jsonText = jsonencode(regressionModel, 'PrettyPrint', true);
catch
    jsonText = jsonencode(regressionModel);
end
fid = fopen('ri_to_q_regression_model.json', 'w');
if fid < 0
    warning('Could not open ri_to_q_regression_model.json for writing.');
else
    fwrite(fid, jsonText, 'char');
    fclose(fid);
    fprintf('Saved: ri_to_q_regression_model.json\n');
end


% -------------------------------------------------------------------------
% Plot 2: All Curves
% -------------------------------------------------------------------------
figure('Color','w','Position',[70 70 1100 750], 'Name','Figure 2: All Regression Curves');
binscatter(RIf, ratf, [150 150]);
ax=gca; ax.ColorScale='log';
set(gca,'XScale','log','YScale','log');
colormap(gray); caxis([1 100]); hold on; grid on;

RIg=logspace(log10(1.01),log10(2000),300)';
med_lnDA = median(lndf);
lnd_g = med_lnDA * ones(size(RIg));

nCats = numel(hCats);
cols = turbo(nCats);
fprintf('Plotting %d curves (one for each HUC)...\n', nCats);

for k = 1:nCats
    thisCat = hCats(k);
    hg_vec = repmat(thisCat, numel(RIg), 1);
    Xg = build_X_ActiveDA_Optimized(RIg, lnd_g, hg_vec, hCats, bCat, USE_INT_LNRI_LNDA, best_da_p);
    qhat = exp(Xg * beta);
    lw = 1.5;
    lineStyle = '-';
    dispName = sprintf('HUC %s', thisCat);
    if thisCat == bCat
        lw = 3.0;
        dispName = [dispName ' (Base)'];
    end
    plot(RIg, qhat, 'Color', cols(k,:), 'LineWidth', lw, 'LineStyle', lineStyle, 'DisplayName', dispName);
end

title(sprintf('Optimized DA (p=%.2f) Curves by HUC (at Median DA) | R2=%.3f', best_da_p, R2w));
xlabel('RI (years)');
ylabel('Ratio Q/Q100');
legend('Location','eastoutside','NumColumns',1,'Interpreter','none');
ylim([0.05 10]);

% -------------------------------------------------------------------------
% Plot 3: Obs vs CV
% -------------------------------------------------------------------------
good_apply = isfinite(RI_obs) & isfinite(RI_cv) & (RI_obs>=REG_RI_MIN) & (RI_cv>=REG_RI_MIN) & isfinite(lnDA_pair);
RI_obs_a = RI_obs(good_apply);
RI_cv_a = RI_cv(good_apply);
lnDA_a = lnDA_pair(good_apply);
HUC_ID_a = map_huc3_to_fit_cats(HUC_ID_pair(good_apply), hCats, bCat);

ratio_true_a = ratio_true(good_apply);
Vratio_obs   = ratio_true_a .^ 0.35;

X_cv = build_X_ActiveDA_Optimized(RI_cv_a, lnDA_a, HUC_ID_a, hCats, bCat, USE_INT_LNRI_LNDA, best_da_p);
Vratio_cv  = exp(X_cv * beta) .^ 0.35;

x = Vratio_obs;
y2 = Vratio_cv;
valid = (x>0) & (y2>0);
x = x(valid);
y2 = y2(valid);
rho = corr(x, y2);

figure('Color','w','Position',[120 120 980 720], 'Name','Figure 3 (Obs vs CV)');
binscatter(x, y2, [200 200]);
ax = gca; ax.ColorScale = 'log';
set(gca,'XScale','log','YScale','log');
grid on; box on; axis square;
lims = [prctile([x;y2],0.1) prctile([x;y2],99.9)];
lims(1) = max(lims(1), 1e-4);
xlim(lims); ylim(lims); hold on; plot(lims, lims, 'k-');
xlabel('Vratio_{obs}');
ylabel('Vratio_{cv}');
title(sprintf('Obs vs CV (OptDA) | \\rho=%.2f', rho));
colormap jet;

% -------------------------------------------------------------------------
% Plot 4: Error
% -------------------------------------------------------------------------
err = x - y2;
figure('Color','w','Position',[160 160 980 520], 'Name','Figure 4 (Error Hist)');
histogram(err, 70, 'Normalization','probability');
grid on; box on;
xlabel('Error: V_{obs} - V_{cv}');
ylabel('Frequency');
title(sprintf('Error Hist | Mean=%.3f, SD=%.3f', mean(err), std(err)));

fprintf('Done. All plots generated.\n');

%% ========================================================================
% Helper Functions for Regression Optimization
% ========================================================================
function err = regression_obj_da(p, RI, lnDA, HUC, cats, baseCat, y, useInt)
    [X, w] = build_X_and_W(p, RI, lnDA, HUC, cats, baseCat, useInt);
    WX = w .* X;
    Wy = w .* y;
    XtWX = X' * WX;
    XtWy = X' * Wy;
    if rcond(XtWX) < 1e-12
        err = Inf;
        return;
    end
    beta = XtWX \ XtWy;
    yhat = X * beta;
    err = sqrt(sum(w .* (y - yhat).^2) / sum(w));
end

function [X, w] = build_X_and_W(p, RI, lnDA, HUC, cats, baseCat, useInt)
    X = build_X_ActiveDA_Optimized(RI, lnDA, HUC, cats, baseCat, useInt, p);
    RI_W0_HI=50; PWR_HI=1.5; RI_W0_LO=10; PWR_LO=1.0; W_MAX=50;
    w_hi = (max(RI, RI_W0_HI)./RI_W0_HI).^PWR_HI;
    w_lo = (RI_W0_LO./min(RI, RI_W0_LO)).^PWR_LO;
    w = w_hi.*w_lo;
    w = min(w, W_MAX);
    w = w/mean(w);
end

function X = build_X_ActiveDA_Optimized(RI, lnDA, HUC, cats, baseCat, useInt, p)
    llRI = log(log(RI)) - log(log(100));
    X = [llRI];
    if useInt
        X = [X, llRI.*lnDA];
    end
    X = [X, llRI .* (abs(lnDA).^p)];
    H = make_huc_dummy(HUC, cats, baseCat);
    X = [X, llRI.*H];
end

%% ========================================================================
% General Helper Functions
% ========================================================================
function [hOut, cats, bCat]=collapse_huc(hIn, minC)
    [u,~,ic]=unique(hIn);
    c=accumarray(ic,1);
    r=u(c<minC);
    hOut=hIn;
    hOut(ismember(hOut,r))="OTHER";
    [u2,~,ic2]=unique(hOut);
    [~,im]=max(accumarray(ic2,1));
    bCat=u2(im);
    cats=u2;
end

function H=make_huc_dummy(hv,cats,bc)
    cn=cats(cats~=bc);
    H=double(string(hv)==cn');
end

function HUC_mapped = map_huc3_to_fit_cats(HUC_raw, cats, baseCat)
    HUC_mapped = HUC_raw;
    unknown = ~ismember(HUC_mapped, cats);
    if any(cats=="OTHER")
        HUC_mapped(unknown)="OTHER";
    else
        HUC_mapped(unknown)=baseCat;
    end
end

function [cost,a,b]=obj_event_shrinkage(q,k,P)
    p=exp(q);
    W=build_W_sparse(p,k,P);
    num=W*P.Z0;
    den=W*double(P.M);
    do=den(P.obs_lin);
    no=num(P.obs_lin);
    cx=P.cnt_excl_obs;
    mev=(cx./(cx+p(8))).*P.mu_excl_raw_obs+(p(8)./(cx+p(8))).*P.mu_global;
    pr=mev;
    u=(do>0);
    lam=do(u)./(do(u)+p(7));
    pr(u)=lam.*(no(u)./do(u))+(1-lam).*mev(u);
    [a,b]=fit_affine(pr,P.log_obs);
    r=(a+b*pr)-P.log_obs;
    cost=sqrt(mean(r.^2,'omitnan'));
end

function W=build_W_sparse(p,k,P)
    n=P.n;
    av=p(1)*exp(-p(2)*P.LogDA_Norm);
    LW=-av(P.cand_idx).*P.LogD_c + p(3)*P.IDL_c + p(4)*P.H8_c + p(5)*P.H4_c - p(6)*P.DlogDA_c;
    [LWs,idx]=sort(LW,2,'descend');
    LWt=LWs(:,1:k);
    idx=idx(:,1:k);
    rr=repmat((1:n)',1,k);
    lin=sub2ind([n,P.NCAND],rr,idx);
    V=exp(LWt-max(LWt,[],2));
    V=V./sum(V,2);
    W=sparse(rr(:),P.cand_idx(lin),V(:),n,n);
end

function [a,b]=fit_affine(x,y)
    mx=mean(x,'omitnan');
    my=mean(y,'omitnan');
    vx=mean((x-mx).^2,'omitnan');
    if vx<1e-12
        b=1;
    else
        b=mean((x-mx).*(y-my),'omitnan')/vx;
    end
    a=my-b*mx;
end

function [p,a,b]=decode_ab(q,k,P)
    p=exp(q);
    [~,a,b]=obj_event_shrinkage(q,k,P);
end

function [yh,R2]=wls_predict_R2(X,y,w,b)
    yh=X*b;
    yb=sum(w.*y)/sum(w);
    R2=1-sum(w.*(y-yh).^2)/max(sum(w.*(y-yb).^2),eps);
end

function lq=lp3_log10_quantile_monotone(p,mu,sig,sk)
    p=p(:);
    mu=mu(:);
    sig=sig(:);
    sk=sk(:);
    lq=NaN(size(p));
    n0=abs(sk)<1e-6;
    if any(n0)
        lq(n0)=mu(n0)+sig(n0).*sqrt(2).*erfinv(2*p(n0)-1);
    end
    u=~n0;
    if any(u)
        g=sk(u);
        s=sig(u);
        m=mu(u);
        pp=p(u);
        a=4./g.^2;
        b=0.5.*s.*g;
        xi=m-2*s./g;
        pp(b<0)=1-pp(b<0);
        lq(u)=xi+b.*gammaincinv(pp,a);
    end
end

%% ========================================================================
% NEW Helper Functions: interpolation weight-factor importance
% ========================================================================
function [Tcomp, Tdesc, Tgroup, Tparam] = analyze_interpolation_weight_importance(best, P)
    pW = exp(best.q);
    k  = best.k;
    n  = P.n;

    % Same component structure as build_W_sparse()
    av = pW(1) * exp(-pW(2) * P.LogDA_Norm);

    C_distance = -av(P.cand_idx) .* P.LogD_c;
    C_id       =  pW(3) * P.IDL_c;
    C_huc8     =  pW(4) * P.H8_c;
    C_huc4     =  pW(5) * P.H4_c;
    C_da       = -pW(6) * P.DlogDA_c;

    LW_full = C_distance + C_id + C_huc8 + C_huc4 + C_da;

    % Use only top-k neighbors actually used in W
    [LW_sorted, idx_sorted] = sort(LW_full, 2, 'descend'); %#ok<ASGLU>
    idx_top = idx_sorted(:, 1:k);
    rr = repmat((1:n)', 1, k);
    lin_top = sub2ind([n, P.NCAND], rr, idx_top);

    LWk = LW_full(lin_top);
    LWk_mat = reshape(LWk, n, k);
    Wraw = exp(LWk_mat - max(LWk_mat, [], 2));
    Wnorm = Wraw ./ sum(Wraw, 2);
    w_flat = Wnorm(:);

    Cd   = C_distance(lin_top); Cd   = Cd(:);
    Cid  = C_id(lin_top);       Cid  = Cid(:);
    Ch8  = C_huc8(lin_top);     Ch8  = Ch8(:);
    Ch4  = C_huc4(lin_top);     Ch4  = Ch4(:);
    Cda  = C_da(lin_top);       Cda  = Cda(:);

    compMat = [Cd, Cid, Ch8, Ch4, Cda];

    meanSigned = mean(compMat, 1, 'omitnan')';
    meanAbs    = mean(abs(compMat), 1, 'omitnan')';
    relMeanAbs = meanAbs ./ sum(meanAbs);

    wMeanSigned = NaN(5,1);
    wMeanAbs = NaN(5,1);
    for j=1:5
        v = compMat(:,j);
        ok = isfinite(v) & isfinite(w_flat);
        wMeanSigned(j) = sum(w_flat(ok).*v(ok)) / sum(w_flat(ok));
        wMeanAbs(j)    = sum(w_flat(ok).*abs(v(ok))) / sum(w_flat(ok));
    end
    relWMeanAbs = wMeanAbs ./ sum(wMeanAbs);

    Component = [
        "Distance penalty";
        "USGS gage ID similarity";
        "Same HUC8 bonus";
        "Same HUC4 bonus";
        "Drainage-area dissimilarity penalty"
    ];

    ScoreFormula = [
        "-a_i * log(distance)";
        "+ p3 * ID prefix similarity";
        "+ p4 * I(same HUC8)";
        "+ p5 * I(same HUC4)";
        "- p6 * abs(delta log drainage area)"
    ];

    Parameter = [NaN; pW(3); pW(4); pW(5); pW(6)];

    Tcomp = table(Component, ScoreFormula, Parameter, meanSigned, wMeanSigned, ...
        meanAbs, relMeanAbs, wMeanAbs, relWMeanAbs, ...
        'VariableNames', {'Component','ScoreFormula','Parameter', ...
        'MeanSignedContribution','WeightWeightedSignedContribution', ...
        'MeanAbsContribution','RelativeMeanAbsContribution', ...
        'WeightWeightedMeanAbsContribution','RelativeWeightWeightedContribution'});

    Tcomp = sortrows(Tcomp, 'RelativeWeightWeightedContribution', 'descend');

    % Grouped summary for presentation
    rel_distance = get_component_value(Tcomp, "Distance penalty");
    rel_id       = get_component_value(Tcomp, "USGS gage ID similarity");
    rel_huc8     = get_component_value(Tcomp, "Same HUC8 bonus");
    rel_huc4     = get_component_value(Tcomp, "Same HUC4 bonus");
    rel_da       = get_component_value(Tcomp, "Drainage-area dissimilarity penalty");

    ComponentGroup = [
        "Distance";
        "Drainage-area similarity";
        "HUC similarity";
        "USGS gage ID similarity"
    ];

    RelativeContribution = [
        rel_distance;
        rel_da;
        rel_huc8 + rel_huc4;
        rel_id
    ];

    Tgroup = table(ComponentGroup, RelativeContribution, ...
        'VariableNames', {'Component','RelativeWeightWeightedContribution'});
    Tgroup = sortrows(Tgroup, 'RelativeWeightWeightedContribution', 'descend');

    % Descriptor summary for selected top-k neighbors
    topDistance_km = exp(P.LogD_c(lin_top));
    topDlogDA      = P.DlogDA_c(lin_top);
    topIDL         = P.IDL_c(lin_top);
    topH8          = P.H8_c(lin_top);
    topH4          = P.H4_c(lin_top);

    Descriptor = [
        "Distance among selected top-k neighbors, km";
        "abs(delta log drainage area) among selected top-k neighbors";
        "USGS gage ID common-prefix length among selected top-k neighbors";
        "Same HUC8 fraction among selected top-k neighbors";
        "Same HUC4 fraction among selected top-k neighbors";
        "Final normalized neighbor weight among selected top-k neighbors"
    ];

    Mean = [
        mean(topDistance_km(:), 'omitnan');
        mean(topDlogDA(:),      'omitnan');
        mean(topIDL(:),         'omitnan');
        mean(topH8(:),          'omitnan');
        mean(topH4(:),          'omitnan');
        mean(w_flat(:),         'omitnan')
    ];

    Median = [
        median(topDistance_km(:), 'omitnan');
        median(topDlogDA(:),      'omitnan');
        median(topIDL(:),         'omitnan');
        median(topH8(:),          'omitnan');
        median(topH4(:),          'omitnan');
        median(w_flat(:),         'omitnan')
    ];

    P10 = [
        prctile(topDistance_km(:), 10);
        prctile(topDlogDA(:),      10);
        prctile(topIDL(:),         10);
        prctile(topH8(:),          10);
        prctile(topH4(:),          10);
        prctile(w_flat(:),         10)
    ];

    P90 = [
        prctile(topDistance_km(:), 90);
        prctile(topDlogDA(:),      90);
        prctile(topIDL(:),         90);
        prctile(topH8(:),          90);
        prctile(topH4(:),          90);
        prctile(w_flat(:),         90)
    ];

    Tdesc = table(Descriptor, Mean, Median, P10, P90);

    ParameterName = [
        "p1: base distance-decay multiplier";
        "p2: target-DA adjustment of distance decay";
        "p3: USGS gage ID similarity coefficient";
        "p4: same HUC8 bonus coefficient";
        "p5: same HUC4 bonus coefficient";
        "p6: drainage-area dissimilarity penalty coefficient";
        "p7: neighbor shrinkage parameter";
        "p8: event-mean shrinkage parameter";
        "k: number of selected neighbors"
    ];

    EstimatedValue = [pW(:); k];

    Interpretation = [
        "controls baseline strength of distance penalty";
        "allows distance penalty to vary with target drainage area";
        "positive bonus for longer common USGS ID prefix";
        "positive bonus if target and neighbor are in same HUC8";
        "positive bonus if target and neighbor are in same HUC4";
        "positive penalty for larger abs(delta log DA)";
        "shrinks neighbor mean toward event mean when neighbor support is weak";
        "shrinks event mean toward global mean when event sample size is weak";
        "top-k neighbors retained after scoring candidate gauges"
    ];

    Tparam = table(ParameterName, EstimatedValue, Interpretation);
end

function val = get_component_value(Tcomp, name)
    idx = strcmp(string(Tcomp.Component), string(name));
    if any(idx)
        val = Tcomp.RelativeWeightWeightedContribution(find(idx,1));
    else
        val = 0;
    end
end

function plot_interpolation_importance(T, outFile, plotTitle)
    % Accept either grouped table or component table.
    names = string(T{:,1});
    vals  = T{:,2};
    [vals, ord] = sort(vals, 'ascend');
    names = names(ord);

    figure('Color','w','Position',[180 180 900 520], 'Name', plotTitle);
    barh(vals, 'FaceColor', [0.25 0.45 0.70]);
    set(gca, 'YTick', 1:numel(names), 'YTickLabel', names);
    xlabel('Relative contribution to final neighbor-weight score');
    title(plotTitle, 'Interpreter','none');
    grid on; box on;
    xlim([0, max(vals)*1.20 + eps]);
    for i=1:numel(vals)
        text(vals(i)+max(vals)*0.02+eps, i, sprintf('%.1f%%', vals(i)*100), ...
            'VerticalAlignment','middle', 'FontSize',9);
    end
    set(gca,'FontSize',10);
    saveas(gcf, outFile);
end
