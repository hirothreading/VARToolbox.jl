function gen_phase10(outdir, root)
% Golden-master fixtures for Phase 10: v4.0 behaviour that Phase 9 missed.
%
% Runs VAR Toolbox 4.0 (v4dot0/, upstream ambropo/VAR-Toolbox@36e706a).
%
%   * SignRestrictions / SR after an IV stage -- rotation basis is the
%     full-sample VCV (not sigma_b) and C\Biv is normalised, so B*B' = sigma
%     and FEVDs sum to 100
%   * recover_B (exog)  -- impact scaled to a one-s.d. shock
%   * OLSmodel          -- tprob is NaN when any t-statistic is non-finite
%   * CorrTable         -- whole upper triangle blanked; NaN rows
%
% Draws are recorded without a shim: the generator is reset to the same seed
% and the documented call sequence (dy-1 vectors randn(dy,1), then one
% randn(dy-1), per attempted rotation) is replayed.
%
% Usage:  gen_phase10('/abs/path/to/test/fixtures'[, '/abs/path/to/v4dot0'])

if ~exist('outdir','var'); error('gen_phase10: outdir is required'); end
if ~exist('root','var'); root = '/Users/hiro/GitHub/VAR-Toolbox/v4dot0'; end
addpath(genpath(root));
cleanup = onCleanup(@() rmpath(genpath(root)));

F = struct();
F.source = 'v4dot0 (ambropo/VAR-Toolbox@36e706a)';

P3  = load(fullfile(outdir,'phase3.mat'),  'SW');
P3b = load(fullfile(outdir,'phase3b.mat'), 'ENDO', 'IV', 'SIGN');
P9  = load(fullfile(outdir,'phase9.mat'),  'hd_EXOG');

%% ---- IV + sign restrictions, point estimates of (F,sigma) --------------
o = VARoption; o.ident = 'sign+iv'; o.IV = P3b.IV; o.R = P3b.SIGN;
o.inference = 0; o.nsteps = 12; o.ndraws = 20; o.sr_hor = 1; o.pctg = 68;
rng(6001);
V = VARmodel(P3b.ENDO, 12, 1, o);
ntried = V.ndraws_tried;
F.sriv_ntried = ntried;
F.sriv_Ball = V.Ball; F.sriv_Bfp = V.Bfp;
F.sriv_IRmed = V.IRmed; F.sriv_VDmed = V.VDmed;
F.sriv_IRinf = V.IRinf; F.sriv_IRsup = V.IRsup;
F.sriv_VDfp = V.VDfp; F.sriv_IRfp = V.IRfp;
F.sriv_sigma = V.sigma;
F.sriv_draws = record_draws(6001, ntried, size(P3b.SIGN,1));

%% ---- ident = 'exog': one-s.d. scaling -----------------------------------
x = P9.hd_EXOG(:,1) * 7;        % s.d. far from one, so scaling is visible
F.exog_x = x;
for imp = 0:1
    o = VARoption; o.ident = 'exog'; o.exoshock = x; o.inference = 0;
    o.nsteps = 12; o.impact = imp;
    V = VARmodel(P3.SW, 4, 1, o);
    F.(sprintf('exog_IR1_impact%d', imp)) = V.IR(:,:,1);
end
F.exog_B1 = V.B(:,1); F.exog_std = std(x);

%% ---- OLSmodel: non-finite t-statistics, zero residual df ---------------
O = OLSmodel([2;0;0;0], [1;0;0;0], 0);
F.ols_inf_tstat = O.tstat; F.ols_inf_tprob = O.tprob;
F.ols_df0_errors = 0; F.ols_df0_msg = '';
try, OLSmodel([1;3;2], [1 0;1 1;1 5], 1); catch e, F.ols_df0_errors = 1; F.ols_df0_msg = e.message; end
try
    O = OLSmodel([1;3], [1 0;1 1], 0);
    F.ols_df0_tprob = O.tprob; F.ols_df0_bint = O.bint;
catch e
    F.ols_df0_errors = 1; F.ols_df0_msg = e.message;
end

%% ---- CorrTable ----------------------------------------------------------
Xz = [1 1; -1 1; 1 -1; -1 -1];                 % exactly zero correlation
F.ct_zero_X = Xz; F.ct_zero = CorrTable(Xz, {'a','b'});
Xn = [1 2 5; 2 1 3; 3 5 NaN; 4 3 1; 5 6 2; 7 5 9];
F.ct_nan_X = Xn; F.ct_nan = CorrTable(Xn, {'a','b','c'});

save(fullfile(outdir,'phase10.mat'), '-struct', 'F', '-v7');
fprintf('gen_phase10: %d fields, %d rotations tried\n', numel(fieldnames(F)), ntried);
end

function D = record_draws(seed, ntried, dy)
rng(seed);
D = {};
for t = 1:ntried
    for i = 2:dy; D{end+1} = randn(dy,1); end %#ok<AGROW>
    D{end+1} = randn(dy-1); %#ok<AGROW>
end
D = D(:);
end
